using JuMP, BlockDecomposition, Coluna, CPLEX
const BD  = BlockDecomposition
const MOI = JuMP.MOI
using Coluna.Branching
using CVRPSEP

# CVRPSEP.jl moves every cut it returns into this manager's list (it grows with every
# call, duplicates included), but that list does not stop a known cut from being
# returned again when it is violated (checked 2026-11-14).
const capCutManager = Ref{CutManager}()

# Print the column generation iteration line only every ColGenPrintEvery iterations.
# Coluna 0.8.2 ignores ColumnGeneration(log_print_frequency = ...) and prints every
# iteration, so this redefines its printer method (Algorithm/colgen/printer.jl:189).
# It uses Coluna internals (_colgen_iter_str, elapsed_optim_time): check it again if
# Coluna is updated. Julia may warn that the method is overwritten.
const ColGenPrintEvery = 10

function Coluna.ColGen.after_colgen_iteration(
    ctx::Coluna.Algorithm.ColGenPrinterContext, phase, stage, env,
    colgen_iteration, stab, ip_primal_sol, colgen_iter_output)

    colgen_iteration % ColGenPrintEvery == 0 || return

    println(Coluna.Algorithm._colgen_iter_str(
        colgen_iteration, colgen_iter_output, ctx.phase,
        Coluna.ColGen.stage_id(stage), ctx.sp_elapsed_time, ctx.mst_elapsed_time,
        Coluna.elapsed_optim_time(env), Coluna.ColGen.get_output_str(stab)))
    return
end

# Time limit of the branch-and-bound (wall clock, from optimize!). Inf = none.
# Coluna 0.8.2's own time limit (TreeSearchAlgorithm(timelimit = ...) or JuMP's
# set_time_limit_sec) crashes: a node conquered after the limit has no LP solution, but
# the branching still runs on it (error("Error") in candidates_selection). So the limit
# is checked here instead, in the tree's stopping test, which runs before each node is
# taken: the search stops cleanly between nodes (it may exceed the limit by one node,
# including its strong branching). The global dual bound is still valid.
const TimeLimitSec = 14.0*60.0
const tStartOptimize = Ref(0.0)

# Redefines Coluna's stopping test of the branch-and-bound
# (Algorithm/treesearch/branch_and_bound.jl:155) to add the time limit. It uses Coluna
# internals (_update_global_dual_bound!, BaBSearchSpace fields): check it again if Coluna
# is updated. Julia may warn that the method is overwritten.
function Coluna.TreeSearch.stop(space::Coluna.Algorithm.BaBSearchSpace, untreated_nodes)
    Coluna.Algorithm._update_global_dual_bound!(space, space.reformulation, untreated_nodes)
    space.nb_untreated_nodes = length(untreated_nodes)
    timeUp = !isempty(untreated_nodes) && (time() - tStartOptimize[]) >= TimeLimitSec
    timeUp && println("Time limit of ", TimeLimitSec, " s reached: stopping the tree search.")
    return space.nb_nodes_treated >= space.max_num_nodes ||
           space.nb_untreated_nodes > space.open_nodes_limit ||
           timeUp
end

# Prints per-call information of the pricing (number of routes, best reduced cost, ...)
global printInfo::Bool = false
# Read the subproblem variable bounds (callback_lb / callback_ub) in every pricing call.
# Coluna branches on original variables through master constraints, so the subproblem
# bounds stay 0/1 (checked with branching: no arc was ever fixed). Turn it on only if
# presolve or another branching rule can change the subproblem bounds: it costs
# 2 callbacks per arc per call.
global checkSpBounds::Bool = false
# Total time spent inside solveSpprc (C++ labeling). Reset with tSpprc[] = 0.0
const tSpprc = Ref(0.0)
# Time and number of calls of solveSpprc, split by heuristic / exact labeling
const tHeur  = Ref(0.0); const nHeur  = Ref(0)
const colsHeur = Ref(0)      # columns returned by the heuristic labeling (before Coluna)
const tExact = Ref(0.0); const nExact = Ref(0)
const tLastExact = Ref(0.0)   # time of the last exact call (cut stop rule, Rank1Cuts.jl)

# Reduced-cost arc fixing at every node (NodeArcFixing.jl, called from CutCleanup after
# every column generation). An arc is removed in the node's subtree if every route
# through it has  z_LP(node) + rc(route) > UB.
const ArcFixing      = true
const MaxNbCutRounds = 20       # cut rounds at the root (ColCutGenConquer)
const FixRcTol       = 1e-4     # same as the column submission threshold
const ubArcFixing    = Ref(Inf) # set from primalBound in createModel

# Integer route costs (CVRPLIB distances are rounded): a solution better than UB costs at
# most UB - 1. So the gap of the arc fixing, the enumeration and the pool is UB - 1 - zLP,
# and a node whose bound is above UB - 1 is pruned (opt_atol = 0.999 in the tree search and
# the conquer; not in the column generation, which would then stop before the LP converges).
const IntegerCosts = Ref(true)                 # set in createModel from the arc weights
ubEff()   = (IntegerCosts[] && isfinite(ubArcFixing[])) ? ubArcFixing[] - 1.0 : ubArcFixing[]
optAtol() = IntegerCosts[] ? 0.999 : Coluna.DEF_OPTIMALITY_ATOL
const rootDone       = Ref(false)   # true once strong branching starts (NodeArcFixing: root fixes at every call)
const tFixing        = Ref(0.0)

# Reduced costs read directly from Coluna's subproblem variables (populateReducedCosts).
# BD.callback_reduced_cost goes through JuMP -> MOI bridges -> Coluna's MOI wrapper and
# two dictionary lookups on every call (n^2 calls per pricing call, ~450 bytes each;
# E-n101-k8 root: 6.95 s and 11.5 GiB). It ends at var.curdata.cost of the subproblem
# variable, which Coluna sets before each pricing call (ColGen.update_sp_vars_red_costs!).
# The Variable of each arc is found once and kept: the subproblem's variables are never
# replaced. Uses Coluna internals: check again if Coluna is updated.
const spVarCache       = Coluna.MathProg.Variable[]   # index linearIndex(i, j, n) + 1
const spVarCacheForm   = Ref{Any}(nothing)            # subproblem formulation of the cache
const SpVarCacheVerify = false   # true = compare with BD.callback_reduced_cost at every call (tests)

# Coluna Variable of a JuMP variable, inside the subproblem formulation `form`.
function colunaSpVar(model, var, form)
    cache  = JuMP.backend(model)                          # CachingOptimizer
    idx    = cache.model_to_optimizer_map[JuMP.index(var)]
    bridge = cache.optimizer                              # LazyBridgeOptimizer{Coluna.Optimizer}
    MOI.Bridges.is_bridged(bridge, idx) && error("colunaSpVar: variable is bridged")
    origid = Coluna._get_orig_varid(bridge.model.env, idx)
    v = Coluna.MathProg.getvar(form, origid)
    v === nothing && error("colunaSpVar: variable not in the subproblem")
    return v
end

# Builds the cache (first pricing call) and checks it once against BD.callback_reduced_cost.
function buildSpVarCache!(cbdata, model, x)
    form  = cbdata.form
    sp_id = BD.callback_spid(cbdata, model)
    n     = inst.n
    resize!(spVarCache, n * n)
    for i in 0:(n - 1), j in 0:(n - 1)
        i == j && continue
        k = linearIndex(i, j, n) + 1
        spVarCache[k] = colunaSpVar(model, x[sp_id, (i, j)], form)
        rc = BD.callback_reduced_cost(cbdata, x[sp_id, (i, j)])
        spVarCache[k].curdata.cost == rc ||
            error("buildSpVarCache!: reduced cost of arc ", (i, j), " differs")
    end
    # Diagonal entries are never read (i == j is skipped); fill them with any variable.
    for i in 0:(n - 1)
        spVarCache[linearIndex(i, i, n) + 1] = spVarCache[linearIndex(i, i == 0 ? 1 : 0, n) + 1]
    end
    spVarCacheForm[] = form
    return
end


# Strong branching (false = Coluna's default: most fractional arc, no evaluation).
# Candidates are arcs x[1,(i,j)] (SingleVarBranchingRule), first chosen by fractionality.
#  - phase 1: SbNumCandLP candidates, each child evaluated by the restricted master LP
#             (no pricing: cheap, but optimistic);
#  - phase 2: the SbNumCandCG best ones, each child evaluated by column generation
#             and SbCutRounds capacity cut rounds (no heuristic); the best one
#             (ProductScore) is chosen.
# Coluna does NOT conquer the chosen children again: a node created by strong branching
# already has a conquer output, so the tree goes straight to its branching
# (TreeSearch.children, Algorithm/treesearch.jl:184). The phase-2 conquer is therefore the
# real conquer of every non-root node: only SbCutRounds cut rounds and no primal
# heuristic there, and these
# nodes are not counted by maxnumnodes (after_conquer! is not called for them).
global UseStrongBranching::Bool = true
const RootHeuristic = get(ENV, "SPPRC_ROOT_HEUR", "1") != "0"   # restricted master IP at the root
# Second restricted master IP at the root, after the dive (2026-12-14): the dive adds many
# columns near the optimum (E-n101-k8 without a UB: LP 816-817 at depths 4-8, optimum 815)
# while the first master IP, before the dive, found nothing. SPPRC_ROOT_HEUR2=0 off; CPLEX
# time limit SPPRC_ROOT_HEUR2_TIME seconds (Coluna's default for the first one: 600).
const RootHeuristic2     = get(ENV, "SPPRC_ROOT_HEUR2", "1") != "0"
const RootHeuristic2Time = parse(Int, get(ENV, "SPPRC_ROOT_HEUR2_TIME", "60"))
const SbNumCandLP = parse(Int, get(ENV, "SPPRC_SB_LP", "20"))   # SPPRC_SB_LP overrides
const SbNumCandCG = 1   # was 2 (2026-12-02: half of the SB child conquers were discarded)
const SbVerbose   = false   # true = print the score of every candidate
# Capacity cut rounds in strong-branching phase 2. Coluna does not conquer the chosen
# children again, so these are the only cut rounds at the non-root nodes (0 = cuts only
# at the root).
const SbCutRounds = 1   # was 2

# Branching on edges x_ij + x_ji (EdgeBranching.jl) instead of single arcs; the arc rule
# stays with a lower priority for edge-integer solutions with fractional arcs.
const UseEdgeBranching = true
branchingRules() = UseEdgeBranching ?
    [Coluna.Branching.PrioritisedBranchingRule(Coluna.Algorithm.EdgeBranchingRule(), 2.0, 2.0),
     Coluna.Branching.PrioritisedBranchingRule(Coluna.Algorithm.SingleVarBranchingRule(), 1.0, 1.0)] :
    [Coluna.Branching.PrioritisedBranchingRule(Coluna.Algorithm.SingleVarBranchingRule(), 1.0, 1.0)]

# Marks the end of the root. Runs in strong-branching phase 2 before each cut round, so
# the cut callback never treats a call from a child node as a root round (the root arc
# fixing would otherwise use a child's LP value).
struct RootDoneMarker <: Coluna.Algorithm.AbstractOptimizationAlgorithm end

function Coluna.Algorithm.get_units_usage(::RootDoneMarker, reform::Coluna.MathProg.Reformulation)
    return [(sp, Coluna.Algorithm.StaticVarConstrUnit, Coluna.ColunaBase.READ_ONLY)
            for (_, sp) in Coluna.MathProg.get_dw_pricing_sps(reform)]
end

function Coluna.Algorithm.run!(::RootDoneMarker, env::Coluna.Env,
                               reform::Coluna.MathProg.Reformulation,
                               conquer_output::Coluna.Algorithm.OptimizationState)
    rootDone[] = true
    return false                                   # the master is not changed
end

include(joinpath(@__DIR__, "Enumeration.jl"))  # route enumeration + pool pricing (before NodeArcFixing)
include(joinpath(@__DIR__, "NodeArcFixing.jl")) # per-node arc fixing (record unit)
include(joinpath(@__DIR__, "ColumnCleanup.jl")) # column cleanup in the master
include(joinpath(@__DIR__, "CutCleanup.jl"))   # cut pool cleanup (CutCleanup)
include(joinpath(@__DIR__, "ColGenHelpers.jl"))  # faster Coluna colgen helpers (cache + build)
include(joinpath(@__DIR__, "ActiveSets.jl"))     # active column set (no loops over all columns)
include(joinpath(@__DIR__, "LpDuals.jl"))        # faster master LP dual reading (CPLEX)
include(joinpath(@__DIR__, "CplexSync.jl"))      # batch deletion when syncing with CPLEX
include(joinpath(@__DIR__, "CutInsert.jl"))      # faster cut coefficients on the columns
include(joinpath(@__DIR__, "Timers.jl"))         # extra sections in Coluna's timer table (@ctime)
include(joinpath(@__DIR__, "SbLpMethod.jl"))     # dual simplex in strong branching phase 1
include(joinpath(@__DIR__, "Diving.jl"))         # diving primal heuristic (root)
include(joinpath(@__DIR__, "RootArcFixing.jl"))  # root arc fixing after the heuristics (new UB)
include(joinpath(@__DIR__, "Rank1Cuts.jl"))      # rank-1 (subset-row) cuts, non-robust
include(joinpath(@__DIR__, "NgAugment.jl"))      # dynamic ng-sets (NG_AUGMENT=1)
include(joinpath(@__DIR__, "EdgeBranching.jl"))  # branching on edges x_ij + x_ji

# Same column generation everywhere (tree nodes and strong branching).
# Smoothing factor of the dual stabilization (1.0 = automatic, self-adjusting).
# ColGenHelpers.jl skips a matrix that only the automatic mode reads.
const ColGenSmoothing = 1.0

colgenHelpersSetSmoothing!(ColGenSmoothing)
colgenAlgo() = Coluna.Algorithm.ColumnGeneration(
    max_nb_iterations = 1000000,
    smoothing_stabilization = ColGenSmoothing,
    redcost_tol = 1E-3
)

# Column generation of the diving heuristic (Diving.jl): same, but at most DiveMaxColgenIters
# iterations per re-solve (after a fixing or a backtrack the master can start from an infeasible
# LP and take very many iterations: E-n101-k8 UB 850 stalled > 6 min, 2026-12-11).
diveColgenAlgo() = Coluna.Algorithm.ColumnGeneration(
    max_nb_iterations = DiveMaxColgenIters,
    smoothing_stabilization = ColGenSmoothing,
    redcost_tol = 1E-3
)

function strongBranchingAlgo()
    return Coluna.Algorithm.StrongBranching(
        phases = [
            Coluna.Algorithm.BranchingPhase(
                SbNumCandLP,
                Coluna.Algorithm.RestrMasterLPConquer(),
                Coluna.Algorithm.ProductScore()),
            Coluna.Algorithm.BranchingPhase(
                SbNumCandCG,
                Coluna.Algorithm.ColCutGenConquer(
                    opt_atol = optAtol(),
                    colgen = colgenAlgo(),
                    primal_heuristics = Coluna.Algorithm.ParameterizedHeuristic[],
                    before_cutgen_user_algorithm =
                        Coluna.Algorithm.BeforeCutGenAlgo(CutCleanup(true), "Cut cleanup + root done"),
                    max_nb_cut_rounds = SbCutRounds),
                Coluna.Algorithm.ProductScore()),
        ],
        rules = branchingRules(),
        selection_criterion = Coluna.Algorithm.MostFractionalCriterion(),
        verbose = SbVerbose
    )
end

function createModel(inst::CvrpData; primalBound::Float64 = Inf)

    IntegerCosts[] = all(isinteger, values(inst.arc_weights))

    @axis(VehicleTypes, [1])

    dividealg = UseStrongBranching ? strongBranchingAlgo() :
                Coluna.Algorithm.ClassicBranching(rules = branchingRules())

    coluna = optimizer_with_attributes(
        Coluna.Optimizer,
        "params" => Coluna.Params(
        solver = Coluna.Algorithm.TreeSearchAlgorithm(
            # Coluna stops the search when more nodes than this are open (default 100).
            opennodeslimit = 10000000,
            maxnumnodes = 10000000,
            explorestrategy = Coluna.TreeSearch.BestDualBoundStrategy(),
            dividealg = dividealg,
            opt_atol = optAtol(),
            conqueralg = Coluna.Algorithm.ColCutGenConquer(
                opt_atol = optAtol(),
                colgen = colgenAlgo(),
                # Restricted master heuristic only at the root (max_depth = 0).
                # Coluna's default runs it at every node (its `frequency` field is not
                # used in Coluna 0.8.2), solving a MIP each time.
                # Arguments: algorithm, root_priority, nonroot_priority, frequency,
                # max_depth, name. Use ParameterizedHeuristic[] to turn it off.
                # SPPRC_ROOT_HEUR=0: no heuristic (profile 2026-12-11: 6.3 s = 5% of E-n101-k8).
                # Diving.jl (SPPRC_DIVING=0 off): after the restricted master IP (priority 0.5).
                primal_heuristics = vcat(
                    RootHeuristic ? [Coluna.Algorithm.ParameterizedHeuristic(
                        Coluna.Algorithm.RestrictedMasterHeuristic(),
                        1.0, 1.0, 1, 0, "Restricted Master IP")] : Coluna.Algorithm.ParameterizedHeuristic[],
                    Diving ? [Coluna.Algorithm.ParameterizedHeuristic(
                        DivingHeuristic(diveColgenAlgo()), 0.5, 0.5, 1, 0, "Diving")] :
                        Coluna.Algorithm.ParameterizedHeuristic[],
                    # Second restricted master IP, after the dive (priority 0.3), on the columns
                    # the dive generated.
                    (RootHeuristic2 && Diving) ? [Coluna.Algorithm.ParameterizedHeuristic(
                        Coluna.Algorithm.RestrictedMasterHeuristic(
                            solve_ip_form_alg = Coluna.Algorithm.SolveIpForm(
                                moi_params = Coluna.Algorithm.MoiOptimize(
                                    get_dual_bound = false, time_limit = RootHeuristic2Time))),
                        0.3, 0.3, 1, 0, "Restricted Master IP (after diving)")] :
                        Coluna.Algorithm.ParameterizedHeuristic[],
                    # RootArcFixing.jl: last (priority 0.1): arc fixing + enumeration with the
                    # UB found by the heuristics above, before the pool MIP (node finalizer).
                    RootArcFixAfterHeur ? [Coluna.Algorithm.ParameterizedHeuristic(
                        RootArcFixingAlgo(colgenAlgo()), 0.1, 0.1, 1, 0, "Root arc fixing")] :
                        Coluna.Algorithm.ParameterizedHeuristic[]),
                before_cutgen_user_algorithm =
                    Coluna.Algorithm.BeforeCutGenAlgo(CutCleanup(false), "Cut cleanup"),
                # Set-partitioning MIP over the enumeration pool (Enumeration.jl): closes
                # the node when the pool is small. Arguments: algorithm, min depth, name.
                node_finalizer = Coluna.Algorithm.NodeFinalizer(
                    EnumMipFinalizer(), 0, "Enumeration MIP"),
                # Cut rounds per node (Coluna's default is 3; the root needs more).
                max_nb_cut_rounds = MaxNbCutRounds
            )
        )
    ),
        "default_optimizer" => optimizer_with_attributes(
            CPLEX.Optimizer,
            "CPXPARAM_ScreenOutput" => 0,
            # Master LPs are small and re-solved many times: thread start-up costs
            # more than parallelism gains. TEST: compare with the default (0 = auto).
            "CPXPARAM_Threads" => 1,
            # Primal simplex: adding columns keeps the previous basis primal feasible,
            # so re-solving the master starts close to the optimum.
            # TEST: 0 = automatic (default), 1 = primal, 2 = dual simplex.
            "CPXPARAM_LPMethod" => 1
        ),
    )

    global model = BlockModel(coluna)
    global x = @variable(model, x[v in VehicleTypes, a in inst.arcs], Bin)
    if UseRank1Cuts                # custom data: route of each column, customers of each cut
        BD.customvars!(model, RouteData)
        BD.customconstrs!(model, R1CutData)
    end
    
    @constraint(model, visit[i in inst.customers], sum(x[1, a] for a in inst.arcs if a[2] == i) == 1)
    @constraint(model, numVeicles, sum(x[1, (0, i)] for i in inst.customers) <= inst.numberOfVehicles)
    @objective(model, Min, sum(inst.arc_weights[a] * x[1, a] for a in inst.arcs))

    @dantzig_wolfe_decomposition(model, decomposition, VehicleTypes)
    subproblems = BD.getsubproblems(decomposition)
    # The closure passes model and x as arguments: inside the callback their
    # concrete types are known, so there is no dynamic dispatch on globals.
    mdl  = model
    xVar = x
    BD.specify!.(subproblems,
                 lower_multiplicity = 0,
                 upper_multiplicity = length(inst.customers),
                 solver = cbdata -> pricing_callback_heuristic(cbdata, mdl, xVar))
    
    # Known upper bound (e.g. optimum + 1) so nodes can be pruned; Inf = none.
    if isfinite(primalBound)
        objectiveprimalbound!(model, primalBound)
    end

    # Arc fixing state.
    ubArcFixing[]  = primalBound
    rootDone[]     = false
    nodeArcFixingReset!()          # NodeArcFixing.jl
    enumerationReset!()            # Enumeration.jl
    sbWarmReset!()                 # SbLpMethod.jl
    divingReset!()                 # Diving.jl
    rootArcFixingReset!()          # RootArcFixing.jl
    columnCleanupReset!()          # ColumnCleanup.jl
    empty!(cutAge)                 # cut ages (CutCleanup.jl)
    colgenHelpersReset!()          # ColGenHelpers.jl
    lpDualsReset!()                # LpDuals.jl
    cplexSyncReset!()              # CplexSync.jl
    activeSetsReset!()             # ActiveSets.jl (before the formulations are built)
    cutInsertReset!()              # CutInsert.jl
    fill!(removedArcs, false)
    rank1Reset!()                  # Rank1Cuts.jl
    ngAugmentReset!()              # NgAugment.jl

    # Rounded capacity cuts (CVRPSEP), separated after column generation at each node.
    capCutManager[] = CutManager()
    MOI.set(model, MOI.UserCutCallback(),
            cbdata -> capacityCutCallback(cbdata, mdl, xVar, inst))

    tStartOptimize[] = time()
    timersStart!()                 # Timers.jl (JIT compilation time)
    optimize!(model)
    timersPrint()
    UseTimers && lpStatsPrint()     # Timers.jl: master LP solves, slow vs fast
    sbWarmPrint()                  # SbLpMethod.jl: parent bases in strong branching
    divingPrint()                  # Diving.jl
    rootArcFixingPrint()           # RootArcFixing.jl

    println("Time in solveSpprc: ", tSpprc[], " s")
    println("  heuristic: ", tHeur[],  " s in ", nHeur[],  " calls, ", colsHeur[], " columns (",
            round(colsHeur[] / max(nHeur[], 1), digits = 1), " per call)")
    let seen = Ref{Clonglong}(0), skipped = Ref{Clonglong}(0)
        ccall((:getHeurFilterStats, LIB), Cvoid, (Ref{Clonglong}, Ref{Clonglong}, Cint), seen, skipped, 1)
        seen[] > 0 && println("  heuristic filter: ", skipped[], " of ", seen[], " routes skipped as similar")
    end
    println("  exact:     ", tExact[], " s in ", nExact[], " calls")
    println("Time in arc fixing: ", tFixing[], " s")
    nodeArcFixingPrint()
    enumerationPrint()
    columnCleanupPrint()
    colgenHelpersPrint()
    lpDualsPrint()
    cplexSyncPrint()
    cutInsertPrint()
    rank1Print()
    ngAugmentPrint()

end

# Rounded capacity cuts: x(S:S) <= |S| - k(S), separated by CVRPSEP.
# CVRPSEP numbering: depot = 1, customers = 2..n  (ours: depot = 0, customers = 1..n-1).
function capacityCutCallback(cbdata, model, x, inst)
    n = inst.n

    # Dynamic ng-sets (NgAugment.jl): cycles of the LP routes enlarge the ng-sets.
    nAug = @ctime "ng augmentation" ngAugment!(cbdata, n)

    # Stop rule (Rank1Cuts.jl): no more cuts of any kind at this node when the pricing
    # got too slow or the root bound tails off -> Coluna ends the cut rounds.
    cutStopRule(cbdata) && return

    # Arc values -> edge values x(i,j) + x(j,i), only positive edges.
    edgeTail = Int[]; edgeHead = Int[]; edgeX = Float64[]
    @ctime "edge values" for i in 0:(n - 1), j in (i + 1):(n - 1)
        vij = callback_value(cbdata, x[1, (i, j)])
        vji = callback_value(cbdata, x[1, (j, i)])
        v = vij + vji
        if v > 1e-6
            push!(edgeTail, i + 1); push!(edgeHead, j + 1); push!(edgeX, v)
        end
    end

    numCuts = 0
    if !isempty(edgeX)
        demand = [inst.demand[i] for i in 0:(n - 1)]      # demand[1] = depot (ignored)

        S, RHS = @ctime "CVRPSEP" rounded_capacity_cuts!(capCutManager[], demand, inst.capacity,
                                        edgeTail, edgeHead, edgeX;
                                        integrality_tolerance = 1e-6, max_n_cuts = 5)

        # Includes Coluna's insertion of the cut in the master (coefficients on the columns).
        @ctime "add cuts" for (s, rhs) in zip(S, RHS)
            nodes = s .- 1                                  # back to our numbering
            cut = @build_constraint(
                sum(x[1, (i, j)] for i in nodes, j in nodes if i != j) <= rhs)
            MOI.submit(model, MOI.UserCut(cbdata), cut)
        end
        numCuts = length(S)
        printInfo && println("capacity cuts added: ", numCuts)
    end

    # Rank-1 cuts (Rank1Cuts.jl)
    if numCuts == 0 || !R1OnlyIfNoCapCuts
        numCuts += @ctime "rank-1 separation" r1Separate(cbdata, model, n)
    end

    # The ng-sets changed but no cut was added: Coluna would end the cut loop, so add a
    # redundant row (copy of numVeicles) to run column generation again (root only).
    if nAug > 0 && numCuts == 0 && ngAugmentForceRound()
        MOI.submit(model, MOI.UserCut(cbdata),
                   @build_constraint(sum(x[1, (0, i)] for i in inst.customers) <= inst.numberOfVehicles))
        ngAugStats[4] += 1
    end
    return
end

# Reduced-cost arc fixing with the duals of the last pricing call (vetReducedCosts and the
# rank-1 cuts loaded with them). For a solution that uses arc a:
#   cost >= zLP + arcMin(a) + (K-1)*min(0, r*),   r* = min route reduced cost
# (vehicle, capacity-cut, rank-1 and branching duals only add non-negative slack terms),
# so arc a is removed (in the node's subtree) if arcMin(a) > UB - zLP - (K-1)*min(0, r*).
# The C++ run prunes the labels at the gap it receives, so the gap must not grow after the
# run: first run with r* = -FixRcTol; if the run finds r* < -FixRcTol, run again with the
# larger gap. zLP = LP value of the current node. Returns the number of arcs removed.
const nFixReruns = Ref(0)
# One line per arc fixing run (zLP, gap, arcs removed). SPPRC_ARCFIX_PRINT=0: only the summary.
const PrintArcFixing = get(ENV, "SPPRC_ARCFIX_PRINT", "1") != "0"
const lastFixGap = Ref(NaN)   # gap of the last fixArcs call (NaN: no valid gap); Enumeration.jl

function fixArcs(zLP, inst)
    lastFixGap[] = NaN
    UB = ubEff()                  # UB - 1 with integer costs
    isfinite(UB) || return 0
    n = inst.n
    K = inst.numberOfVehicles

    fixGap(r) = UB - zLP - (K - 1) * min(0.0, r) + 1e-6
    runFix(gap) = ccall((:fixArcsSpprc, LIB), Cdouble, (Ptr{Cdouble}, Cdouble, Ptr{Cdouble}),
                        vetReducedCosts, gap, vetArcMin)

    gap = fixGap(-FixRcTol)
    t = @elapsed minRouteRc = runFix(gap)
    if minRouteRc < -FixRcTol
        # Duals not converged (or rank-1 cuts not loaded): larger gap, run again.
        gap = fixGap(minRouteRc)
        t += @elapsed minRouteRc2 = runFix(gap)
        nFixReruns[] += 1
        tFixing[] += t
        if minRouteRc2 < minRouteRc - 1e-6       # cannot happen (same duals, exact runs)
            (printInfo || PrintArcFixing) && println("arc fixing skipped: min route rc ", minRouteRc2, " < ", minRouteRc)
            return 0
        end
    else
        tFixing[] += t
    end

    lastFixGap[] = gap
    newly = 0
    for k in eachindex(vetArcMin)
        if !removedArcs[k] && isfinite(vetReducedCosts[k]) && vetArcMin[k] > gap
            removedArcs[k] = true
            newly += 1
        end
    end
    (printInfo || PrintArcFixing) && println("arc fixing: zLP = ", round(zLP, digits = 2), ", gap = ", round(gap, digits = 2),
            ", removed ", newly, " (total ", count(removedArcs), " of ", n*(n - 1), ") in ",
            round(t, digits = 3), " s")
    return newly
end

function linearIndex(i::Int, j::Int, n::Int)
    return i*n+j
end

function populateReducedCosts(cbdata, model, x)

    sp_id = BD.callback_spid(cbdata, model)
    n     = inst.n

    cbdata.form === spVarCacheForm[] || buildSpVarCache!(cbdata, model, x)

    # Arcs fixed to 1 by branching. They are applied after every reduced cost has
    # been written, so step 1 cannot overwrite them.
    fixedArcs = Tuple{Int, Int}[]

    # 1. Reduced costs and arcs fixed to 0, in a single pass.
    #    createArcs() creates every arc (i, j) with i != j, so no search in
    #    inst.arcs is needed.
    for i in 0:(n - 1)
        for j in 0:(n - 1)
            k = linearIndex(i, j, n) + 1

            if i == j || removedArcs[k]      # removed by arc fixing: also skips the callback
                vetReducedCosts[k] = Inf
                continue
            end

            # Same value as BD.callback_reduced_cost(cbdata, x[sp_id, (i, j)]).
            vetReducedCosts[k] = spVarCache[k].curdata.cost
            if SpVarCacheVerify
                vetReducedCosts[k] == BD.callback_reduced_cost(cbdata, x[sp_id, (i, j)]) ||
                    error("populateReducedCosts: cached reduced cost differs for arc ", (i, j))
            end

            if checkSpBounds
                var = x[sp_id, (i, j)]
                if BD.callback_ub(cbdata, var) < 0.5      # arc fixed to 0
                    vetReducedCosts[k] = Inf
                    printInfo && println("populateReducedCosts: arc fixed to 0: ", (i, j))
                elseif BD.callback_lb(cbdata, var) > 0.5  # arc fixed to 1
                    push!(fixedArcs, (i, j))
                end
            end
        end
    end

    # 2. Arc (i, j) fixed to 1:
    #    - a route that visits customer i must leave it through j;
    #    - a route that visits customer j must enter it from i.
    #    The depot (0) is shared by every route, so its arcs are never blocked
    #    because of another arc.
    for (i, j) in fixedArcs
        if i != 0                       # i is a customer: its only exit is j
            for jj in 0:(n - 1)
                if jj != j && jj != i
                    vetReducedCosts[linearIndex(i, jj, n) + 1] = Inf
                end
            end
        end

        if j != 0                       # j is a customer: its only entry is i
            for ii in 0:(n - 1)
                if ii != i && ii != j
                    vetReducedCosts[linearIndex(ii, j, n) + 1] = Inf
                end
            end
        end
    end

    if !isempty(fixedArcs)
        printInfo && println("populateReducedCosts: arcs fixed to 1 in the subproblem: ", fixedArcs)
    end
end

function parseRoutesFromVetRoutesOutput(actual_size)
    
    # 3. Parse routes from vetRoutesOutput (e.g. 0 1 2 0 0 5 6 7 0 ... 0 9 0)
    routes = Vector{Vector{Int}}()
    current_route = Int[]
    in_route = false

    for idx in 1:actual_size
        node = vetRoutesOutput[idx]
        if !in_route
            if node == 0
                in_route = true
                current_route = [0]
            end
        else
            push!(current_route, node)
            if node == 0
                # End of a route (at least depot -> customer -> depot)
                if length(current_route) >= 3
                    push!(routes, copy(current_route))
                end
                in_route = false
            end
        end
    end

    return routes
end

function submitRoutesToColuna(routes::Vector{Vector{Int}}, cbdata, sp_id, model, x)
    printInfo && println("**********************************\n\n")
    best_rc = Inf

    if isempty(routes)
        return 0
    end
    
    for route in routes
        # Diving.jl: a route forbidden by a backtrack of the dive (only during a dive)
        !isempty(diveForbiddenRoutes) && route in diveForbiddenRoutes && continue

        # Build arcs for the route: (0, 1), (1, 2), (2, 0)
        sol_vars = [x[sp_id, (route[k], route[k + 1])] for k in 1:(length(route) - 1)]
        sol_vals = fill(1.0, length(sol_vars))

        # Calculate reduced cost of the column (+ rank-1 cut penalties, Rank1Cuts.jl)
        sol_rc = sum(BD.callback_reduced_cost(cbdata, v) for v in sol_vars)
        UseRank1Cuts && (sol_rc += r1RoutePenalty(route))

        if sol_rc < best_rc
            best_rc = sol_rc
        end

        # Submit column if it has a negative reduced cost (improving column)
        if sol_rc < -1e-4
            if UseRank1Cuts
                MOI.submit(model, BD.PricingSolution(cbdata), sol_rc, sol_vars, sol_vals,
                           RouteData(route))
            else
                MOI.submit(model, BD.PricingSolution(cbdata), sol_rc, sol_vars, sol_vals)
            end

        else

            printInfo && println("Error, route is not negative. Value: ", sol_rc)

        end
    end

    return best_rc
end

function pricing_callback_heuristic(cbdata, model, x)

    printInfo && println("--> Running heuristic pricing callback")

    dual_bound = cbdata.dual_bound
    primal_solutions = cbdata.primal_solutions


    sp_id = BD.callback_spid(cbdata, model)
    
    @ctime "reduced costs (callback)" populateReducedCosts(cbdata, model, x)
    @ctime "rank-1 duals" r1LoadPricingCuts!(cbdata)      # Rank1Cuts.jl

    # Route enumeration done in this branch: the pool replaces the labeling (Enumeration.jl)
    if activePool[] >= 0
        @ctime "pool pricing" poolPricingCallback(cbdata, model, x, sp_id)
        return
    end

    numGeneratedRoutes = 0

    # 2. Call the SPPRC solver
    sizeVetRoutesOutput = Ref{Cint}(0)
    isComplete = Ref{Cint}(0)           # out: 1 = exact search finished
    exact = false
    tCall = @elapsed numGeneratedRoutes = @ctime "SPPRC heuristic" ccall((:solveSpprc, LIB), 
                Cint, 
                (Ptr{Cdouble}, Ptr{Cint}, Ref{Cint}, Ptr{Cdouble}, Cint, Ref{Cint}), 
                vetReducedCosts,
                vetRoutesOutput,
                sizeVetRoutesOutput,
                vetReducedCostsRoutes,
                0,
                isComplete)
    tSpprc[] += tCall
    tHeur[]  += tCall
    nHeur[]  += 1
    colsHeur[] += numGeneratedRoutes

    
    if numGeneratedRoutes == 0 && diveActive[] && !diveExact[]
        # Diving.jl: heuristic pricing only during a dive (no columns: the dive's colgen stops)
        MOI.submit(model, BD.PricingDualBound(cbdata), -Inf)
        return
    end

    if numGeneratedRoutes == 0
        printInfo && println("--> Running exact pricing")
        exact = true

        tCall = @elapsed numGeneratedRoutes = @ctime "SPPRC exact" ccall((:solveSpprc, LIB), 
                Cint, 
                (Ptr{Cdouble}, Ptr{Cint}, Ref{Cint}, Ptr{Cdouble}, Cint, Ref{Cint}), 
                vetReducedCosts,
                vetRoutesOutput,
                sizeVetRoutesOutput,
                vetReducedCostsRoutes,
                1,
                isComplete)
        tSpprc[] += tCall
        tExact[] += tCall
        nExact[] += 1
        tLastExact[] = tCall

        printInfo && println("numGeneratedRoutes: ", numGeneratedRoutes)

        if numGeneratedRoutes == 0
            MOI.submit(model, BD.PricingDualBound(cbdata), r1Complete[] ? 0 : -Inf)
            return
        end
        

    end
    

    actual_size = sizeVetRoutesOutput[]



    # If no routes were found
    if actual_size == 0
        MOI.submit(model, BD.PricingDualBound(cbdata), -Inf)
        return
    end

    # 3. Parse routes from vetRoutesOutput (e.g. 0 1 2 0 0 5 6 7 0 ... 0 9 0)
    routes = @ctime "parse routes" parseRoutesFromVetRoutesOutput(actual_size)

    # Includes Coluna's handling of each submitted column (MOI.submit).
    best_rc = @ctime "submit columns" submitRoutesToColuna(routes, cbdata, sp_id, model, x)

    if exact && isComplete[] == 1 && r1Complete[]
        # Complete exact search: best_rc is the minimum reduced cost.
        MOI.submit(model, BD.PricingDualBound(cbdata), best_rc)
    else
        MOI.submit(model, BD.PricingDualBound(cbdata), -Inf)
    end

    printInfo && println("\tBest reduced cost: $best_rc; numGeneratedRoutes: $numGeneratedRoutes")
    return
end

function pricing_callback_exact(cbdata, model, x)
    printInfo && println("--> Running exact pricing callback")

    populateReducedCosts(cbdata, model, x)
    r1LoadPricingCuts!(cbdata)                               # Rank1Cuts.jl
    sp_id = BD.callback_spid(cbdata, model)

    if activePool[] >= 0                                     # Enumeration.jl
        poolPricingCallback(cbdata, model, x, sp_id)
        return
    end

    # 2. Call the SPPRC solver
    sizeVetRoutesOutput = Ref{Cint}(0)
    isComplete = Ref{Cint}(0)           # out: 1 = exact search finished
    numGeneratedRoutes = 
        ccall((:solveSpprc, LIB), 
                Cint, 
                (Ptr{Cdouble}, Ptr{Cint}, Ref{Cint}, Ptr{Cdouble}, Cint, Ref{Cint}), 
                vetReducedCosts,
                vetRoutesOutput,
                sizeVetRoutesOutput,
                vetReducedCostsRoutes,
                1,
                isComplete)

    actual_size = sizeVetRoutesOutput[]


    # If no routes were found
    if actual_size == 0
        MOI.submit(model, BD.PricingDualBound(cbdata), r1Complete[] ? 0 : -Inf)
        return
    end

    # 3. Parse routes from vetRoutesOutput (e.g. 0 1 2 0 0 5 6 7 0 ... 0 9 0)
    routes = parseRoutesFromVetRoutesOutput(actual_size)

    best_rc = submitRoutesToColuna(routes, cbdata, sp_id, model, x)

    # Complete exact search: best_rc is a valid bound; stopped early: no bound.
    MOI.submit(model, BD.PricingDualBound(cbdata),
               (isComplete[] == 1 && r1Complete[]) ? best_rc : -Inf)

    printInfo && println("\tBest reduced cost: $best_rc; numGeneratedRoutes: $numGeneratedRoutes")
    return
end