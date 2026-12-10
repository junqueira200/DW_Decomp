# Rank-1 cuts: subset-row cuts with |S| = 3 and multiplier 1/2 (Jepsen et al. 2008),
# added to the Coluna master as non-robust cuts (custom data, see Coluna's tutorial
# docs/src/start/custom_data.jl).
#
#   sum_routes floor(visits of the route to S / 2) * lambda_route <= 1
#
# General form (R1CutData): multiplier a[i]/d for customer S[i],
#   sum_routes floor(sum_{visits u ∈ S} a(u) / d) * lambda_route <= rhs = floor(sum(a) / d).
# The SR cut is a = [1, 1, 1], d = 2, rhs = 1. The C++ labeling prices any cut
# (setRank1CutsGen: SR cuts in a bitset, the others with one counter per cut), but only the
# SR cut is separated for now. Larger cuts (Pecin et al. 2017), e.g. |S| = 4 with
# a = [2, 1, 1, 1], d = 3, need a separation (and a limit: getMaxActiveCuts45).
#
# - Columns carry their route (RouteData); Coluna computes each cut coefficient with
#   computecoeff, same rule as the C++ labeling.
# - Limited memory (Pecin et al. 2017), R1Memory:
#   :vertex  memory M ⊇ S (customers): walking the route, arriving at a customer outside M
#            resets the counter;
#   :arc     memory A (arcs, route direction): traversing an arc outside A resets the
#            counter (tighter: only the arcs the LP routes use between two visits to S);
#   :full    no reset.
#   A visit to u ∈ S adds a(u); at d the coefficient grows by 1 and the counter loses d.
#   The coefficient is <= the full-memory one, so the cut stays valid. The memory is built
#   from the LP routes so that the violation is the same as with full memory (r1Memory /
#   r1MemoryArcs); a cut that the LP escapes later (violated with full memory, not with its
#   memory) is replaced by one with a larger memory.
# - Pricing: the cut duals sigma <= 0 are passed to the C++ library (setRank1Cuts) before
#   every solveSpprc call; the labeling charges -sigma each time a route completes 2
#   visits to S. The C++ library does not return the route reduced costs, so the
#   penalties are added here, in submitRoutesToColuna.
# - Separation: in the cut callback, after CVRPSEP. All triples of customers are checked
#   against the master solution; the most violated ones are added.
#
# Duals: with smoothing stabilization the pricing must use the smoothed duals (the arc
# reduced costs given to the callback are computed with them). Coluna stores the real LP
# duals in the master constraints (getcurincval), so the smoothed dual solution is taken
# from get_stab_dual_sol (wrapped below) to keep arcs and cuts consistent. Coluna computes
# the real reduced cost of the columns itself (_nonrobust_cuts_contrib).

const UseRank1Cuts      = true
const R1RootOnly        = false  # separate only at the root (rootDone[] = false)
const R1OnlyIfNoCapCuts = false  # separate only in rounds where CVRPSEP found no cut
const R1MaxCutsPerRound = 25     # cuts added per separation round, most violated first
# Memory enlargements count in R1MaxCutsPerRound (true: the old rule). With arc memory a cut
# is enlarged ~3 times, which used the whole budget and left no room for new cuts.
const R1EnlargeInBudget = false
const R1MinViolation    = 0.02   # lhs > 1 + R1MinViolation
const R1DualTol         = 1e-9
# :arc, :vertex or :full (see above); env R1_MEMORY overrides it (test runs)
const R1Memory          = Symbol(get(ENV, "R1_MEMORY", "arc"))
const R1LimitedMemory   = R1Memory !== :full
# Arc memory: also store the reverse of every arc (a column going through the same stretch
# backwards keeps its counter: fewer enlargements, slightly larger memory).
# env R1_ARC_BOTH = 1 / 0 overrides it (test runs)
const R1ArcBothDirections = get(ENV, "R1_ARC_BOTH", "0") == "1"
const R1CutMinAge       = 2      # CutCleanup: remove a rank-1 cut after this many calls with dual 0
# |S| = 4 cuts, multipliers (2/3, 1/3, 1/3, 1/3) (Pecin et al. 2017), separated by enumeration
# of the connected 4-sets (see r1Candidates4). env R1_SEP4 = 0 / 1 overrides it (test runs).
const R1Sep4            = get(ENV, "R1_SEP4", "1") == "1"
const R1MaxCuts4PerRound = 10    # 4-cuts added per round (own budget), most violated first
const R1A4              = [2, 1, 1, 1]   # numerators; the 2 goes to one customer of S
const R1D4              = 3
# 4-cuts only when the SR rounds tail off (as Pecin et al. 2017 do with the larger cuts):
#  - root: the master LP closed less than R1Tail4Gap of the gap (PB - LP) per round, on
#    average over the last R1Tail4Rounds rounds (same measure as the cut stop rule, which
#    uses CutTailGap = 2% over 3 rounds). From then on they stay on, also in the tree;
#  - any node: a round where the SR separation finds no violated cut (with room for one):
#    the 4-cuts are tried in the same round (else Coluna would end the cut rounds).
# env R1_SEP4_TAIL = 0: 4-cuts in every round (the old rule).
const R1Sep4Tail        = get(ENV, "R1_SEP4_TAIL", "1") == "1"
const R1Tail4Rounds     = 2
const R1Tail4Gap        = parse(Float64, get(ENV, "R1_TAIL4_GAP", "0.05"))   # env: test runs
const r1Sep4On          = Ref(false)   # the root turned the 4-cuts on (sticky)
const r1Sep4OnRound     = Ref(0)       # root round where they were turned on (0: never)

# Stop rule for the cut rounds (capacity + rank-1), checked at the start of every cut
# callback (capacityCutCallback, model.jl). When it fires, no cut is added, so Coluna ends
# the cut rounds of the node.
#  - time: the last exact pricing call took more than CutStopExactTime seconds (any node);
#  - tailing off (root only): over the last CutTailRounds rounds the master LP value closed
#    less than CutTailGap of the gap (PB - LP) each round on average (VRPSolver: 2%, 3).
const CutStopExactTime = 3.0
const CutTailRounds    = 3
const CutTailGap       = 0.02
# At most this many rank-1 cuts are active in the master: the C++ labeling keeps one bit
# per cut with sigma < 0 (MaxActiveCuts in LabelingConstants.h, read in rank1Reset!).
const R1MaxActive       = Ref(0)
# Same for the general cuts (|S| = 4): one counter byte per cut (MaxActiveCuts45, read in
# rank1Reset! from getMaxActiveCuts45).
const R1MaxActive45     = Ref(0)

struct RouteData <: BD.AbstractCustomVarData
    route::Vector{Int}           # 0 c1 ... ck 0
end
# Coluna's pool compares custom data with == (same column = same route)
Base.:(==)(a::RouteData, b::RouteData) = a.route == b.route
Base.hash(a::RouteData, h::UInt) = hash(a.route, hash(:RouteData, h))

struct R1CutData <: BD.AbstractCustomConstrData
    S::Vector{Int}               # customers (3-cuts: sorted)
    M::BitSet                    # vertex memory, S ⊆ M (R1Memory = :vertex / :full)
    A::Set{NTuple{2,Int}}        # arc memory (R1Memory = :arc)
    a::Vector{Int}               # multiplier of S[i] is a[i] / d, 1 <= a[i] < d
    d::Int                       # common denominator
    rhs::Int                     # floor(sum(a) / d)
end
R1CutData(S, M, A, a, d) = R1CutData(S, M, A, a, d, sum(a) ÷ d)
memSize(d::R1CutData) = R1Memory === :arc ? length(d.A) : length(d.M)

# The SR cut (multiplier 1/2): the only form separated for now
const R1A3 = [1, 1, 1]
const R1D3 = 2
# Identity of a cut: the same S with the multipliers on other customers is another cut
r1Key(S, a) = (S, a)
r1Key(d::R1CutData) = (d.S, d.a)

# Numerator a(u) of customer u (0 if u ∉ S)
@inline function r1Mult(u, d::R1CutData)
    S = d.S
    for i in eachindex(S)
        S[i] == u && return d.a[i]
    end
    return 0
end

# Full memory: floor(sum a(u) over the visits to S / d) (SR: floor(visits / 2))
@inline function r1CoefFull(route::Vector{Int}, d::R1CutData)
    cnt = 0
    for u in route
        cnt += r1Mult(u, d)
    end
    return cnt ÷ d.d
end

# Counter update at a visit: counter < d and a(u) < d, so the coefficient grows by <= 1
@inline function r1Step(cnt, coef, m, dd)
    cnt += m
    cnt >= dd && (coef += 1; cnt -= dd)
    return cnt, coef
end

# Vertex memory: the rule of the C++ labeling (reset outside M, then the S update)
@inline function r1CoefVertex(route::Vector{Int}, d::R1CutData)
    M = d.M
    cnt = 0; coef = 0
    for u in route
        u == 0 && continue                       # depot: start (counter 0) or end
        if !(u in M)
            cnt = 0                              # left the memory: forget
        else
            m = r1Mult(u, d)
            m > 0 && ((cnt, coef) = r1Step(cnt, coef, m, d.d))
        end
    end
    return coef
end

# Arc memory: the rule of the C++ labeling (state &= keepArc(i, j), then the S update)
@inline function r1CoefArc(route::Vector{Int}, d::R1CutData)
    A = d.A
    cnt = 0; coef = 0; prev = 0
    for u in route
        if u == 0                                # depot: start (counter 0) or end
            prev = 0
            continue
        end
        (prev, u) in A || (cnt = 0)              # arc outside the memory: forget
        m = r1Mult(u, d)
        m > 0 && ((cnt, coef) = r1Step(cnt, coef, m, d.d))
        prev = u
    end
    return coef
end

@inline r1Coef(route::Vector{Int}, d::R1CutData) =
    R1Memory === :arc ? r1CoefArc(route, d) : r1CoefVertex(route, d)

# Walks a route with the full-memory counter and calls f(open, q) for every stretch that
# adds to the coefficient: open = position of the visit that started the counter (from 0),
# q = position of the visit where it reaches d. A remainder > 0 after the step continues
# from q (the stretch up to q is already in the memory). SR: the two paired visits.
@inline function r1Stretches(f, r::Vector{Int}, d::R1CutData)
    cnt = 0; open = 0
    for (q, u) in enumerate(r)
        m = r1Mult(u, d)
        m > 0 || continue
        cnt == 0 && (open = q)
        cnt += m
        if cnt >= d.d
            f(open, q)
            cnt -= d.d
            open = cnt > 0 ? q : 0
        end
    end
    return
end

# Smallest vertex memory that keeps every route at its full-memory coefficient:
# S + the customers of the stretches that add to the coefficient (r1Stretches).
function r1Memory(d::R1CutData, routes)
    M = BitSet(d.S)
    for r in routes
        r1Stretches(r, d) do open, q
            for p in (open + 1):(q - 1)
                r[p] != 0 && push!(M, r[p])
            end
        end
    end
    return M
end

# Smallest arc memory that keeps every route at its full-memory coefficient: the arcs of
# the stretches that add to the coefficient (r1Stretches).
function r1MemoryArcs(d::R1CutData, routes)
    A = Set{NTuple{2,Int}}()
    for r in routes
        r1Stretches(r, d) do open, q
            for p in open:(q - 1)
                push!(A, (r[p], r[p + 1]))
                R1ArcBothDirections && push!(A, (r[p + 1], r[p]))
            end
        end
    end
    return A
end

const noArcs = Set{NTuple{2,Int}}()

Coluna.MathProg.computecoeff(v::RouteData, c::R1CutData) = Float64(r1Coef(v.route, c))
# Coluna's MOI.submit of a user cut calls computecoeff for every column with custom data,
# also for robust cuts (capacity cuts, custom data = nothing): no non-robust part.
Coluna.MathProg.computecoeff(::RouteData, ::Nothing) = 0.0

# ---- duals used by the pricing ---------------------------------------------------------

const r1SepDualSol = Ref{Any}(nothing)     # dual solution given to the last pricing round

function Coluna.ColGen.get_stab_dual_sol(stab::Coluna.Algorithm.ColGenStab,
                                         phase::Coluna.ColGen.AbstractColGenPhase,
                                         mast_dual_sol::Coluna.MathProg.DualSolution)
    sol = invoke(Coluna.ColGen.get_stab_dual_sol,
                 Tuple{Coluna.Algorithm.ColGenStab, Any, Any}, stab, phase, mast_dual_sol)
    r1SepDualSol[] = sol
    return sol
end

function Coluna.ColGen.get_stab_dual_sol(stab::Coluna.Algorithm.NoColGenStab,
                                         phase::Coluna.ColGen.AbstractColGenPhase,
                                         mast_dual_sol::Coluna.MathProg.DualSolution)
    r1SepDualSol[] = mast_dual_sol
    return mast_dual_sol
end

# Cuts with sigma < 0 in the current pricing round: (cut data, sigma)
const r1Active   = Tuple{R1CutData,Float64}[]
const r1CustStart = Cint[]     # cut c: customers r1Custs[r1CustStart[c]+1 .. r1CustStart[c+1]]
const r1Custs    = Cint[]
const r1Mults    = Cint[]      # numerators a, same layout as r1Custs
const r1Denoms   = Cint[]
const r1Duals    = Float64[]
const r1Ids      = Cint[]
const r1MemStart = Cint[]
const r1MemData  = Cint[]      # customers (vertex memory) or arc pairs i, j (arc memory)
const r1Complete = Ref(true)   # false: more cuts with sigma < 0 than the labeling handles

# Stats: pricing calls with cuts, max cuts in one call, separation rounds, cuts added,
# positive duals seen (sign check), calls without exact bound (too many cuts),
# memories enlarged, sum of |M| of the added cuts, 4-cuts added
const r1Stats = zeros(Int, 9)
const r1Time4 = Ref(0.0)       # time in the 4-set enumeration (s)

# Reads the cut duals and loads them in the C++ library. Call before every solveSpprc.
function r1LoadPricingCuts!(cbdata)
    empty!(r1Active)
    UseRank1Cuts || return
    MP     = Coluna.MathProg
    master = cbdata.form.parent_formulation
    sol    = r1SepDualSol[]

    if sol === nothing
        for (_, constr) in MP.getconstrs(master)
            constr.custom_data isa R1CutData || continue
            σ = MP.getcurincval(master, constr)
            σ > R1DualTol && (r1Stats[5] += 1)
            σ < -R1DualTol && push!(r1Active, (constr.custom_data, σ))
        end
    else
        for (constrid, σ) in sol
            constrid.custom_family_id == -1 && continue
            constr = MP.getconstr(master, constrid)
            constr.custom_data isa R1CutData || continue
            σ > R1DualTol && (r1Stats[5] += 1)
            σ < -R1DualTol && push!(r1Active, (constr.custom_data, σ))
        end
    end

    empty!(r1CustStart); empty!(r1Custs); empty!(r1Mults); empty!(r1Denoms)
    empty!(r1Duals); empty!(r1Ids); empty!(r1MemStart); empty!(r1MemData)
    push!(r1MemStart, 0); push!(r1CustStart, 0)
    for (k, (d, σ)) in enumerate(r1Active)
        append!(r1Custs, d.S); append!(r1Mults, d.a); push!(r1CustStart, length(r1Custs))
        push!(r1Denoms, d.d); push!(r1Duals, σ); push!(r1Ids, k)
        if R1Memory === :arc
            for (i, j) in d.A
                push!(r1MemData, i, j)
            end
            push!(r1MemStart, length(r1MemData) ÷ 2)
        else
            append!(r1MemData, d.M)
            push!(r1MemStart, length(r1MemData))
        end
    end
    loaded = ccall((:setRank1CutsGen, LIB), Cint,
                   (Cint, Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint}, Ptr{Cdouble}, Ptr{Cint},
                    Ptr{Cint}, Ptr{Cint}, Cint),
                   length(r1Duals), r1CustStart, r1Custs, r1Mults, r1Denoms, r1Duals, r1Ids,
                   r1MemStart, r1MemData, R1Memory === :arc ? 1 : 0)
    r1Complete[] = loaded >= 0
    r1Complete[] || (r1Stats[6] += 1)
    if !isempty(r1Active)
        r1Stats[1] += 1
        r1Stats[2] = max(r1Stats[2], length(r1Active))
    end
    return
end

# Reduced-cost contribution of the cuts to a route: -sum sigma * coef >= 0
function r1RoutePenalty(route::Vector{Int})
    pen = 0.0
    for (d, σ) in r1Active
        c = r1Coef(route, d)
        c > 0 && (pen -= σ * c)
    end
    return pen
end

# ---- separation ------------------------------------------------------------------------

# Adds up to R1MaxCutsPerRound violated cuts; returns the number added.
function r1Separate(cbdata, model, n::Int)
    UseRank1Cuts || return 0
    (R1RootOnly && rootDone[]) && return 0
    MP     = Coluna.MathProg
    master = cbdata.form

    activeConstrs = Dict{Tuple{Vector{Int},Vector{Int}},Any}()   # (S, a) -> active constraint
    for (_, constr) in MP.getconstrs(master)
        constr.custom_data isa R1CutData || continue
        MP.iscuractive(master, constr) && (activeConstrs[r1Key(constr.custom_data)] = constr)
    end

    # Columns with value > 0: routes and visits per customer
    vals   = Float64[]
    routes = Vector{Vector{Int}}()
    lists  = Vector{Vector{Tuple{Int,Int}}}()      # (customer, visits)
    for (varid, val) in cbdata.orig_sol
        val > 1e-6 || continue
        var = MP.getvar(master, varid)
        var.custom_data isa RouteData || continue
        cnt = Dict{Int,Int}()
        for u in var.custom_data.route
            u != 0 && (cnt[u] = get(cnt, u, 0) + 1)
        end
        push!(vals, val); push!(routes, var.custom_data.route)
        push!(lists, [(u, a) for (u, a) in cnt])
    end
    isempty(vals) && return 0

    lim       = 1.0 + R1MinViolation  # new SR cuts (rhs 1)
    fullM     = BitSet(1:(n - 1))
    # New cut with multipliers a/dd and the memory of the current LP routes
    function createR1Cut(S, a, dd)
        full = R1CutData(S, fullM, noArcs, a, dd)
        R1Memory === :arc    && return R1CutData(S, BitSet(S), r1MemoryArcs(full, routes), a, dd)
        R1Memory === :vertex && return R1CutData(S, r1Memory(full, routes), noArcs, a, dd)
        return full
    end

    added     = 0
    violEnl   = Float64[]          # true violations (lhs - rhs, LP values) of the enlarged cuts
    violNew   = Float64[]          # true violations of the new cuts
    nCands    = 0

    # Active cuts the LP escapes through the memory (violated with full memory, not with M):
    # replaced by a cut with a larger memory; the old one is deactivated.
    if R1LimitedMemory
        for (_, constr) in collect(activeConstrs)
            (R1EnlargeInBudget && added >= R1MaxCutsPerRound) && break
            old = constr.custom_data
            lhsFull = 0.0; lhsM = 0.0
            for c in eachindex(vals)
                lhsFull += vals[c] * r1CoefFull(routes[c], old)
                lhsM    += vals[c] * r1Coef(routes[c], old)
            end
            (lhsFull > old.rhs + R1MinViolation && lhsM <= old.rhs + 1e-6) || continue
            newd = R1Memory === :arc ?
                R1CutData(old.S, old.M, union(old.A, r1MemoryArcs(old, routes)), old.a, old.d) :
                R1CutData(old.S, union(old.M, r1Memory(old, routes)), noArcs, old.a, old.d)
            lhsNew = 0.0
            for c in eachindex(vals)
                lhsNew += vals[c] * r1Coef(routes[c], newd)
            end
            push!(violEnl, lhsNew - newd.rhs)
            MP.deactivate!(master, constr)
            MOI.submit(model, MOI.UserCut(cbdata),
                       JuMP.ScalarConstraint(JuMP.AffExpr(0.0), MOI.LessThan(Float64(newd.rhs))),
                       newd)
            added += 1
            r1Stats[7] += 1
            r1Stats[8] += memSize(newd)
        end
    end

    # an enlargement replaces a cut: the number of active cuts does not change.
    # SR cuts and general cuts have their own limits (bitset / counter bytes in the labeling).
    nActive45 = count(k -> k[2] != R1A3, keys(activeConstrs))
    nActiveSr = length(activeConstrs) - nActive45
    room  = min(R1MaxCutsPerRound - (R1EnlargeInBudget ? added : 0), R1MaxActive[] - nActiveSr)
    room4 = R1Sep4 ? min(R1MaxCuts4PerRound, R1MaxActive45[] - nActive45) : 0
    want4 = r1Sep4Wanted()                # SR rounds tailing off (or the root turned them on)
    if room <= 0 && (room4 <= 0 || !want4)
        r1Stats[3] += 1
        r1PrintRound(violNew, violEnl, nCands, length(activeConstrs),
                     R1EnlargeInBudget && added >= R1MaxCutsPerRound ?
                         "per-round limit used by the enlargements"
                                                : "active-cut limit reached")
        return added
    end

    # Upper bound of the lhs of S = {i,j,k}: W(i,j) + W(i,k) + W(j,k) + D(i) + D(j) + D(k)
    # with W(i,j) = sum val*a_i*a_j and D(i) = sum val*floor(a_i/2)
    # (floor((a+b+c)/2) <= ab + ac + bc + floor(a/2) + floor(b/2) + floor(c/2)).
    # D3(i) = sum val*floor(2 a_i/3): same bound for the 4-cuts (r1Candidates4).
    W = zeros(n, n); D = zeros(n); D3 = zeros(n)
    V = zeros(Int, length(vals), n)
    for (c, lst) in enumerate(lists)
        v = vals[c]
        for (i, a) in lst
            V[c, i] = a
            D[i]  += v * (a ÷ 2)
            D3[i] += v * ((2 * a) ÷ 3)
            for (j, b) in lst
                i < j && (W[i, j] += v * a * b; W[j, i] = W[i, j])
            end
        end
    end

    # SR cuts (|S| = 3, a = R1A3, d = R1D3, rhs 1)
    cands = Tuple{Float64,Vector{Int}}[]
    for i in 1:(room > 0 ? n - 1 : 0), j in (i + 1):(n - 1)   # no room: no SR enumeration
        wij = W[i, j] + D[i] + D[j]
        for k in (j + 1):(n - 1)
            wij + W[i, k] + W[j, k] + D[k] > lim || continue
            lhs = 0.0
            for c in eachindex(vals)
                s = V[c, i] + V[c, j] + V[c, k]
                s >= 2 && (lhs += vals[c] * (s ÷ 2))
            end
            lhs > lim || continue
            S = [i, j, k]                         # allocated only for violated triples
            haskey(activeConstrs, r1Key(S, R1A3)) || push!(cands, (lhs, S))
        end
    end

    sort!(cands, by = first, rev = true)
    nNew = 0
    for (lhs, S) in cands
        nNew >= room && break
        d = createR1Cut(S, R1A3, R1D3)
        MOI.submit(model, MOI.UserCut(cbdata),
                   JuMP.ScalarConstraint(JuMP.AffExpr(0.0), MOI.LessThan(Float64(d.rhs))), d)
        nNew += 1
        r1Stats[8] += memSize(d)
        push!(violNew, lhs - d.rhs)
    end
    nCands = length(cands)

    # 4-cuts (|S| = 4, a = R1A4 with the 2 on one customer, d = R1D4, rhs 1)
    # No violated SR cut although there was room: the SR rounds are over, try the 4-cuts now.
    if !want4 && R1Sep4 && room > 0 && nCands == 0
        want4 = true
        if !rootDone[] && !r1Sep4On[]
            r1Sep4On[] = true
            r1Sep4OnRound[] = length(rootLpHist)
            println("Rank-1: no violated SR cut at the root, 4-cuts on (round ",
                    r1Sep4OnRound[], ")")
        end
    end
    viol4 = Float64[]; nCands4 = 0
    if room4 > 0 && want4
        t0 = time()
        cands4 = r1Candidates4(n, vals, V, W, D3, lim, activeConstrs)
        r1Time4[] += time() - t0
        nCands4 = length(cands4)
        sort!(cands4, by = first, rev = true)
        for (lhs, S, a) in cands4
            length(viol4) >= room4 && break
            d = createR1Cut(S, a, R1D4)
            MOI.submit(model, MOI.UserCut(cbdata),
                       JuMP.ScalarConstraint(JuMP.AffExpr(0.0), MOI.LessThan(Float64(d.rhs))), d)
            r1Stats[8] += memSize(d)
            push!(viol4, lhs - d.rhs)
        end
    end

    added += nNew + length(viol4)
    r1Stats[3] += 1
    r1Stats[4] += nNew + length(viol4)
    r1Stats[9] += length(viol4)
    r1PrintRound(violNew, violEnl, nCands, length(activeConstrs), "";
                 viol4 = viol4, nCands4 = nCands4, sep4 = room4 > 0 && want4)
    return added
end

# Separate the 4-cuts in this round? (see R1Sep4Tail). Root: checks the tailing off of the
# master LP over the last rounds (rootLpHist, filled by cutStopRule at the start of the same
# cut callback) and turns the 4-cuts on for good. Tree: only if the root turned them on.
function r1Sep4Wanted()
    R1Sep4 || return false
    R1Sep4Tail || return true
    r1Sep4On[] && return true
    rootDone[] && return false
    k = length(rootLpHist)
    (k > R1Tail4Rounds && isfinite(ubArcFixing[])) || return false
    old  = rootLpHist[k - R1Tail4Rounds]
    gap0 = ubArcFixing[] - old
    closed = gap0 > 1e-9 ? (rootLpHist[k] - old) / gap0 / R1Tail4Rounds : 1.0
    closed < R1Tail4Gap || return false
    r1Sep4On[] = true
    r1Sep4OnRound[] = k
    println("Rank-1: SR rounds tail off (", round(100 * closed, digits = 2),
            "% of the gap per round over the last ", R1Tail4Rounds, " rounds, LP ",
            round(rootLpHist[k], digits = 4), "), 4-cuts on (root round ", k, ")")
    flush(stdout)
    return true
end

# Violated 4-cuts by enumeration: S = {i < j < k < l}, multipliers 2/3 on one customer t ∈ S
# and 1/3 on the others, rhs 1:
#   lhs_t(S) = sum_c val_c * floor((V[c,i] + V[c,j] + V[c,k] + V[c,l] + V[c,t]) / 3).
# For each S only the best t is kept. Returns (lhs, S, a) with lhs > lim, not active.
#
# Pruning: for a route with visits v_u to S and weights w_u <= 2,
#   floor(sum w_u v_u / 3) <= sum_{x<y in S} v_x v_y + sum_u floor(2 v_u / 3),
# (one customer visited: floor(w v/3) <= floor(2v/3); two or more: the products are
# >= sum v - 1 >= floor(2 sum v / 3)), so lhs_t(S) <= sum of the 6 W + sum of the 4 D3.
# Only connected sets: every customer of S shares an LP route with another one (else the
# cut is a weaker 3-cut in disguise), so l must have W > 0 with i, j or k.
function r1Candidates4(n::Int, vals::Vector{Float64}, V::Matrix{Int}, W::Matrix{Float64},
                       D3::Vector{Float64}, lim::Float64, activeConstrs)
    cands = Tuple{Float64,Vector{Int},Vector{Int}}[]
    nR = length(vals)
    # Neighbours (W > 0) and the largest W of each customer: bound before the l loop
    nb   = [Int[] for _ in 1:n]
    wMax = zeros(n)
    for u in 1:(n - 1), w in 1:(n - 1)
        if u != w && W[u, w] > 1e-9
            push!(nb[u], w)
            wMax[u] = max(wMax[u], W[u, w])
        end
    end
    d3Max = maximum(D3)
    # routes visiting each customer
    routesOf = [Int[] for _ in 1:n]
    for c in 1:nR, u in 1:(n - 1)
        V[c, u] > 0 && push!(routesOf[u], c)
    end
    isL = falses(n)                      # candidate l of the current triple
    mark = zeros(Int, nR)                # route already counted for the current S
    stamp = 0

    for i in 1:(n - 1), j in (i + 1):(n - 1)
        bij = W[i, j] + D3[i] + D3[j]
        for k in (j + 1):(n - 1)
            tri = bij + W[i, k] + W[j, k] + D3[k]
            # best possible l: W with each of i, j, k plus its D3
            tri + wMax[i] + wMax[j] + wMax[k] + d3Max > lim || continue

            # candidates l > k connected to the triple
            lsList = Int[]
            for u in (i, j, k), l in nb[u]
                (l > k && !isL[l]) && (isL[l] = true; push!(lsList, l))
            end
            for l in lsList
                isL[l] = false
                tri + W[i, l] + W[j, l] + W[k, l] + D3[l] > lim || continue
                # connected: i, j, k each share a route with another customer of S
                (W[i, j] + W[i, k] + W[i, l] > 0 && W[j, i] + W[j, k] + W[j, l] > 0 &&
                 W[k, i] + W[k, j] + W[k, l] > 0) || continue

                # exact lhs for the 4 positions of the 2/3, over the routes visiting S
                stamp += 1
                l1 = l2 = l3 = l4 = 0.0
                for u in (i, j, k, l), c in routesOf[u]
                    mark[c] == stamp && continue
                    mark[c] = stamp
                    a, b, e, f = V[c, i], V[c, j], V[c, k], V[c, l]
                    s = a + b + e + f
                    s + max(a, b, e, f) >= 3 || continue
                    v = vals[c]
                    l1 += v * ((s + a) ÷ 3); l2 += v * ((s + b) ÷ 3)
                    l3 += v * ((s + e) ÷ 3); l4 += v * ((s + f) ÷ 3)
                end
                best = max(l1, l2, l3, l4)
                best > lim || continue
                t = best == l1 ? 1 : best == l2 ? 2 : best == l3 ? 3 : 4
                S = [i, j, k, l]
                a = [1, 1, 1, 1]; a[t] = 2
                haskey(activeConstrs, r1Key(S, a)) || push!(cands, (best, S, a))
            end
        end
    end
    return cands
end

# One line per separation round with the true violations (lhs - 1 with the LP values of
# the columns). Coluna's own "avg. viol." line is wrong for these cuts: it adds the
# coefficient of every master column without its value.
function r1PrintRound(violNew, violEnl, nCands, nActive, noRoom::String;
                      viol4 = Float64[], nCands4 = 0, sep4 = false)
    st(v) = isempty(v) ? "" :
        string(" (avg. viol. ", round(sum(v) / length(v), digits = 3),
               ", max. viol. ", round(maximum(v), digits = 3), ")")
    # noRoom != "": no room for new cuts, the triples were not enumerated
    println("Rank-1 separation: ", length(violNew), " new cuts", st(violNew),
            isempty(noRoom) ? string(" of ", nCands, " violated") : "",
            sep4 ? string("; ", length(viol4), " new 4-cuts", st(viol4), " of ", nCands4,
                          " violated") : "",
            "; ", length(violEnl), " memories enlarged", st(violEnl),
            "; ", nActive, " active before the round",
            isempty(noRoom) ? "" : string(" (no new cuts: ", noRoom, ")"))
    flush(stdout)                  # progress visible in the log while the run goes on
    return
end

# ---- setup / report --------------------------------------------------------------------

const rootLpHist  = Float64[]   # master LP value at each root cut round
const cutStopStat = zeros(Int, 2) # times fired: [time, tailing off]

function cutStopRule(cbdata)
    lp = Coluna.ColunaBase.getvalue(cbdata.orig_sol)
    if tLastExact[] > CutStopExactTime
        cutStopStat[1] += 1
        println("Cut stop: last exact pricing ", round(tLastExact[], digits = 2), " s > ",
                CutStopExactTime, " s (LP ", round(lp, digits = 4), rootDone[] ? ")" : ", root)")
        flush(stdout)
        return true
    end
    rootDone[] && return false

    push!(rootLpHist, lp)
    k = length(rootLpHist)
    if k > CutTailRounds && isfinite(ubArcFixing[])
        old  = rootLpHist[k - CutTailRounds]
        gap0 = ubArcFixing[] - old
        # average fraction of the gap closed per round over the last CutTailRounds rounds
        closed = gap0 > 1e-9 ? (lp - old) / gap0 / CutTailRounds : 1.0
        if closed < CutTailGap
            cutStopStat[2] += 1
            println("Cut stop: root tailing off, ", round(100 * closed, digits = 2),
                    "% of the gap per round over the last ", CutTailRounds,
                    " rounds (LP ", round(lp, digits = 4), ")")
            flush(stdout)
            return true
        end
    end
    return false
end

function rank1Reset!()
    empty!(rootLpHist)
    fill!(cutStopStat, 0)
    r1SepDualSol[] = nothing
    empty!(r1Active)
    fill!(r1Stats, 0)
    r1Complete[] = true
    R1MaxActive[] = ccall((:getMaxActiveCuts, LIB), Cint, ())
    R1MaxActive45[] = ccall((:getMaxActiveCuts45, LIB), Cint, ())
    r1Time4[] = 0.0
    r1Sep4On[] = false
    r1Sep4OnRound[] = 0
    return
end

function rank1Print()
    println("Cut stop rule: ", cutStopStat[1], " stops by pricing time (> ", CutStopExactTime,
            " s), ", cutStopStat[2], " by root tailing off; root rounds ", length(rootLpHist))
    UseRank1Cuts || return
    println("Rank-1 cuts: ", r1Stats[4], " added in ", r1Stats[3], " separation rounds",
            " (max ", R1MaxCutsPerRound, " per round, ", R1MaxActive[], " active)")
    println("  pricing calls with cuts: ", r1Stats[1], ", max cuts with dual < 0: ", r1Stats[2])
    R1Sep4 && println("  4-cuts (2/3, 1/3, 1/3, 1/3): ", r1Stats[9], " added (max ",
                      R1MaxCuts4PerRound, " per round, ", R1MaxActive45[], " active), ",
                      "enumeration ", round(r1Time4[], digits = 2), " s; ",
                      !R1Sep4Tail ? "every round" :
                      r1Sep4On[] ? string("on from root round ", r1Sep4OnRound[]) :
                                   "never turned on at the root")
    R1LimitedMemory && println("  limited ", R1Memory,
                               R1Memory === :arc && R1ArcBothDirections ? " (both directions)" : "",
                               " memory: ", r1Stats[7],
                               " memories enlarged, mean ", R1Memory === :arc ? "|A| " : "|M| ",
                               round(r1Stats[8] / max(1, r1Stats[4] + r1Stats[7]), digits = 1))
    r1Stats[5] > 0 && println("  WARNING: ", r1Stats[5], " cut duals > 0 (sign convention?)")
    r1Stats[6] > 0 && println("  WARNING: ", r1Stats[6], " pricing calls with too many cuts (no exact bound)")
    return
end
