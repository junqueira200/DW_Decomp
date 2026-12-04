# Root-only E-n101 run (no strong branching) that saves the input of every EXACT pricing call
# with rank-1 cuts: reduced costs + loaded cuts (arc or vertex memory).
# usage: DUMP_FILE=out.jls julia root_dump.jl <instance> <primalBound>   (cwd = Coluna)
using JuMP, BlockDecomposition, Coluna, Serialization
const BD  = BlockDecomposition
const MOI = JuMP.MOI
using CVRPLIB
include(joinpath(pwd(), "instanceCVRP.jl"))

const pricingDumps = Vector{Dict{Symbol,Any}}()
const pendingDump  = Ref{Any}(nothing)
# Duals of the master rows visit[i] (customer i) and numVeicles, as used by the pricing
# (the smoothed duals when stabilization is on).
function masterDuals(cbdata)
    MP = Coluna.MathProg
    master = cbdata.form.parent_formulation
    pis = Dict{Int,Float64}(); mu = 0.0
    function take(constr, σ)
        nm = MP.getname(master, constr)
        if startswith(nm, "visit[")
            pis[parse(Int, nm[7:end-1])] = σ
        elseif startswith(nm, "numVeicles")
            mu = σ
        end
    end
    sol = r1SepDualSol[]
    if sol === nothing
        for (_, constr) in MP.getconstrs(master)
            take(constr, MP.getcurincval(master, constr))
        end
    else
        for (constrid, σ) in sol
            take(MP.getconstr(master, constrid), σ)
        end
    end
    return pis, mu
end
function dumpPricing(cbdata)
    isempty(r1Duals) && (pendingDump[] = nothing; return)
    pis, mu = masterDuals(cbdata)
    pendingDump[] = Dict{Symbol,Any}(:piCust => pis, :muVeh => mu,
        :rc => copy(vetReducedCosts), :custs => copy(r1Custs), :duals => copy(r1Duals),
        :ids => copy(r1Ids), :memStart => copy(r1MemStart), :memData => copy(r1MemData),
        :arc => R1Memory === :arc, :rootRound => length(rootLpHist))
end
function dumpMarkExact(t)
    d = pendingDump[]
    d === nothing && return
    d[:tExact] = t
    push!(pricingDumps, d)
    pendingDump[] = nothing
end

# model.jl with the two hooks
let path = joinpath(pwd(), "model.jl"), src = read(path, String)
    a = "@ctime \"rank-1 duals\" r1LoadPricingCuts!(cbdata)"
    b = "        tExact[] += tCall\n"
    @assert count(a, src) == 1 && count(b, src) == 1
    src = replace(src, a => a * "; dumpPricing(cbdata)", b => "        tExact[] += tCall; dumpMarkExact(tCall)\n")
    include_string(Main, src, path)
end

strongBranchingAlgo() = Coluna.Algorithm.ClassicBranching(rules = branchingRules())
function Coluna.TreeSearch.stop(space::Coluna.Algorithm.BaBSearchSpace, untreated_nodes)
    Coluna.Algorithm._update_global_dual_bound!(space, space.reformulation, untreated_nodes)
    space.nb_untreated_nodes = length(untreated_nodes)
    return space.nb_nodes_treated >= 1
end
instStr = ARGS[1]
CVRPLIB.cache_loaded[] = true; CVRPLIB.instance_id_cache[instStr] = 0
haskey(ENV, "NG_SIZE") && ccall((:setNgSetSize, LIB), Cvoid, (Cint,), parse(Int, ENV["NG_SIZE"]))
global inst::CvrpData = createInstance(instStr)
haskey(ENV, "NG_HOT") && ccall((:setNgHotCustomers, LIB), Cvoid, (Cint,), parse(Int, ENV["NG_HOT"]))
println("R1Memory = ", R1Memory, ", ng size = ", get(ENV, "NG_SIZE", "8"), ", hot k = ", get(ENV, "NG_HOT", "4"))
global vetReducedCosts::Vector{Float64}       = zeros(inst.n*inst.n)
global vetRoutesOutput::Vector{Cint}          = zeros(Cint, getSizeVetRoutesOutput())
global vetReducedCostsRoutes::Vector{Float64} = zeros(getMaxNumberOfRoutes())
global vetArcMin::Vector{Float64}             = zeros(inst.n*inst.n)
global removedArcs::BitVector                 = falses(inst.n*inst.n)
createModel(inst; primalBound = parse(Float64, ARGS[2]))
serialize(ENV["DUMP_FILE"], pricingDumps)
println("dump: ", length(pricingDumps), " exact calls with cuts -> ", ENV["DUMP_FILE"])
