# Offline exact-pricing benchmark on saved pricing inputs (dump.jl).
# usage: julia bench_pair.jl <instance> <dump.jls> <out.csv> [numCalls=10] [reps=5] [configs=g0,g4,p2,p4]
# config: g<k> = global top-k in every ng-set, p<k> = per-customer pair counts (swap),
#         a<k> = pair counts, only added (N(i) grows by up to k), h<k> = global top-k, only added,
#         n<k> = top-k hot h added to N(j) for j in base N(h), c<k> = clique of the top-k hot,
#         r1 / r2 = ng-sets from the reduced costs rc(j,i) / rc(j,i)+rc(i,j) (no hot)
using CVRPLIB, Serialization, Printf
const colunaDir = "/Users/igor/Documents/[08] Projetos/[16]_DW_Decomp/SPPRC/Coluna"
include(joinpath(colunaDir, "instanceCVRP.jl"))

instName = ARGS[1]
dumps    = deserialize(ARGS[2])
outCsv   = ARGS[3]
numCalls = length(ARGS) >= 4 ? parse(Int, ARGS[4]) : 10
reps     = length(ARGS) >= 5 ? parse(Int, ARGS[5]) : 5
ks       = length(ARGS) >= 6 ? String.(split(ARGS[6], ",")) : ["g0", "g4", "p2", "p4"]

CVRPLIB.cache_loaded[] = true; CVRPLIB.instance_id_cache[instName] = 0
haskey(ENV, "NG_SIZE") && ccall((:setNgSetSize, LIB), Cvoid, (Cint,), parse(Int, ENV["NG_SIZE"]))
println("ng-set size = ", get(ENV, "NG_SIZE", "default (8)"))
inst = createInstance(instName)
routesOut = zeros(Cint, getSizeVetRoutesOutput())
rcRoutes  = zeros(getMaxNumberOfRoutes())
ccall((:setNgHotMinIters, LIB), Cvoid, (Cint,), 0)

# Exact calls with rank-1 cuts loaded, numCalls of them evenly spaced.
cand = [i for (i, d) in enumerate(dumps) if get(d, :exact, true) && !isempty(d[:duals])]
sel  = unique(cand[round.(Int, range(1, length(cand), length = numCalls))])
println("dump: ", length(dumps), " calls, ", count(d -> get(d, :exact, true), dumps), " exact, ",
        length(cand), " exact with cuts; selected ", sel)

function price(d, kIn)
    k = kIn
    ccall((:setNgRcMode, LIB), Cvoid, (Cint,), k[1] == 'r' ? parse(Int, k[2:end]) : 0)
    k[1] == 'r' && (k = "g0")                  # r<mode>: reduced-cost ng-sets, no hot customers
    ccall((:setNgHotMode, LIB), Cvoid, (Cint,), k[1] in ('p', 'a') ? 1 : k[1] == 'n' ? 2 : k[1] == 'c' ? 3 : 0)
    ccall((:setNgHotSwap, LIB), Cvoid, (Cint,), k[1] in ('a', 'h', 'n', 'c') ? 0 : 1)
    ccall((:setNgHotMinIters, LIB), Cvoid, (Cint,), 0)
    ccall((:setNgHotCustomers, LIB), Cvoid, (Cint,), parse(Int, k[2:end]))
    if get(d, :arc, false)
        ccall((:setRank1CutsArc, LIB), Cint,
              (Cint, Ptr{Cint}, Ptr{Cdouble}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint}),
              length(d[:duals]), d[:custs], d[:duals], d[:ids], d[:memStart], d[:memData])
    else
        ccall((:setRank1Cuts, LIB), Cint,
              (Cint, Ptr{Cint}, Ptr{Cdouble}, Ptr{Cint}, Ptr{Cint}, Ptr{Cint}),
              length(d[:duals]), d[:custs], d[:duals], d[:ids], d[:memStart],
              haskey(d, :memData) ? d[:memData] : d[:memCusts])
    end
    rc   = copy(d[:rc])
    size = Ref{Cint}(0); complete = Ref{Cint}(0)
    t = @elapsed num = ccall((:solveSpprc, LIB), Cint,
            (Ptr{Cdouble}, Ptr{Cint}, Ref{Cint}, Ptr{Cdouble}, Cint, Ref{Cint}),
            rc, routesOut, size, rcRoutes, 1, complete)
    best = num > 0 ? minimum(rcRoutes[1:num]) : 0.0
    return t, num, best, complete[]
end

price(dumps[sel[1]], "g0")                         # warm-up (JIT)

open(outCsv, "w") do io
    println(io, "call;root_round;num_cuts;t_in_run_s;k;rep;time_s;num_routes;best_rc;complete")
    for rep in 1:reps, s in sel
        d = dumps[s]
        for k in circshift(ks, rep - 1)         # rotate the order of k between reps
            t, num, best, comp = price(d, k)
            @printf(io, "%d;%d;%d;%.4f;%s;%d;%.4f;%d;%.6f;%d\n", s, d[:rootRound],
                    length(d[:duals]), d[:tExact], k, rep, t, num, best, comp)
            flush(io)
        end
    end
end

# Summary per call and k: mean time over the reps
using Statistics
rows = [split(l, ';') for l in readlines(outCsv)[2:end]]
println("\ncall  round  cuts  t_run   ", join([@sprintf("%-4s mean(sd)   best_rc ", k) for k in ks]))
tot = Dict(k => 0.0 for k in ks)
for s in sel
    r = filter(x -> parse(Int, x[1]) == s, rows)
    @printf("%4d  %5s  %4s  %6.2f ", s, r[1][2], r[1][3], parse(Float64, r[1][4]))
    for k in ks
        ts = [parse(Float64, x[7]) for x in r if x[5] == k]
        b  = [parse(Float64, x[9]) for x in r if x[5] == k][1]
        tot[k] += mean(ts)
        @printf("  %6.2f(%4.2f) %9.3f", mean(ts), std(ts), b)
    end
    println()
end
println("total mean time: ", join(["$k $(round(tot[k], digits = 2)) s" for k in ks], ", "))
