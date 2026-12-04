# Customer duals (master row visit[i]) for one dumped pricing call, with the number of
# loaded rank-1 cuts containing the customer and the sum of their duals.
# usage: julia customer_duals.jl <instance> <dump.jls with :piCust> <callIndex> <out.csv>  (cwd = Coluna)
using CVRPLIB, Serialization, Printf
include(joinpath(pwd(), "instanceCVRP.jl"))
instName = ARGS[1]; dumps = deserialize(ARGS[2]); c = parse(Int, ARGS[3]); d = dumps[c]
CVRPLIB.cache_loaded[] = true; CVRPLIB.instance_id_cache[instName] = 0
cvrp, _, _ = readCVRPLIB(instName)
n = maximum(cvrp.customers) - 1
w, _ = createArcs(n, cvrp.weights)

cnt = Dict{Int,Int}(); sumD = Dict{Int,Float64}()
for k in 1:length(d[:duals]), i in d[:custs][3k-2:3k]
    cnt[i] = get(cnt, i, 0) + 1
    sumD[i] = get(sumD, i, 0.0) + d[:duals][k]
end
pis = d[:piCust]; mu = d[:muVeh]
# check: arc (0, j) reduced cost = c_0j - pi_j - mu (no capacity cut uses depot arcs)
maxErr = maximum(abs(w[(0, j)] - d[:rc][j + 1] - pis[j] - mu) for j in keys(pis) if isfinite(d[:rc][j + 1]))
order = sort(collect(keys(pis)), by = i -> -pis[i])
open(ARGS[4], "w") do io
    println(io, "customer;dual;num_cuts;sum_cut_duals;demand;dist_depot")
    for i in order
        @printf(io, "%d;%.4f;%d;%.4f;%d;%d\n", i, pis[i], get(cnt, i, 0), get(sumD, i, 0.0),
                cvrp.demand[i + 1], w[(0, i)])
    end
end
println("call $c (root round $(d[:rootRound])): $(length(d[:duals])) cuts, vehicle dual mu = ",
        round(mu, digits = 4), ", sum of customer duals = ", round(sum(values(pis)), digits = 3),
        ", check |c0j - rc0j - pi_j - mu| max = ", maxErr)
