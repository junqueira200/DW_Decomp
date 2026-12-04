# Cuts per customer for one dumped pricing call: number of loaded rank-1 cuts with the
# customer in S, and the sum / min of their duals.
# usage: julia cuts_per_customer.jl <dump.jls> <callIndex> <out.csv>
using Serialization, Printf
dumps = deserialize(ARGS[1]); c = parse(Int, ARGS[2]); d = dumps[c]
nCuts = length(d[:duals])
cnt = Dict{Int,Int}(); sumD = Dict{Int,Float64}(); minD = Dict{Int,Float64}()
for k in 1:nCuts, i in d[:custs][3k-2:3k]
    cnt[i] = get(cnt, i, 0) + 1
    sumD[i] = get(sumD, i, 0.0) + d[:duals][k]
    minD[i] = min(get(minD, i, 0.0), d[:duals][k])
end
order = sort(collect(keys(cnt)), by = i -> (-cnt[i], sumD[i]))
open(ARGS[3], "w") do io
    println(io, "customer;num_cuts;sum_duals;mean_dual;min_dual")
    for i in order
        @printf(io, "%d;%d;%.4f;%.4f;%.4f\n", i, cnt[i], sumD[i], sumD[i] / cnt[i], minD[i])
    end
end
println("call $c (root round $(d[:rootRound])): $nCuts cuts, sum of duals ",
        round(sum(d[:duals]), digits = 3), ", $(length(cnt)) customers in some cut")
