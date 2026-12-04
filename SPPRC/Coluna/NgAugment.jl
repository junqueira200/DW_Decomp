# Dynamic ng-sets (Roberti & Mingozzi 2014).
#
# Called at the start of every cut round (capacityCutCallback), i.e. after each column
# generation: every cycle i -> t1 -> ... -> tk -> i in a route of the LP solution (lambda > 0)
# adds i to N(t1), ..., N(tk) (C API addNgMembers, at most NgMaxSize customers per set), so
# that cycle is no longer an ng-route. The active columns that are no longer ng-routes are
# deactivated, otherwise the LP keeps them and the bound does not move. The sets only grow
# and are the same in the whole tree (also valid in the nodes already processed).
#
# Coluna ends the cut loop of a node when no cut is added. At the root, if the ng-sets
# changed and no cut was added, a redundant row (sum of x(0,i) <= K, a copy of numVeicles)
# is added so column generation runs again with the new ng-sets (at most NgAugMaxForced
# times). In the tree the new sets are used from the next column generation on.
#
# NG_AUGMENT=1 turns it on (default off); NG_MAX = maximum ng-set size (default 8);
# NG_AUG_SWAP=1 = swap on full sets (see addNgMembers).

const NgAugmentOn     = get(ENV, "NG_AUGMENT", "0") == "1"
const NgAugMaxSize    = parse(Int, get(ENV, "NG_MAX", "8"))
# NG_AUG_SWAP=1: on a full ng-set the cycle customer replaces the farthest original member
# (ng-set size stays NG_MAX).
const NgAugSwap       = get(ENV, "NG_AUG_SWAP", "0") == "1"
const NgAugMaxForced  = 30          # redundant rows at the root (extra cut rounds)
const NgMaxCustJl     = 128         # NumMaxCust (LabelingConstants.h): size of getNgSet's buffer
# [rounds with additions, customers added, columns deactivated, redundant rows]
const ngAugStats      = zeros(Int, 4)

function ngAugmentReset!()
    fill!(ngAugStats, 0)
    NgAugmentOn && ccall((:setNgMaxSize, LIB), Cvoid, (Cint,), NgAugMaxSize)
    NgAugmentOn && ccall((:setNgAugSwap, LIB), Cvoid, (Cint,), NgAugSwap ? 1 : 0)
    return
end

# Current ng-sets of the library: N[u] for customer u = 1..n-1.
function currentNgSets(n)
    buf = zeros(Cint, NgMaxCustJl)
    N = [BitSet() for _ in 1:n]
    for u in 1:(n - 1)
        sz = ccall((:getNgSet, LIB), Cint, (Cint, Ptr{Cint}), u, buf)
        N[u] = BitSet(buf[1:sz])
    end
    return N
end

# Memory along a path (depot skipped): Π' = (Π ∩ N(u)) ∪ {u}; revisiting u ∈ Π is forbidden.
function ngMemory(path, N)
    mem = BitSet()
    for u in path
        u == 0 && continue
        u in mem && return nothing
        intersect!(mem, N[u]); push!(mem, u)
    end
    return mem
end

# The pricing is bidirectional: a route is an ng-route if it splits into a forward part and
# a backward part (read from the end), each feasible, with disjoint final memories.
function ngFeasible(route, N)
    for k in 1:(length(route) - 1)
        mf = ngMemory(@view(route[1:k]), N)
        mf === nothing && continue
        mb = ngMemory(Iterators.reverse(@view(route[k+1:end])), N)
        mb === nothing && continue
        isempty(intersect(mf, mb)) && return true
    end
    return false
end

# Returns the number of customers added to the ng-sets (0 = nothing changed).
function ngAugment!(cbdata, n)
    NgAugmentOn || return 0
    MP     = Coluna.MathProg
    master = cbdata.form

    owners = Cint[]; members = Cint[]
    for (varid, val) in cbdata.orig_sol
        val > 1e-6 || continue
        var = MP.getvar(master, varid)
        var.custom_data isa RouteData || continue
        r = var.custom_data.route
        last = Dict{Int,Int}()
        for (p, u) in enumerate(r)
            u == 0 && continue
            if haskey(last, u)                       # cycle u -> r[last+1 .. p-1] -> u
                for q in (last[u] + 1):(p - 1)
                    r[q] != 0 && (push!(owners, r[q]); push!(members, u))
                end
            end
            last[u] = p
        end
    end
    isempty(owners) && return 0

    added = ccall((:addNgMembers, LIB), Cint, (Cint, Ptr{Cint}, Ptr{Cint}),
                  length(owners), owners, members)
    added == 0 && return 0

    # Deactivate the active columns that are no longer ng-routes.
    N = currentNgSets(n)
    removed = 0
    for (varid, var) in MP.getvars(master)
        MP.getduty(varid) <= MP.MasterCol || continue
        MP.iscuractive(master, var) || continue
        var.custom_data isa RouteData || continue
        if !ngFeasible(var.custom_data.route, N)
            MP.deactivate!(master, var)
            removed += 1
        end
    end
    ngAugStats[1] += 1; ngAugStats[2] += added; ngAugStats[3] += removed
    return added
end

# Root only: the cut loop must go on after a change of the ng-sets without new cuts.
ngAugmentForceRound() = NgAugmentOn && !rootDone[] && ngAugStats[4] < NgAugMaxForced

function ngAugmentPrint()
    NgAugmentOn || return
    sizes = [ccall((:getNgSet, LIB), Cint, (Cint, Ptr{Cint}), u, zeros(Cint, NgMaxCustJl))
             for u in inst.customers]
    println("ng augmentation (max size ", NgAugMaxSize, NgAugSwap ? ", swap" : "", "): ", ngAugStats[1], " rounds, ",
            ngAugStats[2], " customers added, ", ngAugStats[3], " columns deactivated, ",
            ngAugStats[4], " redundant rows; ng-set size mean ",
            round(sum(sizes) / length(sizes), digits = 2), ", max ", maximum(sizes))
end
