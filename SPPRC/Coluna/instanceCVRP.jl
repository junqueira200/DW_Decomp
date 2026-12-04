using CVRPLIB

const LIB = "../build/libSPPRC.dylib"

function setInstance(n)
    ccall((:setInstance, LIB),
           Cvoid,
           (Cint,),
            n)
end

function createArcs(n, weights)

    arc_weights = Dict{Tuple{Int, Int}, Int}()
    arcs = Vector{Tuple{Int, Int}}()
    global sumWeights = 0.0

    for i in 0:n-1
        for j in 0:n-1
        
            arc_weights[(i,j)] = weights[i+1,j+1]
            sumWeights += weights[i+1,j+1]

            if i != j
                push!(arcs, (i, j))
            end
            
        end
    end

    sumWeights = sumWeights*2

    return arc_weights, arcs

end

function createDemands(n, demands)
    
    dictDemand = Dict{Int, Int}()

    for i in 1:n
        dictDemand[i-1] = demands[i]
    end
    return dictDemand
end

struct CvrpData

    n::Int
    arc_weights::Dict{Tuple{Int, Int}, Int}
    arcs::Vector{Tuple{Int, Int}}
    demand::Dict{Int, Int}
    customers::UnitRange{Int64}
    numberOfVehicles::Int
    capacity::Int

end

function setDistance(inst::CvrpData)
    
    for tuple in inst.arc_weights
        arc    = tuple[1]
        weight = tuple[2]

        if arc[1] != arc[2]
            ccall((:setDistance, LIB),
                    Cvoid,
                    (Cint, Cint, Cint,),
                    arc[1],
                    arc[2],
                    weight
                 )
        end
    end

end

function setDemand(inst::CvrpData)
    
    for tuple in inst.demand
        ccall((:setDemand, LIB),
                Cvoid,
                (Cint, Cint,),
                tuple[1],
                tuple[2])
    end

end

function setCapacityVehicle(inst::CvrpData)
    ccall((:setCapacityVehicle, LIB), Cvoid, (Cint,), inst.capacity)
end

function setVrpLabelingSubProb()

    ccall((:setVrpLabelingSubProb, LIB), Cvoid, ())
            
end

function setNumberOfVehicles(k::Int)
    ccall((:setNumberOfVehicles, LIB), Cvoid, (Cint,), k)
end

function getSizeVetRoutesOutput()
    return ccall((:getSizeVetRoutesOutput, LIB), Cint, ())
end

function getMaxNumberOfRoutes()
    return ccall((:getMaxNumberOfRoutes, LIB), Cint, ())
end

# ng-set size from the mean number of customers per route (tested 2026-12-04, 14-min trees):
# long routes -> the exact pricing dominates and size 4 is 1.5-2x faster (E-n101-k8, E-n76-k7);
# short routes -> branching dominates and size 8 (weaker relaxation avoided) is 11-36% faster
# (E-n76-k8/k10/k14, E-n101-k14). Env NG_SIZE overrides the rule.
const NgLongRouteCustomers = 10.0     # size 4 if (customers / vehicles) >= this
const NgSizeLongRoutes     = 4
const NgSizeShortRoutes    = 8

function ngSetSizeRule(numCustomers::Int, numVehicles::Int)
    haskey(ENV, "NG_SIZE") && return parse(Int, ENV["NG_SIZE"])
    return numCustomers / numVehicles >= NgLongRouteCustomers ? NgSizeLongRoutes : NgSizeShortRoutes
end

function createInstance(instanceStr::String)
    cvrp, _, _ = readCVRPLIB(instanceStr)
    n = maximum(cvrp.customers) - 1

    arc_weights, arcs = createArcs(n, cvrp.weights)
    dictDemand = createDemands(n, cvrp.demand)
    sumDemands = Float64(sum(cvrp.demand))
    k = Int(round(sumDemands/Float64(cvrp.capacity), RoundUp))
    println("numberOfVehicles: ", k)


    inst = CvrpData(n, arc_weights, arcs, dictDemand, 1:n-1, k, cvrp.capacity)

    setInstance(n)

    setDistance(inst)
    setDemand(inst)
    setCapacityVehicle(inst)
    setNumberOfVehicles(inst.numberOfVehicles)

    ngSize = ngSetSizeRule(length(inst.customers), k)
    ccall((:setNgSetSize, LIB), Cvoid, (Cint,), ngSize)
    println("ng-set size: ", ngSize, " (", round(length(inst.customers) / k, digits = 1),
            " customers per route", haskey(ENV, "NG_SIZE") ? ", NG_SIZE" : "", ")")

    setVrpLabelingSubProb()
    println("After")
    return inst
end