/*  *****************************************************************
 *  *****************************************************************
 *  File:    LabelingAlgorithm.cpp
 *  Project: DW_Decomp
 *  Author:  Igor de Andrade Junqueira
 *  Date:    20/11/24
 *
 *  *****************************************************************
 *  *****************************************************************/

/*
 * ng 8, k0
 * ng 12, k0
 * ng 8 + k4
 * ng 4 + k4
 *
 */


#include "LabelingAlgorithm.h"
#include "LowerBound.h"
#include "MemoryPool.h"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <list>
#include "Aux.h"
#include "LabelingUtils.h"

using namespace LabelingAlgorithmNS;
using namespace LowerBoundNS;


// These routes will be tracked during the labeling algorithm
inline Vector<VectorI>                                 vetRoutesG;
typedef MemoryPool_NS::Pool<LabelingAlgorithmNS::Label> LabelPool;
inline Vector<LabelPool> vetLabelPoolG;
inline bool                                            startLabelPoolG = false;

void LabelingAlgorithmNS::startGlobalMemory(const Vector<VectorI> &vetRoutes)
{
    vetRoutesG = Vector(vetRoutes);
    std::printf("startGlobalMemory\n");

    for(const VectorI &vet : vetRoutesG)
    {
        std::cout << vet << "\n";
    }

    std::printf("\n");
}
void LabelingAlgorithmNS::invertRoutes(Vector<VectorI> &vetRoutes)
{

    for(VectorI &route : vetRoutes)
    {
        std::reverse(route.begin(), route.end());
    }
}

void LabelingAlgorithmNS::addToVetRoutesG(const VectorI &route) { vetRoutesG.push_back(route); }

void LabelingAlgorithmNS::cleanVetRouteG() { vetRoutesG = Vector<VectorI>(); }

LabelingAlgorithmNS::NgSet::NgSet()
{
    vetNgSet = VetBitSet(NumMaxCust);
}

LabelingAlgorithmNS::NgSet::NgSet(int numCust_, int ngSetSize_)
{
    numCust = numCust_;
    ngSetSize = ngSetSize_;
    vetNgSet = VetBitSet(numCust);
}

void LabelingAlgorithmNS::NgSet::setNgSets(const EigenMatrixRowD &matDist)
{
    // matDist only covers the real nodes 0..nReal-1 (0 = depot).
    // numCust = nReal + 1: the last index is the destination (a copy of the depot)
    // and has no row/column in matDist.
    const int nReal = (int)matDist.rows();

    if(matDist.cols() != nReal || nReal > numCust)
    {
        PRINT_DEBUG("", "matDist(" << matDist.rows() << "x" << matDist.cols()
                         << ") is incompatible with numCust(" << numCust << ")");
        throw "ERROR";
    }

    // Neighbours are customers only (1..nReal-1): the depot (0) and the destination
    // are never extension targets, so keeping them in an ng-set wastes a slot.
    const int numCandidates = std::max(nReal - 2, 0);   // customers other than i
    const int size          = std::min(ngSetSize, numCandidates);

    Eigen::VectorX<Node> vet(std::max(nReal - 1, 1));

    // Depot and destination keep empty ng-sets.
    for(int i = 0; i < numCust; ++i)
        vetNgSet[i].reset();

    for(int i = 1; i < nReal; ++i)
    {
        int next = 0;
        for(int j = 1; j < nReal; ++j)
        {
            if(i == j)
                continue;

            vet[next].dist = matDist(i, j);
            vet[next].i    = j;
            next += 1;
        }

        std::sort(vet.begin(), vet.begin() + next);

        for(int k = 0; k < size; ++k)
            vetNgSet[i][vet[k].i] = true;
    }
}

void LabelingAlgorithmNS::checkHeap(LabelHeap &heap, LabelingData &lData)
{
    for(int k = 0; k < heap.heapSize; ++k)
    {
        Label *label = heap.vet[k];

        int posBucket = label->posBucket;
        int posHeap = label->posHeap;

        if(k != posHeap)
        {
            std::cout << "posHeap esta errada\n";
            std::cout << "posHeap(" << posHeap << "), k(" << k << ")\n";
            std::cout << *label << "\n\n";
            PRINT_DEBUG("", "");
            throw "ERROR";
        }

        Bucket *bucket = lData.getBucket(label);
        if(bucket->vetPtrLabel[posBucket] != label)
        {

            std::cout << "\nposBucket esta errada\n";

            std::cout << "posBucket(" << posBucket << ")\n";
            std::cout << *label << "\n\n";

            PRINT_DEBUG("", "");
            throw "ERROR";
        }
    }
}

void LabelingAlgorithmNS::selectXArcs(const Vet3D_ResCost &vetMatResCostForwardConst,
                                      Vet3D_ResCost       &vetMatResCostForward,
                                      double               percentage,
                                      int                  numCust)
{
    static Vector<Arc> vet((numCust * (numCust - 1)));
    int                next = 0;

    for(int i = 0; i < numCust; ++i)
    {
        for(int j = 0; j < numCust; ++j)
        {
            if(j != i)
                vet[next++].set(i, j, vetMatResCostForwardConst(i, j, 0));
        }
    }

    std::sort(vet.begin(), vet.begin() + next);
    int numArcs = std::round(percentage * (numCust * (numCust - 1)));

    for(int i = 0; i < numArcs; ++i)
    {
        Arc &arc = vet[i];
        vetMatResCostForward.get(arc.i, arc.j, 0) = arc.redCost;

    }

}

namespace
{
// Route enumeration: bucket of the label (no ordering: appended) and dominance by
// (customer, set of visited customers) with the distance as criterion (RouteEnumData).
// Returns nullptr if a label with the same key and a cost <= is already known. A more
// expensive label with the same key is retired (active = false): if it is still in an open
// bucket it is never extended, at the destination it is not written out.
LabelingAlgorithmNS::Bucket *enumDominance(int                               cust,
                                           LabelingAlgorithmNS::Label        *label,
                                           LabelingAlgorithmNS::LabelingData &lData,
                                           int                               dest,
                                           int                              &correctPos,
                                           LabelingAlgorithmNS::RouteEnumData &ed)
{
    using namespace LabelingAlgorithmNS;
    Bucket *bucket;
    label->cust = cust;
    if(cust != dest)
    {
        label->i = lData.getIndex(0, label->vetResources[0]);
        label->j = (lData.numMainResources > 1) ? lData.getIndex(1, label->vetResources[1]) : 0;
        bucket   = &lData.vetMatBucketForward[cust].mat(label->i, label->j);
    }
    else
    {
        label->i = 0;
        label->j = 0;
        bucket   = &lData.vetMatBucketForward[dest].mat(0, 0);
    }

    auto [it, inserted] =
        ed.best.try_emplace(RouteEnumData::Key{label->bitSetNg, cust},
                            RouteEnumData::Entry{label->cost, label, label->index});
    if(!inserted)
    {
        RouteEnumData::Entry &e = it->second;
        if(e.cost <= label->cost + FloatEp)
            return nullptr;

        // The known label is more expensive: retire it if it is still alive (the pool
        // may have reused its memory: then the index differs).
        if(e.label->index == e.index && e.label->active)
        {
            e.label->active = false;
            if(cust == dest)
                ed.numRoutes -= 1;
        }
        e = RouteEnumData::Entry{label->cost, label, label->index};
    }

    if(cust == dest)
    {
        if(++ed.numRoutes > ed.maxRoutes)
            ed.tooManyRoutes = true;
    }
    else if(++ed.numLabels > ed.maxLabels)   // labels created (retired ones included)
        ed.tooManyLabels = true;

    correctPos = bucket->sizeVetPtrLabel;
    return bucket;
}
} // namespace

/** ***************************************************************************************************
 *  ***************************************************************************************************
 *
 * @brief Executes the Forward labeling algorithm for resource-constrained path
 * enumeration.
 *
 * @details This function performs label generation and extension from the origin to the
 * destination node, applying resource constraints, dominance checks. It is used in column
 * generation methods for routing problems.
 *
 * @param numRes                Number of resources (e.g., time, capacity).
 * @param numCust               Number of customers or nodes in the problem.
 * @param vetMatResCost         3D matrix of resource costs between nodes.
 * @param matBoundRes           Matrix of upper/lower bounds for resource usage.
 * @param dest                  Index of the destination node.
 * @param ngSet                 Ng set to enforce route feasibility constraints.
 * @param lData                 Reference to data structures used in labeling (e.g.,
 * buckets, label pools).
 * @param matColX               Output matrix to store generated columns (paths).
 * @param numSol                Reference to an integer tracking the number of generated
 * solutions.
 * @param labelStart            Initial cost or reduced cost value to begin labeling with.
 * @param NumMaxLabePerBucket   Maximum number of labels allowed per bucket.
 * @param dominaceCheck         Whether to apply dominance checks during labeling.
 * @param maxDist               Reference to a float storing the maximum distance (or
 * cost) observed.
 * @param vetRedCost            Vector of reduced costs per customer, used for pruning.
 * @param exact                 If true, applies exact pricing (e.g., for exact solution
 * of the subproblem).
 *
 * @return                      Returns \c true if at least one feasible solution (column)
 * was found; otherwise, returns \c false.
 *
 * ***************************************************************************************************
 * ***************************************************************************************************
 */
bool LabelingAlgorithmNS::
    bidirectionalAlgorithm(	const int            		numRes,
                            const int            		numCust,
                            const Vet3D_ResCost 		&vetMatResCostForwardConst,
                            const Vet3D_ResCost 		&vetMatResCostBackward,
                            const MatBoundRes   		&matBoundRes,
                            const int            		dest,
                            const NgSet         		&ngSet,
                            LabelingData        		&lData,
                            int                 		&numSol,
                            int                  		NumMaxLabePerBucket,
                            bool                 		dominaceCheck,
                            FloatType           		&maxDist,
                            Eigen::VectorX<FloatType> 	&vetRedCost,
                            bool                       	exact,
                            LabelingTypeAlg            	labelingTypeAlg,
                            bool                       	arc,
                            EigenMatrixRowD       		*ptrMatDp,
                            double                     	percentage,
                            int*					   	vetSol,
                            int					   		&sizeVetSol,
                            int							capacity_Q,
                            int                         capacityGcd,
                            bool                       *complete,
                            ArcFixingData              *fixing,
                            bool                        heurUseNg,
                            bool						resetLabelPool,
                            FloatType                   maxExtendLoad,
                            int                         maxSol,
                            RouteEnumData              *enumData)
{
    // Route enumeration: elementary routes with rc <= gap (see RouteEnumData). Forward run
    // only, without closed buckets; lData.trackCost sums the distance in Label::cost.
    lData.trackCost = (enumData != nullptr);
    if(enumData)
        enumData->reset();
    if(vetRedCost.size() < maxSol)
        vetRedCost.resize(maxSol);
    // Most entries of vetSol: NumMaxRoute per route (ng-routes may repeat customers);
    // enumeration: elementary routes 0 c1 .. ck 0 with k <= numCust - 2.
    const int64_t maxSizeVetSol = (int64_t)maxSol *
        (enumData ? std::min(NumMaxRoute, numCust + 1) : NumMaxRoute);

    static Vet3D_ResCost vetMatResCostForward(vetMatResCostForwardConst);

    vetMatResCostForward.copy(vetMatResCostForwardConst);

    VetBackwardMask vetBackwardMask;

    if(NumMaxLabePerBucket == -1)
        NumMaxLabePerBucket = std::numeric_limits<int>::max();

    numSol = 0;
    static Eigen::Array<Label *, 1, NumMaxSolSubProb> vetLabel;
    vetLabel.setZero();

    maxDist = -std::numeric_limits<FloatType>::max();

    if(Print && PrintG)
    {
        std::cout << "******************************************************************\n";
        std::cout << "*****************BIDIRECTIONAL LABELING ALGORITHM*****************\n\n";
        std::cout << "numCust: " << numCust << "\n";
    }

    if(!startLabelPoolG)
    {
        startLabelPoolG = true;
        vetLabelPoolG = Vector<LabelPool>(dest+1);
        for(LabelPool& pool:vetLabelPoolG)
            pool.startPool(2, 100);
    }
    else if(resetLabelPool)
    {
        for(LabelPool& pool:vetLabelPoolG)
            pool.resetPool(false);
    }

    lData.flushLabel();

    Label *labelPtr = nullptr;
    Label *labelBackwardPtr = nullptr;

    int i = lData.getIndex(0, 0.0);
    int j = lData.getIndex(1, 0.0);

    int nextIndex = 0;

    if(labelingTypeAlg == AlgForward || labelingTypeAlg == AlgBidirectional)
    {
        labelPtr = vetLabelPoolG[0].getT();

        // TODO create a start label
        // labelPtr->vetResources.setZero();
        setVetResources0(*labelPtr);
        labelPtr->vetResources[0] = 0.0;
        labelPtr->bitSetNg = 0;
        labelPtr->bitSetNg[0] = true;
        labelPtr->rank1State.reset();
        labelPtr->rank1Counter.fill(0);
        labelPtr->cost = 0.0;

        labelPtr->i = i;
        labelPtr->j = j;
        labelPtr->cust = 0;
        labelPtr->active = true;
        labelPtr->posBucket = 0;
        labelPtr->typeLabel = Forward;
        labelPtr->index = nextIndex;
        nextIndex += 1;

        lData.vetMatBucketForward[0].mat(i, j).vetPtrLabel.resize(1);
        lData.vetMatBucketForward[0].mat(i, j).vetPtrLabel[0] = labelPtr;
        lData.vetMatBucketForward[0].mat(i, j).sizeVetPtrLabel = 1;

    }

    if(labelingTypeAlg == AlgBackward || labelingTypeAlg == AlgBidirectional)
    {
        labelBackwardPtr = vetLabelPoolG[dest].getT();

        startBackwardLabel(
            labelBackwardPtr, vetBackwardMask, matBoundRes, numRes, dest, 0.0, i, lData);
        invertRoutes(vetRoutesG);
        labelBackwardPtr->index = nextIndex;
        nextIndex += 1;

        for(VectorI &route : vetRoutesG)
        {
            route[0] = dest;
        }

        lData.vetMatBucketBackward[dest].mat(i, j).vetPtrLabel.resize(1);
        lData.vetMatBucketBackward[dest].mat(i, j).vetPtrLabel[0] = labelBackwardPtr;
        lData.vetMatBucketBackward[dest].mat(i, j).sizeVetPtrLabel = 1;
    }

    labelPtr = nullptr;
    labelBackwardPtr = nullptr;
    // No dominance among complete routes (ExactDestKeepAll, HeurDestKeepAllG).
    destNoDominanceG = (exact ? ExactDestKeepAll : HeurDestKeepAllG) && !fixing && !enumData;

    int    numIt = 0;
    int    maxSize = 0;
    int    localNumMaxLabel = numMaxLabelG;
    Label *ptrLabelTarget = nullptr;

    static ArrayResources vetMaxResources;
    static bool           vetMaxResourcesSet = false;

    if(!vetMaxResourcesSet)
    {
        vetMaxResources.setConstant(-MaxFloatType);
        vetMaxResources[0] = (FloatType)0.0;

        for(int r = 1; r < numRes; ++r)
        {
            for(int i = 0; i < numCust; ++i)
            {
                if(matBoundRes(i, r).upperBound > vetMaxResources[r])
                    vetMaxResources[r] = matBoundRes(i, r).upperBound;
            }
        }

        vetMaxResourcesSet = true;
        lData.vetMatBucketForward[dest].mat(0, 0).vetPtrLabel.resize(NumMaxSolSubProb +
                                                                     5);
    }

    const bool      extentToHalfCapacity = (labelingTypeAlg == AlgBidirectional);
    const FloatType halfCapacity = vetMaxResources[1] / 2.0;

    int& sizeMatForwardDest = lData.vetMatBucketForward[dest].mat(0, 0).sizeVetPtrLabel;
    bool doPrint = true;

    // Set when the search stops before exploring everything.
    bool stoppedEarly = false;

    auto funcStop = [&]()
    {
        // Enumeration: everything, unless a limit was exceeded (then the result is void).
        if(enumData)
            return enumData->tooManyLabels || enumData->tooManyRoutes;

        // Exact labeling: explore everything, unless enough columns were already
        // found (then the search is incomplete: see `complete`).
        if(exact)
        {
            if(ExactStopMinCols > 0 && sizeMatForwardDest >= ExactStopMinCols)
            {
                stoppedEarly = true;
                return true;
            }
            return false;
        }

        // Heuristic: stop only when the output is full (HeurMaxSolSubProb columns).
        // Otherwise each stage runs to the end. (HeurStopRules, which stopped as soon
        // as a few columns were found, was removed 2026-11-17: running the stage to
        // the end returns more columns per call and needs fewer colgen iterations;
        // roots E-n76 13.8 -> 12.1 s, E-n101 44.1 -> 40.2 s; E-n76 4-min tree DB
        // 673.17 -> 673.28.)
        // Keep-all destination (HeurDestKeepAllG): HeurStopDestRoutesG (0 = never).
        if(destNoDominanceG)
            return HeurStopDestRoutesG > 0 && sizeMatForwardDest >= HeurStopDestRoutesG;
        if(sizeMatForwardDest >= std::min(maxSol, HeurMaxSolSubProb))
            return true;

        return false;
    };

    // Arc fixing run: keep every label whose bound is < gap (normal pricing: < 0).
    // Enumeration: keep every label whose bound is <= gap.
    const FloatType pruneThreshold = enumData ? enumData->gap + FloatEp
                                   : fixing   ? fixing->gap
                                              : (FloatType)-TolObjSubProb;

    // Labels are processed load layer by load layer (j = load bucket, ascending), as in
    // the bucket graph (Sadykov et al. 2021). The load only grows along a route, so a new
    // label lands in layer j or higher. Layer j is swept again (reduced-cost buckets i,
    // customers) until no new label lands in it; only then the next layer starts, so
    // every label of the lower layers is final (extended or in a closed bucket) before
    // any label of a higher layer is extended. (Before: the whole grid was swept again
    // while anything changed: ~8 passes per call, ~73% of the labels processed after
    // higher layers had already been extended. E-n101 root: 80.9 -> 61.3 s.)
    bool doContinue = false;   // set on extension; no longer drives the loop

    // Puts a processed label in the closed bucket of its (cust, i, j), sorted by
    // reduced cost, so it can still dominate labels that reach this bucket later,
    // and updates the best closed reduced cost of the row (prefix minimum over j).
    auto closeLabel = [&](Label *label, int cust)
    {
        Bucket &closed = lData.vetMatBucketForwardClosed[cust].mat(label->i, label->j);
        // Enumeration: the closed labels are only read by the merge (no dominance scan),
        // so no order and no cBest: append (a sorted insert shifts large buckets).
        if(enumData)
        {
            closed.addElement(closed.sizeVetPtrLabel, label);
            return;
        }
        closed.addElement(lowerBoundIdx(label->vetResources[0], &closed), label);

        auto &cBest = lData.vetMatClosedCBest[cust];
        const FloatType rc = label->vetResources[0];
        for(int jj = label->j; jj < cBest.cols(); ++jj)
        {
            if(cBest(label->i, jj) <= rc)
                break;
            cBest(label->i, jj) = rc;
        }
    };

    // Bidirectional labeling: labels with a load above maxExtendLoad are kept (open
    // bucket or closed bucket) but never extended, so the layers above the one that
    // contains maxExtendLoad are not swept at all.
    const bool limitedLoad   = (maxExtendLoad < (FloatType)InfFloatType);
    const int  lastLayer     = limitedLoad ? std::min(lData.getIndex(1, maxExtendLoad),
                                                      lData.vetNumSteps[1] - 1)
                                           : lData.vetNumSteps[1] - 1;

    for(int j=0; j <= lastLayer; ++j)
    {
        if(funcStop())
            break;

        bool layerChanged = true;
        while(layerChanged && !funcStop())
        {
            layerChanged = false;

            for(int i=0; i < lData.vetNumSteps[0]; ++i)
            {
                if(funcStop())
                    break;

                for(int cust = 0; cust < dest; ++cust)
                {
                    if(funcStop())
                        break;

                    MatBucket &matBucket = lData.vetMatBucketForward[cust];
                    Bucket& bucket = matBucket.mat(i, j);
                    for(int t=(bucket.sizeVetPtrLabel-1); t >= 0; --t)
                    {
                        if(funcStop())
                            break;

                        if(ptrLabelTarget)
                        {
                            std::cout << "ptrLabelTarget(" << ptrLabelTarget->active << "): " << *ptrLabelTarget
                                      << "\n\n";
                        }



                        if(Print && PrintG)
                            std::cout << "numIt: " << numIt << "\n";

                        labelPtr = bucket.vetPtrLabel[t];
                        bucket.sizeVetPtrLabel -= 1;

                        if(labelPtr == nullptr)
                        {

                            std::cout << "listLabel have a nullptr\n";
                            PRINT_DEBUG("", "");
                            throw "ERRO";
                        }

                        if(!labelPtr->active)
                        {

                            vetLabelPoolG[cust].delT(labelPtr);
                            continue;
                        }

                        // Above the stop load (bidirectional labeling): keep the
                        // label for the merge, do not extend it.
                        if(limitedLoad && labelPtr->vetResources[1] > maxExtendLoad)
                        {
                            if(UseClosedBuckets)
                                closeLabel(labelPtr, cust);
                            continue;
                        }

                        if((PrintG && Print) || exactLabelingG)
                        {
                            std::cout << "labelPtr: " << labelPtr << "\n";
                            std::cout << *labelPtr << "\n\n";
                        }

                        int lastCust = labelPtr->cust;

                        if(lastCust == dest && labelPtr->typeLabel == Forward)
                        {
                            if(Print && PrintG)
                                std::cout << "lastCust==dest(" << dest << ")\n";
                            continue;
                        }

                        if(lastCust == 0 && labelPtr->typeLabel == Backward)
                            continue;

                               // Extend label
                        bool rmLabel = true;

                        for(int newCust = 1; newCust < numCust; ++newCust)
                        {
                            int tAux = newCust;
                            if(labelPtr->typeLabel == Forward &&
                               vetMatResCostForward(labelPtr->cust, newCust, 0) == InfFloatType)
                                continue;

                            else if(labelPtr->typeLabel == Backward &&
                                    vetMatResCostBackward(newCust, labelPtr->cust, 0) == InfFloatType)
                                continue;

                            if(labelPtr->bitSetNg[newCust] == 1 || newCust == labelPtr->cust)
                                continue;

                            if(labelPtr->typeLabel == Backward && newCust == (numCust - 1))
                                continue;

                            if(Print && PrintG)
                                std::cout << "\tt(" << newCust << ")\n";

                            Label *labelPtrAux = vetLabelPoolG[newCust].getT();
                            if(labelPtrAux == nullptr)
                            {
                                std::cout << "Pool.getT return nullptr!";
                                PRINT_DEBUG("", "");
                                throw "ERRO";
                            }

                            if(extendLabelForward(labelPtr,
                                                  labelPtrAux,
                                                  vetMatResCostForward,
                                                  matBoundRes,
                                                  labelPtr->cust,
                                                  newCust,
                                                  ngSet,
                                                  numRes,
                                                  lData))
                            {
                                rmLabel = false;
                                doContinue = true;

                                if(ptrMatDp)
                                {
                                    // labelPtrAux->cust is only set later, in
                                    // dominanceIntraBucketSlow(); at this point it still holds
                                    // whatever the pool slot had before. The label's customer
                                    // is newCust.
                                    // matDp is indexed in units of capacityGcd (see
                                    // getDistLowerBound). Rounding up is always safe:
                                    // more remaining capacity -> smaller (still valid) bound.
                                    const int remLoad =
                                        capacity_Q - (int)std::lround(labelPtrAux->vetResources[1]);
                                    const int rem_cap =
                                        (remLoad >= 0) ? (remLoad + capacityGcd - 1) / capacityGcd
                                                       : -1;

                                    if(rem_cap >= 0 && rem_cap < ptrMatDp->cols())
                                    {
                                        const double compBounds = (*ptrMatDp)(newCust, rem_cap);
                                        const double value = labelPtrAux->vetResources[0] + compBounds;

                                        // Arc fixing: lower bound of a route through (cust, newCust)
                                        if(fixing)
                                        {
                                            double    &arcMin = fixing->matArcMin(labelPtr->cust, newCust);
                                            if(value < arcMin)
                                                arcMin = value;
                                        }

                                        if(value >= pruneThreshold)
                                        {
                                            vetLabelPoolG[newCust].delT(labelPtrAux);
                                            continue; // for newCust
                                        }
                                    }
                                }

                                if(extentToHalfCapacity && ((labelPtrAux->typeLabel == Forward &&
                                                             labelPtrAux->vetResources[1] > halfCapacity) ||
                                                            (labelPtrAux->typeLabel == Backward &&
                                                             labelPtrAux->vetResources[1] < halfCapacity)))
                                {
                                    vetLabelPoolG[newCust].delT(labelPtrAux);
                                    continue; // for t
                                }

                                labelPtrAux->index = nextIndex++;

                                if(Print && PrintG)
                                    std::cout << "\t" << *labelPtrAux << "\n";

                                int correctPos = 0;

                                if(newCust == dest && labelPtrAux->typeLabel == Forward)
                                {
                                    // Arc fixing run: the route's value was recorded above;
                                    // keep nothing at the destination.
                                    if(fixing)
                                    {
                                        if(labelPtrAux->vetResources[0] < fixing->minRouteRc)
                                            fixing->minRouteRc = labelPtrAux->vetResources[0];
                                        vetLabelPoolG[newCust].delT(labelPtrAux);
                                        continue;
                                    }

                                    // Enumeration: every route with rc <= gap (none in the
                                    // backward run of the bidirectional enumeration).
                                    const FloatType destLimit = enumData
                                        ? enumData->gap + FloatEp : (FloatType)-TolObjSubProb;
                                    if(labelPtrAux->vetResources[0] >= destLimit ||
                                       (enumData && !enumData->keepRoutes))
                                    {

                                        vetLabelPoolG[newCust].delT(labelPtrAux);
                                        continue;
                                    }

                                }

                                if(newCust == 0 && labelPtrAux->typeLabel == Backward)
                                {

                                    if(labelPtrAux->vetResources[0] >= -TolObjSubProb)
                                    {
                                        vetLabelPoolG[newCust].delT(labelPtrAux);
                                        continue;
                                    }

                                    if(labelPtrAux->vetResources[0] >= -TolObjSubProb)
                                    {

                                        vetLabelPoolG[newCust].delT(labelPtrAux);
                                        continue;
                                    }

                                    // change the backward type to forward
                                    convertLabelBackwardToForward(labelPtrAux, vetMaxResources, numRes);
                                    labelPtrAux->cust = dest;
                                    labelPtrAux->i = 0;
                                    labelPtrAux->j = 0;
                                    tAux = dest;

                                }

                                Bucket *bucket  = enumData
                                    ? enumDominance(tAux, labelPtrAux, lData, dest, correctPos,
                                                    *enumData)
                                    : dominanceIntraBucketSlow(tAux, labelPtrAux, lData,
                                                   nullptr, numRes, dest, correctPos,
                                                   heurUseNg || exact);

                                if(!bucket)
                                {
                                    vetLabelPoolG[labelPtrAux->cust].delT(labelPtrAux);
                                    continue;
                                }

                                // New label in the current layer: sweep the layer again.
                                if(tAux != dest && labelPtrAux->j == j)
                                    layerChanged = true;

                                if((vetValueOfReducedCostsG.size() + 1) < vetValueOfReducedCostsG.capacity())
                                    vetValueOfReducedCostsG.push_back(labelPtrAux->vetResources[0]);

                                if((bucket->sizeVetPtrLabel + 1) > NumMaxLabePerBucket && tAux != dest)
                                {
                                    if(SortLabels)
                                    {
                                        if(correctPos == (bucket->sizeVetPtrLabel))
                                        {

                                            vetLabelPoolG[newCust].delT(labelPtrAux);
                                            continue;
                                        }

                                        Label *del = bucket->vetPtrLabel[bucket->sizeVetPtrLabel - 1];
                                        bucket->removeElement(bucket->sizeVetPtrLabel - 1);
                                        vetLabelPoolG[bucket->sizeVetPtrLabel - 1].delT(del);
                                    }
                                    else
                                    {

                                        int       indexGreater = 0;
                                        FloatType val = bucket->vetPtrLabel[0]->vetResources[0];

                                        for(int i = 1; i < bucket->sizeVetPtrLabel; ++i)
                                        {
                                            if(bucket->vetPtrLabel[i]->vetResources[0] > val)
                                            {
                                                val = bucket->vetPtrLabel[i]->vetResources[0];
                                                indexGreater = i;
                                            }
                                        }

                                        if(labelPtrAux->vetResources[0] > val)
                                        {
                                            vetLabelPoolG[cust].delT(labelPtrAux);
                                            continue;
                                        }
                                        else
                                        {

                                            Label *del = bucket->vetPtrLabel[indexGreater];
                                            bucket->removeElement(indexGreater);

                                            if(correctPos > indexGreater)
                                                correctPos -= 1;

                                            vetLabelPoolG[cust].delT(del);
                                        }

                                        if(correctPos > bucket->sizeVetPtrLabel)
                                            correctPos = bucket->sizeVetPtrLabel;
                                    }
                                }

                                bucket->addElement(correctPos, labelPtrAux);

                            }
                            else
                            {
                                vetLabelPoolG[cust].delT(labelPtrAux);
                                if(Print && PrintG)
                                    std::printf("\tFailed\n");
                            }
                        }

                        if(Print && PrintG)
                            std::cout << "\n###################################################################"
                                         "#####################\n\n";

                        if(rmLabel)
                        {
                            // No extension was feasible: nothing points to this label.
                            vetLabelPoolG[cust].delT(labelPtr);
                        }
                        // Enumeration: closed buckets only for the bidirectional merge
                        // (limitedLoad); they play no role in its dominance.
                        else if(UseClosedBuckets && (!enumData || limitedLoad))
                        {
                            // Keep the extended label in the closed bucket (see
                            // closeLabel). Also needed in the heuristic: disabling it
                            // there made the heuristic ~2x slower on E-n76 (more
                            // labels survive).
                            closeLabel(labelPtr, cust);
                        }

                        numIt += 1;

                    }
                }
            }
        }   // while(layerChanged)
    }   // for j
    (void)doContinue;

    // The search is complete only if it was never cut short.
    if(complete)
        *complete = !stoppedEarly;

    if(PrintIterInfoG)
    {
        if(sizeMatForwardDest <= 0)
            std::printf("Empty\n");

        std::cout << "numIt: " << numIt << "\n";
    }

    if(extentToHalfCapacity)
    {
        bool stop = false;
        for(int cust = 1; cust < (numCust - 1); ++cust)
        {
            for(int i = 0; i < lData.vetNumSteps(0); ++i)
            {
                for(int j = 0; j < lData.vetNumSteps(1); ++j)
                {
                    Bucket &bucket = lData.vetMatBucketForward[cust].mat(i, j);

                    for(int k = 0; k < bucket.sizeVetPtrLabel; ++k)
                    {
                        Label *labelPtr = bucket.vetPtrLabel[k];
                        int    numSol =
                            lData.doMerge(labelPtr, vetMaxResources, matBoundRes, numRes, ngSet);

                        if(numSol >= maxSol)
                        {
                            stop = true;
                            break;
                        }
                    }

                    if(stop)
                        break;
                }

                if(stop)
                    break;
            }

            if(stop)
                break;
        }
    }

    // Enumeration: every active route at the destination (one per set of customers), or
    // nothing if a limit was exceeded.
    if(enumData)
    {
        lData.trackCost = false;
        numSol     = 0;
        sizeVetSol = 0;
        if(enumData->tooManyLabels || enumData->tooManyRoutes)
            return false;

        Bucket &destBucket = lData.vetMatBucketForward[dest].mat(0, 0);
        static VectorI vetPath(NumMaxRoute + 2);
        int64_t next = 0;
        for(int l = 0; l < destBucket.sizeVetPtrLabel; ++l)
        {
            Label *label = destBucket.vetPtrLabel[l];
            if(!label->active)
                continue;                      // a cheaper route covers the same customers
            if(numSol >= maxSol)
            {
                enumData->tooManyRoutes = true;
                numSol     = 0;
                sizeVetSol = 0;
                return false;
            }

            // dest label -> ... -> start label (customer 0); the route is written 0 .. 0
            int size = 0;
            vetPath[size++] = 0;
            for(Label *lb = label->ptrLabel; lb; lb = lb->ptrLabel)
                vetPath[size++] = lb->cust;

            if(next + size > maxSizeVetSol)
            {
                std::printf("Error, enumeration output: %lld entries > %lld\n",
                            (long long)(next + size), (long long)maxSizeVetSol);
                PRINT_THROW();
            }
            for(int k = size - 1; k >= 0; --k)
                vetSol[next++] = vetPath[k];
            vetRedCost[numSol] = label->vetResources[0];
            ++numSol;
        }
        sizeVetSol = (int)next;
        return numSol > 0;
    }

    if(lData.vetMatBucketForward[dest].mat(0, 0).sizeVetPtrLabel > 0)
    {
        // Most routes returned: maxSol (exact, default NumMaxSolSubProb),
        // HeurMaxSolSubProb (heuristic).
        const int maxOut = exact ? maxSol : std::min(maxSol, HeurMaxSolSubProb);
        numSol = std::min(lData.vetMatBucketForward[dest].mat(0, 0).sizeVetPtrLabel, maxOut);

        // Heuristic with a keep-all destination: the bucket is sorted by reduced cost; the
        // routes are taken best first, skipping near-duplicates of a route already taken
        // (HeurMaxSimilarityG), and moved to the front of the bucket for the output below.
        if(!exact && destNoDominanceG && HeurMaxSimilarityG <= 1.0)
        {
            Bucket &db = lData.vetMatBucketForward[dest].mat(0, 0);
            constexpr int W = (NumMaxCust + 63) / 64;
            using Bits = std::array<uint64_t, W>;
            static std::vector<Bits> taken;
            static std::vector<int>  takenSize;
            taken.clear();
            takenSize.clear();

            int numTaken = 0;
            for(int l = 0; l < db.sizeVetPtrLabel && numTaken < maxOut; ++l)
            {
                Label *label = db.vetPtrLabel[l];
                Bits bits{};
                int  size = 0;
                for(Label *lb = label->ptrLabel; lb; lb = lb->ptrLabel)
                    if(lb->cust > 0 && lb->cust < dest)
                    {
                        bits[lb->cust >> 6] |= uint64_t(1) << (lb->cust & 63);
                        ++size;
                    }
                ++heurFilterSeenG;

                bool similar = false;
                for(size_t t = 0; t < taken.size() && !similar; ++t)
                {
                    int common = 0;
                    for(int w = 0; w < W; ++w)
                        common += std::popcount(bits[w] & taken[t][w]);
                    similar = common >= HeurMaxSimilarityG * std::max(size, takenSize[t]);
                }
                if(similar)
                {
                    ++heurFilterSkippedG;
                    continue;
                }
                taken.push_back(bits);
                takenSize.push_back(size);
                std::swap(db.vetPtrLabel[numTaken], db.vetPtrLabel[l]);   // keeps order of taken
                ++numTaken;
            }
            numSol = numTaken;
        }

        auto getReducedCost = [](Label* label)->double{return label->vetResources[0];};
        auto getNLabel = [&](int n)->Label*
        {return lData.vetMatBucketForward[dest].mat(0, 0).vetPtrLabel[n];};

        int size = lData.vetMatBucketForward[dest].mat(0, 0).sizeVetPtrLabel;

        if(size > maxOut && !(destNoDominanceG && !exact))   // keep-all: already sorted
        {
            int 	indexBest = 0;
            double 	valueBest = getReducedCost(getNLabel(0));

            for(int i=1; i < size; ++i)
            {
                double value = getReducedCost(getNLabel(i));
                if(value < valueBest)
                {
                    valueBest = value;
                    indexBest = i;
                }
            }

            std::swap(lData.vetMatBucketForward[dest].mat(0, 0).vetPtrLabel[0],
                      lData.vetMatBucketForward[dest].mat(0, 0).vetPtrLabel[indexBest]);
        }

        int next = 0;
        for(int l = 0; l < numSol; ++l)
        {
            static VectorI vet(5*NumMaxRoute);
            int size = 0;

            Label *label = lData.vetMatBucketForward[dest].mat(0, 0).vetPtrLabel[l];
            vetRedCost[l] = label->vetResources[0];

            if(label->cust != dest)
            {
                std::printf("ERRO\n");
                PRINT_THROW();
            }

            label->cust = 0;

            while(label)
            {
                vet[size] = label->cust;
                label = label->ptrLabel;
                size += 1;
            }

            for(int i=size-1; i >= 0; --i)
            {
                if(next >= maxSizeVetSol)
                {
                    std::printf("Error, next(%d) >= max(%lld)\n", next, (long long)maxSizeVetSol);
                    PRINT_THROW();
                }

                vetSol[next] = vet[i];
                next += 1;
            }

        }

        sizeVetSol = next;

        return true;
    }
    else
    {
        return false;
    }
}


std::string LabelingAlgorithmNS::printRoute(Label *label)
{
    std::string str;
    static VectorI vet(NumMaxRoute);
    int size = 0;
    TypeLabel type = label->typeLabel;

    while(label)
    {
        vet[size] = label->cust;
        size += 1;
        label = label->ptrLabel;
    }

    if(type == Forward)
        std::reverse(vet.begin(), vet.begin()+size);

    for(int i = 0; i < size; ++i)
        str += std::to_string(vet[i]) + " ";

    return str;
}

/** **************************************************************************************
 *  **************************************************************************************
 *
 * @brief Extends an existing label to create a new one.
 *
 *
 * @details This function attempts to extend an existing label by computing the new
 * label's resource consumption based on given resource cost matrices, bounds, and
 * customer indices. The ng-set ...
 *
 * @param label             The current label to be extended.
 * @param newLabel          Reference to the label that will store the result of the
 * extension.
 * @param vetMatResCost     The 3D matrix containing resource costs.
 * @param vetVetBound       The matrix containing resource bounds.
 * @param custI             The index of the current customer.
 * @param t                 The index of the next customer.
 * @param ngSet             The set representing non-neighbor restrictions.
 * @param numResources      The number of resources considered.
 *
 * @return Returns \c true if the label was successfully extended, otherwise returns \c
 * false.
 *
 * **************************************************************************************
 * **************************************************************************************
 */
bool LabelingAlgorithmNS::extendLabelForward(Label*				  label,
                                             Label*				  newLabel,
                                             const Vet3D_ResCost &vetMatResCost,
                                             const MatBoundRes   &vetVetBound,
                                             int                  custI,
                                             int                  t,
                                             const NgSet         &ngSet,
                                             int                  numResources,
                                             LabelingData		 &lData)
{

    // Goes through resources
    bool boundOk = true;

    newLabel->vetResources[0] = label->vetResources[0] + vetMatResCost(custI, t, 0);
    boundOk = boundOk && (newLabel->vetResources[0] <= vetVetBound(t, 0).upperBound);
    newLabel->vetResources[1] = label->vetResources[1] + vetMatResCost(custI, t, 1);
    boundOk = boundOk && (newLabel->vetResources[1] <= vetVetBound(t, 1).upperBound);

    for(int i = 2; i < numResources; ++i)
    {
        // Extend the iº resource
        newLabel->vetResources[i] = label->vetResources[i] + vetMatResCost(custI, t, i);
        boundOk = boundOk && (newLabel->vetResources[i] <= vetVetBound(t, i).upperBound);
    }

    if(!boundOk)
    {
        return false;
    }

    newLabel->bitSetNg = (label->bitSetNg & ngSet.vetNgSet[t]);
    newLabel->bitSetNg.set(t);

    // Route enumeration: distance of the path (the destination is the depot, node 0)
    if(lData.trackCost)
        newLabel->cost = label->cost + lData.matDist(custI, (t < lData.matDist.cols()) ? t : 0);

    newLabel->ptrLabel = label;
    newLabel->active = true;
    newLabel->typeLabel = Forward;
    if(lData.sizeVetRank1Cut > 0)
    {
        // Limited memory: forget the counters of the cuts whose memory does not contain the
        // arc (custI, t).
        newLabel->rank1State = label->rank1State & lData.keepArc(custI, t);

        // The index holds only cuts < sizeVetRank1Cut (buildRank1Index, Label.cpp), so no
        // range checks here: raw pointer for the index, operator[] for the bitset.
        const int *vetCuts = lData.rank1CutsOfCust[t].data();
        const int  size    = lData.sizeRank1CutsOfCust[t];

        for(int i = 0; i < size; ++i)
        {
            const int cutId = vetCuts[i];
            auto bit = newLabel->rank1State[cutId];  // counter of the SR cut (0 or 1)
            if(bit)                                  // 1 kept along (custI, t): 2nd visit
                newLabel->vetResources[0] += lData.rank1Penalty[cutId];
            bit.flip();                              // 0 -> 1, 1 -> 0
        }
    }
    else
        newLabel->rank1State.reset();            // labels are reused: no stale bits

    // General rank-1 cuts: counter of cut k += a_t (t ∈ S); at d one penalty, counter - d.
    const int n45 = lData.sizeVetRank1Cut45;
    if(n45 > 0)
    {
        // Limited memory: the counters of the cuts whose memory does not contain the arc
        // (custI, t) go back to 0.
        const auto &keep = lData.keepArc45(custI, t);
        for(int k = 0; k < n45; ++k)
            newLabel->rank1Counter[k] = keep[k] ? label->rank1Counter[k] : uint8_t(0);

        const VectorI &vetCuts  = lData.rank1CutsOfCust45[t];
        const VectorI &vetMults = lData.rank1MultOfCust45[t];
        const int      size     = lData.sizeRank1CutsOfCust45[t];
        for(int i = 0; i < size; ++i)
        {
            const int       k   = vetCuts[i];
            const Rank1Cut &cut = lData.vetRank1Cut45[k];
            int c = newLabel->rank1Counter[k] + vetMults[i];
            if(c >= cut.d)                       // c < 2d: at most one penalty
            {
                newLabel->vetResources[0] += cut.penalty;
                c -= cut.d;
            }
            newLabel->rank1Counter[k] = uint8_t(c);
        }
    }

    return true;
}

bool LabelingAlgorithmNS::extendLabelBackward(
    Label*                                       	  label,
    Label*                                            newLabel,
    const Vet3D_ResCost                               &vetMatResCostBackward,
    const MatBoundRes                                 &vetVetBound,
    int                                                custI,
    int                                                t,
    const NgSet                                       &ngSet,
    int                                                numResources,
    const Eigen::Array<FloatType, 1, NumMaxResources> &vetBackwardMask)
{

    // Goes through resources
    bool boundOk = true;
    newLabel->vetResources[0] = label->vetResources[0] + vetMatResCostBackward(t, custI, 0);

    if(Print && PrintG)
        std::cout << "\t\t(" << t << "," << custI << "): " << vetMatResCostBackward(t, custI, 0)
                  << "\n";

    for(int i = 1; i < numResources; ++i)
    {
        if(Print && PrintG)
            std::printf("\t\tcost: %.1f\n\t\tUP: %.1f\n\t\tLB: %.1f\n\n",
                        vetMatResCostBackward(t, custI, i),
                        vetVetBound(t, i).upperBound,
                        vetVetBound(t, i).lowerBound);

        // Extend the iº resource
        newLabel->vetResources[i] = label->vetResources[i] - vetMatResCostBackward(t, custI, i);
        boundOk = boundOk && (newLabel->vetResources[i] <= vetVetBound(t, i).upperBound);
        boundOk = boundOk && (newLabel->vetResources[i] >= vetVetBound(t, i).lowerBound);
    }

    if(!boundOk)
        return false;

    newLabel->bitSetNg = (label->bitSetNg & ngSet.vetNgSet[t]);

    // Checks if custJ(t) its in custI ngSet
    newLabel->bitSetNg.set(t);
    newLabel->active 		= true;
    newLabel->typeLabel 	= Backward;
    newLabel->ptrLabel  	= label;

    return true;
}

void LabelingAlgorithmNS::startBackwardLabel(Label             *labelPtr,
                                             VetBackwardMask   &vetBackwardMask,
                                             const MatBoundRes &vetVetBound,
                                             int                numResources,
                                             int                dest,
                                             double             labelStart,
                                             int                i,
                                             LabelingData      &lData)
{
    labelPtr->typeLabel = Backward;
    setVetResources0(*labelPtr);
    labelPtr->vetResources[0] = labelStart;
    labelPtr->bitSetNg = 0;
    labelPtr->bitSetNg[dest] = true;

    labelPtr->i = i;
    labelPtr->cust = dest;
    labelPtr->active = true;
    labelPtr->posBucket = 0;
    labelPtr->ptrLabel = nullptr;

    vetBackwardMask.setOnes();

    for(int r = 1; r < numResources; ++r)
    {
        FloatType max = -std::numeric_limits<FloatType>::infinity();
        for(int i = 0; i <= dest; ++i)
            max = std::max(vetVetBound(i, r).upperBound, max);

        if(max == std::numeric_limits<FloatType>::infinity())
            vetBackwardMask[r] = -1;
        else
            labelPtr->vetResources[r] = max;
    }

    labelPtr->j = lData.getIndex(1, labelPtr->vetResources[1]);
    int j = labelPtr->j;

    lData.vetMatBucketBackward[dest].mat(i, j).vetPtrLabel.resize(1);
    lData.vetMatBucketBackward[dest].mat(i, j).vetPtrLabel[0] = labelPtr;
    lData.vetMatBucketBackward[dest].mat(i, j).sizeVetPtrLabel = 1;
}

/*
 *
 * 50
 *
 * custI    = 50
 * custJ(t) = 5
 *
 * (5 50)
 *
 */

/** **************************************************************************************
 *  **************************************************************************************
 *
 * @param vetStepSize_
 * @param numMainResources_
 * @param numCust_              Number of customers of the instance plus one
 *
 *  **************************************************************************************
 *  **************************************************************************************
 */
LabelingAlgorithmNS::LabelingData::LabelingData(const Eigen::Vector<Step, 2> &vetStepSize_,
                                                int                           numMainResources_,
                                                int                           numCust_,
                                                const ArrayResources         &vetMaxResources_)
{
    vetStepSize = vetStepSize_;
    numMainResources = std::min(numMainResources_, 2);
    numCust = numCust_;
    vetNumSteps = {1, 1};

    // Calculates the number of steps of each resource
    for(int r = 0; r < numMainResources; ++r)
    {
        FloatType resource = vetStepSize[r].start;
        int       step = 1;

        while(resource <= vetStepSize[r].end)
        {
            resource += vetStepSize[r].stepSize;
            step += 1;
        }

        if(step > 1)
            step -= 1;

        vetNumSteps[r] = step;

    }

    numMaxSteps = std::max(vetNumSteps[0], vetNumSteps[1]);

    vetMatBucketForward = Eigen::VectorX<MatBucket>(numCust);
    vetMatBucketBackward = Eigen::VectorX<MatBucket>(numCust);
    vetMatBucketForwardClosed = Eigen::VectorX<MatBucket>(numCust);
    for(int i = 0; i < numCust; ++i)
    {
        vetMatBucketForward[i].mat =
            Eigen::Matrix<Bucket, -1, -1, Eigen::RowMajor>(vetNumSteps[0], vetNumSteps[1]);
        vetMatBucketBackward[i].mat =
            Eigen::Matrix<Bucket, -1, -1, Eigen::RowMajor>(vetNumSteps[0], vetNumSteps[1]);
        vetMatBucketForwardClosed[i].mat =
            Eigen::Matrix<Bucket, -1, -1, Eigen::RowMajor>(vetNumSteps[0], vetNumSteps[1]);
    }

    vetMatClosedCBest.resize(numCust);
    for(int i = 0; i < numCust; ++i)
        vetMatClosedCBest[i].setConstant(vetNumSteps[0], vetNumSteps[1], InfFloatType);

    // Rank-1 cuts: reverse index customer -> active cuts (filled by updateRank1CutsData)
    rank1CutsOfCust     = Vector<VectorI>(numCust, VectorI(MaxActiveCuts, -1));
    sizeRank1CutsOfCust = VectorI(numCust, 0);
    vetRank1Cut         = Vector<Rank1Cut>(MaxActiveCuts);
    rank1KeepArc        = Vector<std::bitset<MaxActiveCuts>>(numCust * numCust);
    sizeVetRank1Cut     = 0;
    // |S| = 4, 5
    rank1CutsOfCust45     = Vector<VectorI>(numCust, VectorI(MaxActiveCuts45, -1));
    rank1MultOfCust45     = Vector<VectorI>(numCust, VectorI(MaxActiveCuts45, 0));
    sizeRank1CutsOfCust45 = VectorI(numCust, 0);
    vetRank1Cut45         = Vector<Rank1Cut>(MaxActiveCuts45);
    rank1KeepArc45        = Vector<std::bitset<MaxActiveCuts45>>(numCust * numCust);
    sizeVetRank1Cut45     = 0;

    vetMaxResources = vetMaxResources_;
    rcDefaultStep   = vetStepSize[0];
    buildBucketBounds();
}

void LabelingAlgorithmNS::LabelingData::buildBucketBounds()
{
    vetMatBound = Vector<Matrix<Bound, false>>(2);

    // Generates matBound
    vetMatBound[0] = Matrix<Bound, false>(vetNumSteps[0], vetNumSteps[1]);
    vetMatBound[1] = Matrix<Bound, false>(vetNumSteps[0], vetNumSteps[1]);

    for(int i = 0; i < vetNumSteps[0]; ++i)
    {
        FloatType r00 = vetStepSize[0].start + i * vetStepSize[0].stepSize;

        FloatType r01 = r00 + vetStepSize[0].stepSize;
        for(int j = 0; j < vetNumSteps[1]; ++j)
        {
            FloatType r10 = vetStepSize[1].start + j * vetStepSize[1].stepSize;
            FloatType r11 = r10 + vetStepSize[1].stepSize;

            if(i != 0)
                vetMatBound[0].get(i, j).lowerBound = r00;
            else
                vetMatBound[0].get(i, j).lowerBound = -std::numeric_limits<FloatType>::infinity();

            if(i != (vetNumSteps[0] - 1))
                vetMatBound[0].get(i, j).upperBound = r01;
            else
                vetMatBound[0].get(i, j).upperBound = std::numeric_limits<FloatType>::infinity();

            vetMatBound[1].get(i, j).lowerBound = r10;

            vetMatBound[1].get(i, j).upperBound = r11;
        }
    }


    // Create the index for matForwardRange and matBackwardRang

    Label label;
    label.cust = 1;
    label.active = true;

    matBackwardRange.resize(vetNumSteps[0], vetNumSteps[1]);
    matBackwardRange.setConstant({{-1, -1}, {-1, -1}});

    matForwardRange.resize(vetNumSteps[0], vetNumSteps[1]);
    matForwardRange.setConstant({{-1, -1}, {-1, -1}});

    for(int i = 0; i < vetNumSteps(0); ++i)
    {
        for(int j = 0; j < vetNumSteps(1); ++j)
        {
            label.vetResources[0] = vetMatBound[0](i, j).upperBound;
            label.vetResources[1] = vetMatBound[1](i, j).upperBound;

            label.typeLabel = Forward;
            matForwardRange(i, j) = getListOfIndexForMerge(label);

            label.typeLabel = Backward;
            matBackwardRange(i, j) = getListOfIndexForMerge(label);
        }
    }
}

bool LabelingAlgorithmNS::LabelingData::adaptRcBuckets()
{
    const int n = vetNumSteps[0];
    auto      clear = [&]() {
        rcSample.clear();
        rcSampleStride = 1;
        rcSampleTick   = 0;
    };
    if(n < 2 || (int)rcSample.size() < RcSampleMin)
    {
        clear();
        return false;
    }

    // Share of the sample outside the default range [start, start + n * stepSize) (the
    // first and last buckets also take the values below / above it)
    Step           &st   = vetStepSize[0];
    const Step     &def  = rcDefaultStep;
    const FloatType defHi = def.start + (FloatType)n * def.stepSize;
    size_t          outside = 0;
    for(FloatType v : rcSample)
        outside += (v < def.start || v >= defHi);
    if((double)outside < RcOutsideFrac * (double)rcSample.size())
    {
        clear();
        if(st.start == def.start && st.stepSize == def.stepSize && st.end == def.end)
            return false;
        st = def;                                // the default range fits: back to it
        buildBucketBounds();
        if(PrintRcBucketsG)
            std::printf("rc buckets: default [%.2f, %.2f), step %.2f\n", st.start, defHi,
                        st.stepSize);
        return true;
    }

    const size_t k05 = rcSample.size() / 20;
    const size_t k95 = rcSample.size() - 1 - rcSample.size() / 20;
    std::nth_element(rcSample.begin(), rcSample.begin() + k05, rcSample.end());
    const FloatType lo = rcSample[k05];
    std::nth_element(rcSample.begin(), rcSample.begin() + k95, rcSample.end());
    const FloatType hi = rcSample[k95];
    clear();
    if(!(hi - lo > 1e-6) || !std::isfinite(lo) || !std::isfinite(hi))
        return false;

    // getIndex: val <= start -> 0, val >= end -> n-1, else (val - start) / stepSize (<= n-2)
    const FloatType stepSize = (hi - lo) / (FloatType)(n - 1);
    if(st.start == lo && st.stepSize == stepSize)
        return false;
    st.start    = lo;
    st.stepSize = stepSize;
    st.end      = lo + (FloatType)(n - 1) * stepSize;
    buildBucketBounds();
    if(PrintRcBucketsG)
        std::printf("rc buckets: [%.2f, %.2f), step %.2f (%d buckets)\n", st.start, st.end,
                    st.stepSize, n);
    return true;
}

int LabelingAlgorithmNS::LabelingData::getIndex(int resource, FloatType val)
{
    // Adaptive reduced-cost buckets: sample of the label reduced costs
    if(resource == 0 && AdaptiveRcBucketsG && ++rcSampleTick >= rcSampleStride)
    {
        rcSampleTick = 0;
        rcSample.push_back(val);
        if((int)rcSample.size() >= RcSampleMax)
        {
            size_t k = 0;
            for(size_t t = 0; t < rcSample.size(); t += 2)
                rcSample[k++] = rcSample[t];
            rcSample.resize(k);
            rcSampleStride *= 2;
        }
    }

    const FloatType start = vetStepSize[resource].start;
    const FloatType end = vetStepSize[resource].end;
    const FloatType stepSize = vetStepSize[resource].stepSize;

    const bool valGreterStart = val > start;
    const bool valLessEnd = val < end;
    int        index = 0;

    if(valGreterStart && valLessEnd)
        index = (int)((val - start) / stepSize);

    else if(valGreterStart)
        index = vetNumSteps[resource] - 1;

    return index;
}

void LabelingAlgorithmNS::LabelingData::flushLabel()
{

    for(MatBucket &mat : vetMatBucketForward)
    {

        for(int i = 0; i < vetNumSteps[0]; ++i)
        {
            for(int j = 0; j < vetNumSteps[1]; ++j)
            {
                mat.mat(i, j).flush();
            }
        }
    }

    for(MatBucket &mat : vetMatBucketBackward)
    {

        for(int i = 0; i < vetNumSteps[0]; ++i)
        {
            for(int j = 0; j < vetNumSteps[1]; ++j)
            {
                mat.mat(i, j).flush();
            }
        }
    }

    for(MatBucket &mat : vetMatBucketForwardClosed)
    {
        for(int i = 0; i < vetNumSteps[0]; ++i)
        {
            for(int j = 0; j < vetNumSteps[1]; ++j)
                mat.mat(i, j).flush();
        }
    }

    for(int c = 0; c < vetMatClosedCBest.size(); ++c)
        vetMatClosedCBest[c].setConstant(InfFloatType);
}

std::ostream &LabelingAlgorithmNS::operator<<(std::ostream &out, const Bound &bound)
{
    out << "[" << bound.lowerBound << "; " << bound.upperBound << ")";
    return out;
}

void LabelingAlgorithmNS::LabelingData::removeLabel(Label *label)
{
    if(Print && PrintG)
    {
        std::cout << "Begin removeLabel\n";
        std::cout << *label << "\n";
    }

    int cust = label->cust;
    int i = label->i;
    int j = label->j;

    int pos = label->posBucket;
    int size = 0;

    Bucket *bucket = nullptr;

    if(label->typeLabel == Forward)
        bucket = &vetMatBucketForward[cust].mat(i, j);

    else
        bucket = &vetMatBucketBackward[cust].mat(i, j);

    size = bucket->sizeVetPtrLabel;

    // TODO ERRO OCORRE AQUI
    if(bucket->vetPtrLabel[pos] != label)
    {
        std::cout << "ERROR in posBucket!\n";
        std::cout << "cust(" << cust << "), pos(" << pos << ")\n";

        std::cout << "Backward: " << (label->typeLabel == Backward) << "\n";
        bool find = false;

        for(int i = 0; i < bucket->sizeVetPtrLabel; ++i)
        {
            if(label == bucket->vetPtrLabel[i])
            {
                std::cout << "Achou na posicao errada!\n";
                find = true;
                break;
            }
        }

        if(!find)
        {
            std::cout << "Label IS NOT in this Bucket!\n\n";
        }

        PRINT_DEBUG("", "");
        throw "ERROR";
    }

    if(size > 1)
    {
        for(int t = pos; t < (bucket->sizeVetPtrLabel - 1); ++t)
        {
            bucket->vetPtrLabel[t] = bucket->vetPtrLabel[t + 1];
            bucket->vetPtrLabel[t]->posBucket = t;
        }
    }

    bucket->sizeVetPtrLabel -= 1;
}

void LabelingAlgorithmNS::Bucket::addLabel(LabelingAlgorithmNS::Label *labelPtr)
{

    if(sizeVetPtrLabel == vetPtrLabel.size())
    {
        vetPtrLabel.conservativeResize(2 * (sizeVetPtrLabel + 1));
        for(int i = sizeVetPtrLabel; i < 2 * (sizeVetPtrLabel + 1); ++i)
            vetPtrLabel[i] = nullptr;
    }

    vetPtrLabel[sizeVetPtrLabel] = labelPtr;
    labelPtr->posBucket = sizeVetPtrLabel;
    sizeVetPtrLabel += 1;
}

std::ostream &LabelingAlgorithmNS::operator<<(std::ostream &out, Label &label)
{

    out << "Resouces(";
    for(int r = 0; r < NumMaxResources; ++r)
        out << label.vetResources[r] << " ";
    printRoute(&label);
    out << "); Route("<<printRoute(&label)<<")";

    return out;
}

LabelingAlgorithmNS::Label *LabelingAlgorithmNS::LabelingData::getBestLabel(int cust)
{
    MatBucket &matBucket = vetMatBucketForward[cust];
    Label     *labelBest = nullptr;

    for(int i = 0; i < vetNumSteps[0]; ++i)
    {
        for(int j = 0; j < vetNumSteps[1]; ++j)
        {
            Bucket &bucket = matBucket.mat(i, j);

            for(int t = 0; t < bucket.sizeVetPtrLabel; ++t)
            {
                // TODO: FIX
                Label *label = bucket.vetPtrLabel[t];
                if(label->vetResources[0] < -TolObjSubProb && !labelBest)
                {
                    labelBest = label;
                }
                else if(labelBest)
                {
                    if(label->vetResources[0] < labelBest->vetResources[0])
                        labelBest = label;
                }
            }
        }
    }

    return labelBest;
}

void LabelingAlgorithmNS::LabelingData::setupGraphBucket()
{
    graphBucket = GraphNS::Graph<int>(vetNumSteps[0] * vetNumSteps[1]);
    std::cout << "Num nodes: " << vetNumSteps[0] * vetNumSteps[1] << "\n";
    std::cout << "Num steps: " << vetNumSteps[0] << "; " << vetNumSteps[1] << "\n\n";

    {
        for(int i = 0; i < vetNumSteps[0]; ++i)
        {
            for(int j = 0; j < vetNumSteps[0]; ++j)
            {
                int nodeId0 = getIndexGraphBucket(i, j);

                for(int ii = i; ii < vetNumSteps[0]; ++ii)
                {
                    for(int jj = j + 1; jj < vetNumSteps[1]; ++jj)
                    {
                        int nodeId1 = getIndexGraphBucket(ii, jj);
                        graphBucket.addArc(nodeId0, nodeId1, 1.0);
                    }
                }
            }
        }
    }

    // Bucked (i, j) pode dominar bucked (i', j') onde i' >= i e j' > j;
}

void LabelingAlgorithmNS::LabelingData::dominanceInterBuckets(
    LabelHeap                 &labelHeap,
    int                        numRes,
    const int                  localNumMaxLabel,
    Eigen::VectorX<MatBucket> &vetMatBucket,
    TypeLabel                  typeLabel)
{
    if(Print && PrintG)
        std::cout << "dominanceInterBuckets\n\n";
    // Bucked (i, j) pode dominar bucked (i', j') onde i' > i e j' > j;

    int numDel = 0;

    for(int cust = 1; cust < numCust; ++cust)
    {
        for(int i = 0; i < vetNumSteps[0]; ++i)
        {
            for(int j = 0; j < vetNumSteps[1]; ++j)
            {
                int     nodeId0 = getIndexGraphBucket(i, j);
                Bucket &b0 = vetMatBucket[cust].mat(i, j);
                if(b0.sizeVetPtrLabel == 0)
                    continue;

                for(int ii = i; ii < vetNumSteps[0]; ++ii)
                {
                    for(int jj = j; jj < vetNumSteps[1]; ++jj)
                    {
                        if(ii == i && jj == j)
                            continue;

                        Bucket &b1 = vetMatBucket[cust].mat(ii, jj);
                        if(b1.sizeVetPtrLabel == 0)
                            continue;

                        int t1;
                        // TODO: FIX
                        bool completeDominance = true;

                        if(typeLabel == Forward && ii > i && jj > j)
                            completeDominance = false;
                        else if(typeLabel == Forward && ii > i && jj < j)
                            completeDominance = false;

                        for(int t0 = 0; t0 < b0.sizeVetPtrLabel; ++t0)
                        {
                            t1 = 0;
                            Label *label0 = b0.vetPtrLabel[t0];
                            while(t1 < b1.sizeVetPtrLabel)
                            {

                                Label *label1 = b1.vetPtrLabel[t1];
                                bool   dominance = false;

                                if(completeDominance)
                                {
                                    auto[domi_0, domi_1] = checkCompleteDominancePair(*label0, *label1, numRes);
                                    dominance = domi_0;
                                }
                                else
                                    dominance = checkDominanceSubSet(*label0, *label1);

                                if(dominance)
                                {

                                    Label *label = b1.vetPtrLabel[t1];
                                    if(label != labelHeap.vet[label->posHeap])
                                    {
                                        std::cout << "ERROR, label(" << label
                                                  << ") != labelHeap.vet[label->pos]("
                                                  << labelHeap.vet[label->posHeap] << "\n\n";
                                        PRINT_DEBUG("", "");
                                        throw "ERROR";
                                    }

                                    labelHeap.deleteKey(b1.vetPtrLabel[t1]->posHeap);
                                    vetLabelPoolG[cust].delT(b1.vetPtrLabel[t1]);

                                    if(t1 == (b1.sizeVetPtrLabel - 1))
                                    {
                                        b1.vetPtrLabel[t1] = nullptr;
                                    }
                                    else
                                    {
                                        for(int i = t1; i < (b1.sizeVetPtrLabel - 1); ++i)
                                        {
                                            b1.vetPtrLabel[i] = b1.vetPtrLabel[i + 1];
                                            b1.vetPtrLabel[i]->posBucket = i;
                                        }

                                        b1.vetPtrLabel[b1.sizeVetPtrLabel - 1] = nullptr;
                                    }

                                    b1.sizeVetPtrLabel -= 1;

                                    numDel += 1;
                                    continue;
                                }
                                else
                                    t1 += 1;
                            }
                        }
                    }
                }
            }
        }
    }

}

bool LabelingAlgorithmNS::checkDistance(
    const Eigen::Matrix<FloatType, -1, -1, Eigen::RowMajor> &matDist)
{

    for(int i = 0; i < matDist.rows(); ++i)
    {
        for(int j = 0; j < matDist.cols(); ++j)
        {
            if(matDist(i, j) < 0.0)
                return false;
        }
    }

    return true;
}

/** **************************************************************************************
 *  **************************************************************************************
 *
 * @brief Performs intra-bucket dominance check for a given label
 * @details
 * Performs an intra-bucket dominance check for a given label. Since the labels are
 *      sorted by reduced cost, this function is responsible for finding the correct
 *      position of (labelPtrAux) in the bucket. It first locates the correct
 *      position while testing the dominance of (<label>, labelPtrAux). After
 *      finding the correct position, it then tests the dominance of the others labels
 *      ( labelPtrAux, <label>), where <label> are labels which are greater then
 *      labelPtrAux in the reduced cost.
 *
 * @param cust          Customer node
 * @param labelPtrAux   Pointer to the label being checked
 * @param lData         Reference to the labeling data structure
 * @param labelHeap     Reference to the heap of labels
 * @param numRes        Number of resources being considered
 * @param dest          Destination node
 * @param correctPos    Reference to an integer storing the correct position
 *                          for insertion or modification
 * @return              Pointer to the modified or resulting bucket after dominance check.
 *
 *  **************************************************************************************
 *  **************************************************************************************
 */
Bucket *LabelingAlgorithmNS::dominanceIntraBucketForward(int           cust,
                                                         Label        *labelPtrAux,
                                                         LabelingData &lData,
                                                         LabelHeap    &labelHeap,
                                                         int           numRes,
                                                         int           dest,
                                                         int          &correctPos)
{
    const bool rmFromHeap = (cust != dest);
    Bucket    *bucketPtr = nullptr;

    if(cust != dest)
    {
        // Find index from resources
        int i = lData.getIndex(0, labelPtrAux->vetResources[0]);
        int j = 0;
        if(lData.numMainResources > 1)
            j = lData.getIndex(1, labelPtrAux->vetResources[1]);

        labelPtrAux->i = i;
        labelPtrAux->j = j;
        labelPtrAux->cust = cust;

        if(Print && PrintG)
            std::cout << "\t\ti(" << i << "); j(" << j << ")\n";

        bucketPtr = &lData.vetMatBucketForward[cust].mat(i, j);
    }
    else
    {

        labelPtrAux->i = 0;
        labelPtrAux->j = 0;
        labelPtrAux->cust = cust;
        bucketPtr = &lData.vetMatBucketForward[cust].mat(0, 0);
    }

    // Get the correct possition
    correctPos = 0;
    while(correctPos < bucketPtr->sizeVetPtrLabel)
    {
        if(doubleGreaterEqual(bucketPtr->vetPtrLabel[correctPos]->vetResources[0],
                              labelPtrAux->vetResources[0],
                              FloatEp))
            break;
        correctPos += 1;
    }

    int before = correctPos;

    // Search for labels with have equal resources
    while(correctPos < bucketPtr->sizeVetPtrLabel)
    {
        if(doubleEqual(bucketPtr->vetPtrLabel[correctPos]->vetResources[0],
                       labelPtrAux->vetResources[0],
                       FloatEp))
        {
            bool equal = true;
            for(int r = 1; r < numRes; ++r)
            {
                if(!doubleEqual(bucketPtr->vetPtrLabel[correctPos]->vetResources[r],
                                labelPtrAux->vetResources[r],
                                FloatEp))
                {
                    equal = false;
                    break;
                }
            }

            if(equal)
            {
                if(checkDominanceSubSet(*bucketPtr->vetPtrLabel[correctPos], *labelPtrAux))
                {
                    labelPtrAux = nullptr;
                    return nullptr;
                }
                else if(checkDominanceSubSet(*labelPtrAux, *bucketPtr->vetPtrLabel[correctPos]))
                {
                    if(rmFromHeap)
                        labelHeap.deleteKey(bucketPtr->vetPtrLabel[correctPos]->posHeap);

                    vetLabelPoolG[cust].delT(bucketPtr->vetPtrLabel[correctPos]);

                    for(int ii = correctPos; ii < (bucketPtr->sizeVetPtrLabel - 1); ++ii)
                    {
                        bucketPtr->vetPtrLabel[ii] = bucketPtr->vetPtrLabel[ii + 1];
                        bucketPtr->vetPtrLabel[ii]->posBucket = ii;
                    }

                    bucketPtr->sizeVetPtrLabel -= 1;
                }
                else
                    correctPos += 1;
            }
            else
                correctPos += 1;
        }
        else
            break;
    }

    // Labels before correctPos can dominate labelPtrAux;
    for(int ii = 0; ii < before; ++ii)
    {

        bool canDomindate = true;
        for(int r = 1; r < numRes; ++r)
        {
            if(doubleGreater(bucketPtr->vetPtrLabel[ii]->vetResources[r],
                             labelPtrAux->vetResources[r],
                             FloatEp))
            {
                canDomindate = false;
                break;
            }
        }

        if(canDomindate)
        {
            if(checkDominanceSubSet(*bucketPtr->vetPtrLabel[ii], *labelPtrAux))
            {
                labelPtrAux = nullptr;
                return nullptr;
            }
        }
    }

    // Search for labels with have equal resources

    // Labels after correctPos (inclusive) can be dominated by labelPtrAux
    int bucketSizeVetPtrLabel = bucketPtr->sizeVetPtrLabel;
    int ii = correctPos;

    while(ii < bucketSizeVetPtrLabel)
    {
        bool canDominate = true;
        for(int r = 1; r < numRes; ++r)
        {
            if(doubleGreater(labelPtrAux->vetResources[r],
                             bucketPtr->vetPtrLabel[ii]->vetResources[r],
                             FloatEp))
            {
                canDominate = false;
                break;
            }
        }

        if(canDominate)
        {
            if(checkDominanceSubSet(*labelPtrAux, *bucketPtr->vetPtrLabel[ii]))
            {
                // Remove bucket.vetPtrLabel[ii]
                if(rmFromHeap)
                    labelHeap.deleteKey(bucketPtr->vetPtrLabel[ii]->posHeap);

                vetLabelPoolG[cust].delT(bucketPtr->vetPtrLabel[ii]);

                for(int t = ii; t < (bucketPtr->sizeVetPtrLabel - 1); ++t)
                {
                    bucketPtr->vetPtrLabel[t] = bucketPtr->vetPtrLabel[t + 1];
                    bucketPtr->vetPtrLabel[t]->posBucket = t;
                }

                bucketPtr->sizeVetPtrLabel -= 1;
                bucketSizeVetPtrLabel -= 1;
                continue; // while ii
            }
        }

        ii += 1;
    }

    if(labelPtrAux == nullptr)
        return nullptr;

    maxDistG = std::max(maxDistG, labelPtrAux->vetResources[0]);
    minDistG = std::min(minDistG, labelPtrAux->vetResources[0]);

    labelPtrAux->active = true;

    return bucketPtr;
}

/**
 * @brief LabelingAlgorithmNS::dominanceIntraBucketBackward
 * @param cust
 * @param labelPtrAux
 * @param lData
 * @param labelHeap
 * @param numRes
 * @param dest
 * @param correctPos
 * @return
 */
Bucket *LabelingAlgorithmNS::dominanceIntraBucketBackward(int           cust,
                                                          Label        *labelPtrAux,
                                                          LabelingData &lData,
                                                          LabelHeap    &labelHeap,
                                                          int           numRes,
                                                          int           dest,
                                                          int          &correctPos)
{

    const bool rmFromHeap = (cust != dest);
    Bucket    *bucketPtr = nullptr;

    if(cust != dest || true)
    {
        // Find index from resources
        int i = lData.getIndex(0, labelPtrAux->vetResources[0]);
        int j = 0;
        if(lData.numMainResources > 1)
            j = lData.getIndex(1, labelPtrAux->vetResources[1]);

        labelPtrAux->i = i;
        labelPtrAux->j = j;
        labelPtrAux->cust = cust;

        if(Print && PrintG)
            std::cout << "\t\ti(" << i << "); j(" << j << ")\n";

        bucketPtr = &lData.vetMatBucketBackward[cust].mat(i, j);
    }
    else
    {

        labelPtrAux->i = 0;
        labelPtrAux->j = 0;
        labelPtrAux->cust = cust;
        bucketPtr = &lData.vetMatBucketForward[cust].mat(0, 0);
    }

    // Get the correct possition
    correctPos = 0;
    while(correctPos < bucketPtr->sizeVetPtrLabel)
    {
        if(doubleGreaterEqual(bucketPtr->vetPtrLabel[correctPos]->vetResources[0],
                              labelPtrAux->vetResources[0],
                              FloatEp))
            break;
        correctPos += 1;
    }

    int before = correctPos;

    // Search for labels with have equal resources
    while(correctPos < bucketPtr->sizeVetPtrLabel)
    {
        if(doubleEqual(bucketPtr->vetPtrLabel[correctPos]->vetResources[0],
                       labelPtrAux->vetResources[0],
                       FloatEp))
        {

            bool equal = true;
            for(int r = 1; r < numRes; ++r)
            {
                if(!doubleEqual(bucketPtr->vetPtrLabel[correctPos]->vetResources[r],
                                labelPtrAux->vetResources[r],
                                FloatEp))
                {
                    equal = false;
                    break;
                }
            }

            if(equal)
            {
                if(checkDominanceSubSet(*bucketPtr->vetPtrLabel[correctPos], *labelPtrAux))
                {
                    labelPtrAux = nullptr;
                    return nullptr;
                }
                else if(checkDominanceSubSet(*labelPtrAux, *bucketPtr->vetPtrLabel[correctPos]))
                {
                    if(rmFromHeap)
                        labelHeap.deleteKey(bucketPtr->vetPtrLabel[correctPos]->posHeap);

                    vetLabelPoolG[cust].delT(bucketPtr->vetPtrLabel[correctPos]);

                    for(int ii = correctPos; ii < (bucketPtr->sizeVetPtrLabel - 1); ++ii)
                    {
                        bucketPtr->vetPtrLabel[ii] = bucketPtr->vetPtrLabel[ii + 1];
                        bucketPtr->vetPtrLabel[ii]->posBucket = ii;
                    }

                    bucketPtr->sizeVetPtrLabel -= 1;
                }
                else
                    correctPos += 1;
            }
            else
                correctPos += 1;
        }
        else
            break;
    }

    // Labels before correctPos can dominate labelPtrAux;
    for(int ii = 0; ii < before; ++ii)
    {

        bool canDomindate = true;
        for(int r = 1; r < numRes; ++r)
        {
            if(doubleLess(bucketPtr->vetPtrLabel[ii]->vetResources[r],
                          labelPtrAux->vetResources[r],
                          FloatEp))
            {
                canDomindate = false;
                break;
            }
        }

        if(canDomindate)
        {
            if(checkDominanceSubSet(*bucketPtr->vetPtrLabel[ii], *labelPtrAux))
            {
                labelPtrAux = nullptr;
                return nullptr;
            }
        }
    }

    // Labels after correctPos (inclusive) can be dominated by labelPtrAux
    int bucketSizeVetPtrLabel = bucketPtr->sizeVetPtrLabel;
    int ii = correctPos;

    while(ii < bucketSizeVetPtrLabel)
    {
        bool canDominate = true;
        for(int r = 1; r < numRes; ++r)
        {
            if(doubleLess(labelPtrAux->vetResources[r],
                          bucketPtr->vetPtrLabel[ii]->vetResources[r],
                          FloatEp))
            {
                canDominate = false;
                break;
            }
        }

        if(canDominate)
        {
            if(checkDominanceSubSet(*labelPtrAux, *bucketPtr->vetPtrLabel[ii]))
            {
                // Remove bucket.vetPtrLabel[ii]
                if(rmFromHeap)
                    labelHeap.deleteKey(bucketPtr->vetPtrLabel[ii]->posHeap);

                vetLabelPoolG[cust].delT(bucketPtr->vetPtrLabel[ii]);

                for(int t = ii; t < (bucketPtr->sizeVetPtrLabel - 1); ++t)
                {
                    bucketPtr->vetPtrLabel[t] = bucketPtr->vetPtrLabel[t + 1];
                    bucketPtr->vetPtrLabel[t]->posBucket = t;
                }

                bucketPtr->sizeVetPtrLabel -= 1;
                bucketSizeVetPtrLabel -= 1;
                continue; // while ii
            }
        }

        ii += 1;
    }

    if(labelPtrAux == nullptr)
        return nullptr;

    maxDistG = std::max(maxDistG, labelPtrAux->vetResources[0]);
    minDistG = std::min(minDistG, labelPtrAux->vetResources[0]);

    labelPtrAux->active = true;

    return bucketPtr;
}

std::pair<bool, bool> LabelingAlgorithmNS::checkCompleteDominancePair(const Label &l0,
                                                                      const Label &l1,
                                                                      int 		   numResources)
{
    if(l0.cust != l1.cust)
    {
        std::cout << "ERROR, lo.cust(" << l0.cust << ") != l1.cust(" << l1.cust << ")\n\n";
        PRINT_DEBUG("", "");
        throw "ERROR";
    }

    bool l0_dominates = true;
    bool l1_dominates = true;

    if(l0.typeLabel == Forward)
    {
        // Check the resources
        for(int i = 0; i < numResources; ++i)
        {
            if(doubleGreater(l0.vetResources[i], l1.vetResources[i], FloatEp))
            {
                l0_dominates = false;
                if(!l1_dominates) return {false, false};
            }
            else if(doubleLess(l0.vetResources[i], l1.vetResources[i], FloatEp))
            {
                l1_dominates = false;
                if(!l0_dominates) return {false, false};
            }

        }
    }
    else
    {
        if(doubleGreater(l0.vetResources[0], l1.vetResources[0], FloatEp))
            l0_dominates = false;
        else if(doubleLess(l0.vetResources[0], l1.vetResources[0], FloatEp))
            l1_dominates = false;
        if(!l0_dominates && !l1_dominates)
            return {false, false};

        for(int i = 1; i < numResources; ++i)
        {
            if(doubleLess(l0.vetResources[i], l1.vetResources[i], FloatEp))
            {
                l0_dominates = false;
                if(!l1_dominates) return {false, false};
            }
            else if(doubleGreater(l0.vetResources[i], l1.vetResources[i], FloatEp))
            {
                l1_dominates = false;
                if(!l0_dominates) return {false, false};
            }
        }
    }

    if(l0_dominates)
        l0_dominates = checkDominanceSubSet(l0, l1);
    if(l1_dominates)
        l1_dominates = checkDominanceSubSet(l1, l0);

    return {l0_dominates, l1_dominates};
}

void LabelingAlgorithmNS::convertLabelBackwardToForward(Label                *label,
                                                        const ArrayResources &vetMaxResources,
                                                        int                   numResources)
{
    if(label->typeLabel == Forward)
    {
        std::cout << "Label(" << label << ") is alrey of the Forward type!\n";
        PRINT_DEBUG("", "");
        throw "ERROR";
    }

    for(int r = 1; r < numResources; ++r)
        label->vetResources[r] = vetMaxResources[r] - label->vetResources[r];

    label->typeLabel = Forward;
}

Bucket *LabelingAlgorithmNS::dominanceIntraBucketSlow(int           cust,
                                                      Label        *label,
                                                      LabelingData &lData,
                                                      LabelHeap    *labelHeap,
                                                      int           numRes,
                                                      int           dest,
                                                      int          &correctPos,
                                                      bool          useNg)
{
    const int sortRes = 0;
    Bucket *bucketPtr = nullptr;

    if(cust != dest || (cust == dest && label->typeLabel == Backward))
    {
        // Find index from resources
        int i = lData.getIndex(0, label->vetResources[0]);
        int j = 0;
        if(lData.numMainResources > 1)
            j = lData.getIndex(1, label->vetResources[1]);

        label->i = i;
        label->j = j;
        label->cust = cust;

        if(Print && PrintG)
            std::cout << "\t\ti(" << i << "); j(" << j << ")\n";

        if(label->typeLabel == Backward)
            bucketPtr = &lData.vetMatBucketBackward[cust].mat(i, j);
        else if(label->typeLabel == Forward)
            bucketPtr = &lData.vetMatBucketForward[cust].mat(i, j);
        else
        {
            std::printf("Error, typeLabel is not Backward or Forward!\n");
            PRINT_EXIT();
        }
    }
    else
    {

        label->i = 0;
        label->j = 0;
        label->cust = cust;
        bucketPtr = &lData.vetMatBucketForward[cust].mat(0, 0);
    }

    int i=0;
    correctPos = -1;
    const double labelVal = label->vetResources[sortRes];

    // TEST (ExactDestKeepAll): keep every complete route, sorted by reduced cost.
    if(destNoDominanceG && cust == dest && label->typeLabel == Forward)
    {
        correctPos = lowerBoundIdx(labelVal, bucketPtr);
        return bucketPtr;
    }

    // !useNg (heuristic labeling): resource-only dominance, the ng-sets are ignored.
    // Only forward labels at a customer; the destination and backward labels keep the
    // full test.
    const bool resOnly = !useNg && label->typeLabel == Forward && cust != dest;
    auto dom = [&](const Label &a, const Label &b) -> bool
    {
        return resOnly ? checkResourceDominance(a, b, numRes, lData)
                       : checkCompleteDominance(a, b, numRes, lData);
    };

    // candidates that may dominate L: [0, endDom)
    int endDom   = upperBoundIdx(labelVal + FloatEp, bucketPtr);
    // candidates L may dominate: [beginDom, n)
    int beginDom = lowerBoundIdx(labelVal - FloatEp, bucketPtr);

    // Plain static (not thread_local): the labeling runs on one thread, and on macOS
    // thread_local costs a TLS lookup (_tlv_get_addr) on every call.
    static VectorI vetRm(100000);
    int sizeVetRm = 0;

    for(int i=0; i < endDom; ++i)
    {
        if(dom(*bucketPtr->vetPtrLabel[i], *label))
        {
            correctPos = -1;
            return nullptr;
        }
    }

    // Labels that were already extended (closed) can also dominate the new label.
    // As for open labels, only closed buckets (ii, jj) with ii <= label->i and
    // jj <= label->j can contain a dominating label. All of them are scanned (no window).
    if(UseClosedBuckets && label->typeLabel == Forward && cust != dest)   // TEMP test
    {
        MatBucket &matClosed = lData.vetMatBucketForwardClosed[cust];
        const auto &cBest = lData.vetMatClosedCBest[cust];
        const int li = label->i;
        const int lj = label->j;

        // 1) Same reduced-cost row (ii = li), load buckets lj, lj-1, ..., 0.
        //    cBest(li, jj) = lowest closed reduced cost in buckets (li, 0..jj): once it is
        //    above the label's reduced cost, no closed label of the row at these loads
        //    can dominate it -> stop.
        for(int jj = lj; jj >= 0; --jj)
        {
            if(cBest(li, jj) > labelVal + FloatEp)
                break;

            const Bucket *closed = &matClosed.mat(li, jj);
            if(closed->sizeVetPtrLabel == 0)
                continue;

            // Sorted by reduced cost: only [0, endClosed) can dominate.
            const int endClosed = upperBoundIdx(labelVal + FloatEp, closed);
            for(int t = 0; t < endClosed; ++t)
            {
                if(dom(*closed->vetPtrLabel[t], *label))
                {
                    correctPos = -1;
                    return nullptr;
                }
            }
        }

        // 2) Lower reduced-cost rows (ii < li): every closed label there has a lower
        //    reduced cost, so cBest cannot skip anything.
        for(int jj = lj; jj >= 0; --jj)
        {
            for(int ii = li - 1; ii >= 0; --ii)
            {
                const Bucket *closed = &matClosed.mat(ii, jj);
                if(closed->sizeVetPtrLabel == 0)
                    continue;

                // Orange bucket: strictly lower reduced cost AND strictly lower load.
                // Every label here has smaller resources: only the ng-set test is left.
                // (Valid only when the buckets cover all resources: numRes <= 2.)
                // Not with rank-1 cuts: a lower reduced cost is not enough, the closed/open
                // label may still owe cut penalties (rank1Extra) -> use the full dom() test.
                if(numRes <= 2 && ii < label->i && jj < label->j && lData.sizeVetRank1Cut == 0 &&
                   lData.sizeVetRank1Cut45 == 0)
                {
                    if(resOnly)                        // any label here dominates
                    {
                        correctPos = -1;
                        return nullptr;
                    }

                    for(int t = 0; t < closed->sizeVetPtrLabel; ++t)
                    {
                        if(checkDominanceSubSet(*closed->vetPtrLabel[t], *label))
                        {
                            correctPos = -1;
                            return nullptr;
                        }
                    }
                    continue;
                }

                // Own bucket, same row or same column: full comparison.
                // The closed bucket is sorted by reduced cost: only [0, endClosed)
                // can dominate.
                const int endClosed = upperBoundIdx(labelVal + FloatEp, closed);

                for(int t = 0; t < endClosed; ++t)
                {
                    if(dom(*closed->vetPtrLabel[t], *label))
                    {
                        correctPos = -1;
                        return nullptr;
                    }
                }
            }
        }
    }

    // A label can only be dominated by labels with reduced cost <= its own and
    // load <= its own, i.e. labels stored in buckets (ii, jj) with ii <= label->i and
    // jj <= label->j. The own bucket was checked above; here we check the others.
    // Only forward labels at a customer: the destination uses a single bucket (0, 0),
    // and for backward labels the order of resource 1 is reversed.
    if(label->typeLabel == Forward && cust != dest)
    {
        MatBucket &matBucket = lData.vetMatBucketForward[cust];

        for(int jj = label->j; jj >= 0; --jj)          // closest loads first
        {
            for(int ii = label->i; ii >= 0; --ii)
            {
                if(ii == label->i && jj == label->j)
                    continue;                          // own bucket: already checked

                const Bucket *b = &matBucket.mat(ii, jj);
                if(b->sizeVetPtrLabel == 0)
                    continue;

                // Orange bucket: strictly lower reduced cost AND strictly lower load.
                // getIndex() never decreases, so every label here already has smaller
                // resources than the new one; only the ng-set test is left.
                // (Valid only when the buckets cover all resources: numRes <= 2.)
                // Not with rank-1 cuts: a lower reduced cost is not enough, the closed/open
                // label may still owe cut penalties (rank1Extra) -> use the full dom() test.
                if(numRes <= 2 && ii < label->i && jj < label->j && lData.sizeVetRank1Cut == 0 &&
                   lData.sizeVetRank1Cut45 == 0)
                {
                    if(resOnly)                        // any label here dominates
                    {
                        correctPos = -1;
                        return nullptr;
                    }

                    for(int t = 0; t < b->sizeVetPtrLabel; ++t)
                    {
                        if(checkDominanceSubSet(*b->vetPtrLabel[t], *label))
                        {
                            correctPos = -1;
                            return nullptr;
                        }
                    }
                    continue;
                }

                // Same row or same column: full comparison.
                // The bucket is sorted by reduced cost: only [0, end) can dominate.
                const int end = upperBoundIdx(labelVal + FloatEp, b);

                for(int t = 0; t < end; ++t)
                {
                    if(dom(*b->vetPtrLabel[t], *label))
                    {
                        correctPos = -1;
                        return nullptr;
                    }
                }
            }
        }
    }

    for(int i=beginDom; i < bucketPtr->sizeVetPtrLabel; ++i)
    {
        if(dom(*label, *bucketPtr->vetPtrLabel[i]))
        {
            vetRm[sizeVetRm] = i;
            sizeVetRm += 1;
        }
    }

    if(sizeVetRm > 0)
        removeBatchFromBucket(vetRm, sizeVetRm, bucketPtr);

    // The new label survived. It can only dominate labels with reduced cost >= its own
    // and load >= its own, i.e. labels stored in buckets (ii, jj) with ii >= label->i
    // and jj >= label->j. The own bucket was handled above; here we handle the others.
    // Every label still stored in a bucket has not been extended yet (labels are
    // removed from their bucket when extended), so it has no children and can be
    // deleted safely.
    // Only forward labels at a customer (same reasons as the check above).
    if(label->typeLabel == Forward && cust != dest)
    {
        MatBucket &matBucket = lData.vetMatBucketForward[cust];
        const int  numSteps0 = (int)matBucket.mat.rows();
        const int  numSteps1 = (int)matBucket.mat.cols();

        for(int jj = label->j; jj < numSteps1; ++jj)
        {
            for(int ii = label->i; ii < numSteps0; ++ii)
            {
                if(ii == label->i && jj == label->j)
                    continue;                          // own bucket: already handled

                Bucket *b = &matBucket.mat(ii, jj);
                if(b->sizeVetPtrLabel == 0)
                    continue;

                sizeVetRm = 0;

                // Gray bucket: strictly higher reduced cost AND strictly higher load.
                // Every label here already has larger resources than the new one;
                // only the ng-set test is left. (Valid only when numRes <= 2.)
                if(numRes <= 2 && ii > label->i && jj > label->j)
                {
                    if(resOnly)                        // every label here is dominated
                    {
                        for(int t = 0; t < b->sizeVetPtrLabel; ++t)
                            vetRm[t] = t;
                        removeBatchFromBucket(vetRm, b->sizeVetPtrLabel, b);
                        continue;
                    }

                    for(int t = 0; t < b->sizeVetPtrLabel; ++t)
                    {
                        if(checkDominanceSubSet(*label, *b->vetPtrLabel[t]))
                        {
                            vetRm[sizeVetRm] = t;
                            sizeVetRm += 1;
                        }
                    }

                    if(sizeVetRm > 0)
                        removeBatchFromBucket(vetRm, sizeVetRm, b);
                    continue;
                }

                // Same row or same column: full comparison.
                // The bucket is sorted by reduced cost: only [begin, size) can be
                // dominated by the new label.
                const int begin = lowerBoundIdx(labelVal - FloatEp, b);
                for(int t = begin; t < b->sizeVetPtrLabel; ++t)
                {
                    if(dom(*label, *b->vetPtrLabel[t]))
                    {
                        vetRm[sizeVetRm] = t;
                        sizeVetRm += 1;
                    }
                }

                if(sizeVetRm > 0)
                    removeBatchFromBucket(vetRm, sizeVetRm, b);
            }
        }
    }

    correctPos = lowerBoundIdx(labelVal, bucketPtr);
    return bucketPtr;

    if(correctPos == -1)
        correctPos = bucketPtr->sizeVetPtrLabel;


    return bucketPtr;
}

Bucket *LabelingAlgorithmNS::dominanceIntraBucketFast1(int           cust,
                                                       Label        *labelPtrAux,
                                                       LabelingData &lData,
                                                       LabelHeap    *labelHeap,
                                                       int           numRes,
                                                       int           dest,
                                                       int          &correctPos)
{

    bool    rmFromHeap = true;
    Bucket *bucketPtr = nullptr;

    if((labelPtrAux->typeLabel == Forward && cust == dest) || !labelHeap)
        rmFromHeap = false;
    else if(labelPtrAux->typeLabel == Backward && cust == 0)
        rmFromHeap = false;

    if(cust != dest)
    {
        // Find index from resources
        int i = lData.getIndex(0, labelPtrAux->vetResources[0]);
        int j = lData.getIndex(1, labelPtrAux->vetResources[1]);

        labelPtrAux->i = i;
        labelPtrAux->j = j;
        labelPtrAux->cust = cust;

        if(Print)
            std::cout << "\t\ti(" << i << "); j(" << j << ")\n";

        bucketPtr = lData.getBucket(labelPtrAux);
    }
    else
    {

        labelPtrAux->i = 0;
        labelPtrAux->j = 0;
        labelPtrAux->cust = cust;
        bucketPtr = lData.getBucket(labelPtrAux);
    }

    if(bucketPtr->sizeVetPtrLabel == 0)
    {
        correctPos = 0;
        return bucketPtr;
    }

    // Binary search

    if(bucketPtr->sizeVetPtrLabel > 0)
    {

        int start = 0;
        int end = bucketPtr->sizeVetPtrLabel - 1;

        const FloatType find = labelPtrAux->vetResources[0];

        correctPos = -1;
        while(start <= end)
        {
            int       mid = start + (end - start) / 2;
            FloatType rc = bucketPtr->vetPtrLabel[mid]->vetResources[0];

            if(doubleEqual(find, rc, 1E-5))
            {
                correctPos = mid;
                break;
            }

            if(find < rc)
                end = mid - 1;
            else
                start = mid + 1;
        }

        if(correctPos == -1)
            correctPos = start;

        if(correctPos < bucketPtr->sizeVetPtrLabel)
        {
            while(correctPos > 0 &&
                  doubleEqual(find, bucketPtr->vetPtrLabel[correctPos]->vetResources[0], 1E-5))
                correctPos -= 1;
        }
    }
    else
    {
        correctPos = 0;
        return bucketPtr;
    }

    int min = std::min(correctPos, bucketPtr->sizeVetPtrLabel);

    // Labels before correctPos can dominate labelPtrAux;
    for(int ii = 0; ii < min; ++ii)
    {
        bool canDomindate = true;

        for(int r = 1; r < numRes; ++r)
        {
            if(!(bucketPtr->vetPtrLabel[ii]->vetResources[r] < labelPtrAux->vetResources[r]))
            {
                canDomindate = false;
                break;
            }
        }

        if(canDomindate)
        {
            if(checkDominanceSubSet(*bucketPtr->vetPtrLabel[ii], *labelPtrAux))
            {

                correctPos = -1;
                return nullptr;
            }
        }
    }

    // Search for labels with have equal resources
    int pos = correctPos;

    if(pos >= bucketPtr->sizeVetPtrLabel)
    {
        return bucketPtr;
    }

    while(doubleEqual(labelPtrAux->vetResources[0],
                      bucketPtr->vetPtrLabel[pos]->vetResources[0],
                      (FloatType)1E-5))
    {
        Label *bucketLabel = bucketPtr->vetPtrLabel[pos];
        bool   lessEqual = true;
        bool   equal = true;

        for(int i = 1; i < numRes; ++i)
        {
            lessEqual = lessEqual && labelPtrAux->vetResources[i] <=
                                         bucketPtr->vetPtrLabel[pos]->vetResources[i];
            equal = equal && doubleEqual(labelPtrAux->vetResources[i],
                                         bucketPtr->vetPtrLabel[pos]->vetResources[i],
                                         (FloatType)1E-5);
        }

        if(equal)
        {

            if(checkDominanceSubSet(*labelPtrAux, *bucketLabel))
            {
                bucketLabel->i = -1;
                bucketLabel->j = -1;

                if(rmFromHeap)
                    labelHeap->deleteKey(bucketLabel->posHeap);

                vetLabelPoolG[bucketLabel->cust].delT(bucketLabel);
                bucketPtr->removeElement(pos);
            }

            if(checkDominanceSubSet(*bucketLabel, *labelPtrAux))
            {
                correctPos = -1;
                return nullptr;
            }
        }
        else if(lessEqual)
        {

            if(checkDominanceSubSet(*labelPtrAux, *bucketLabel))
            {
                bucketLabel->i = -1;
                bucketLabel->j = -1;

                if(rmFromHeap)
                    labelHeap->deleteKey(bucketLabel->posHeap);

                vetLabelPoolG[bucketLabel->cust].delT(bucketLabel);
                bucketPtr->removeElement(pos);
            }
        }
        else
        {
            lessEqual = true;

            for(int i = 1; i < numRes; ++i)
                lessEqual = lessEqual && bucketPtr->vetPtrLabel[pos]->vetResources[i] <=
                                             labelPtrAux->vetResources[i];

            if(lessEqual)
            {
                // Chck if the label in bucketPtr dominate labelPtrAux
                if(checkDominanceSubSet(*bucketLabel, *labelPtrAux))
                {
                    correctPos = -1;
                    return nullptr;
                }
                else
                    pos += 1;
            }
            else
                pos += 1;
        }

        if(pos >= bucketPtr->sizeVetPtrLabel)
            break;
    }

    // Labels after correctPos (inclusive) can be dominated by labelPtrAux
    int ii = pos;

    while(ii < bucketPtr->sizeVetPtrLabel)
    {
        bool canDominate = true;
        for(int r = 1; r < numRes; ++r)
        {
            if(labelPtrAux->vetResources[r] < bucketPtr->vetPtrLabel[ii]->vetResources[r])
            {
                canDominate = false;
                break;
            }
        }

        if(canDominate)
        {
            if(checkDominanceSubSet(*labelPtrAux, *bucketPtr->vetPtrLabel[ii]))
            {
                // Remove bucket.vetPtrLabel[ii]

                bucketPtr->vetPtrLabel[ii]->i = -1;
                bucketPtr->vetPtrLabel[ii]->j = -1;

                if(rmFromHeap)
                    labelHeap->deleteKey(bucketPtr->vetPtrLabel[ii]->posHeap);

                vetLabelPoolG[cust].delT(bucketPtr->vetPtrLabel[ii]);
                bucketPtr->removeElement(ii);

                continue; // while ii
            }
        }

        ii += 1;
    }

    if(labelPtrAux == nullptr)
        return nullptr;

    labelPtrAux->active = true;

    int size = bucketPtr->sizeVetPtrLabel;
    int correctPos2;

    Bucket *bucketPtr2 =
        dominanceIntraBucketSlow(cust, labelPtrAux, lData, labelHeap, numRes, dest, correctPos2);
    if(bucketPtr2 == nullptr)
    {
        PRINT_EXIT();
    }

    if(size != bucketPtr2->sizeVetPtrLabel)
    {
        PRINT_EXIT();
    }

    return bucketPtr;
}

Bucket *LabelingAlgorithmNS::dominanceIntraBucketFast0(int           cust,
                                                       Label        *labelPtrAux,
                                                       LabelingData &lData,
                                                       LabelHeap    *labelHeap,
                                                       int           numRes,
                                                       int           dest,
                                                       int          &correctPos)
{

    const bool rmFromHeap = (cust != dest) && labelHeap;
    Bucket    *bucketPtr = nullptr;

    if(cust != dest)
    {
        // Find index from resources
        int i = lData.getIndex(0, labelPtrAux->vetResources[0]);
        int j = 0;
        if(lData.numMainResources > 1)
            j = lData.getIndex(1, labelPtrAux->vetResources[1]);

        labelPtrAux->i = i;
        labelPtrAux->j = j;
        labelPtrAux->cust = cust;

        if(Print && PrintG)
            std::cout << "\t\ti(" << i << "); j(" << j << ")\n";

        bucketPtr = &lData.vetMatBucketForward[cust].mat(i, j);
    }
    else
    {
        labelPtrAux->i = 0;
        labelPtrAux->j = 0;
        labelPtrAux->cust = cust;
        bucketPtr = &lData.vetMatBucketForward[cust].mat(0, 0);
    }

    int pos = 0;

    if(bucketPtr->sizeVetPtrLabel == 0)
    {
        correctPos = 0;
        return bucketPtr;
    }

    while(labelLessForward(bucketPtr->vetPtrLabel[pos], labelPtrAux, numRes))
    {
        if(checkDominanceSubSet(*bucketPtr->vetPtrLabel[pos], *labelPtrAux))
            return nullptr;

        if(pos == (bucketPtr->sizeVetPtrLabel - 1))
        {
            pos += 1;
            break;
        }

        pos += 1;
    }

    correctPos = pos;

    if(pos >= (bucketPtr->sizeVetPtrLabel - 1))
        return bucketPtr;

    while(labelEqual(bucketPtr->vetPtrLabel[pos], labelPtrAux, numRes))
    {
        auto resultAnd = (bucketPtr->vetPtrLabel[pos]->bitSetNg & labelPtrAux->bitSetNg);

        // Checks if label in bucketPtr dominate labelPtrAux
        if(resultAnd == bucketPtr->vetPtrLabel[pos]->bitSetNg)
        {
            correctPos = -1;
            return nullptr;
        }
        // Checks if labelPtrAux dominate label in bucketPtr
        else if(resultAnd == labelPtrAux->bitSetNg)
        {
            Label *labelI = bucketPtr->vetPtrLabel[pos];
            bucketPtr->removeElement(pos);

            if(rmFromHeap)
                labelHeap->deleteKey(labelI->posHeap);

            vetLabelPoolG[labelI->cust].delT(labelI);
        }
        else
            pos += 1;

        if(pos == bucketPtr->sizeVetPtrLabel)
            break;
    }

    if(pos >= (bucketPtr->sizeVetPtrLabel - 1))
        return bucketPtr;

    while(pos < bucketPtr->sizeVetPtrLabel)
    {
        if(labelLessForward(labelPtrAux, bucketPtr->vetPtrLabel[pos], numRes))
        {
            if(checkDominanceSubSet(*labelPtrAux, *bucketPtr->vetPtrLabel[pos]))
            {
                if(rmFromHeap)
                    labelHeap->deleteKey(bucketPtr->vetPtrLabel[pos]->posHeap);

                vetLabelPoolG[cust].delT(bucketPtr->vetPtrLabel[pos]);
                bucketPtr->removeElement(pos);
            }
            else
                pos += 1;
        }
        else
            pos += 1;
    }

    return bucketPtr;
}

void LabelingAlgorithmNS::changeTypeAlg(LabelingTypeAlg &labelingTypeAlg)
{

    if(labelingTypeAlg == AlgForward)
        labelingTypeAlg = AlgBackward;
    else if(labelingTypeAlg == AlgBackward)
        labelingTypeAlg = AlgForward;
}

HashSortRoute::HashSortRoute(SortRoute &sortRoute_) : sortRoute(sortRoute_)
{
    // https://cseweb.ucsd.edu/~kube/cls/100/Lectures/lec16/lec16-16.html
    // ELF Hash algorithm
    hash = 0;
    for(int i = 0; i < sortRoute.vetSortRoute.size(); ++i)
    { //         valHash * 16
        hash = (hash << 4) + sortRoute.vetRoute[i];
        uint64_t g = hash & 0xF0000000L;

        if(g != 0)
            hash ^= g >> 24;
        hash &= ~g;
    }
}


void LabelingAlgorithmNS::SortRoute::computeDistance(const EigenMatrixRowD &matDist)
{
    dist = 0.0;
    for(int i = 0; i < (vetRoute.size() - 1); ++i)
    {
        dist += matDist(vetRoute[i], vetRoute[i + 1]);
    }
}

bool LabelingAlgorithmNS::checkIfAllLabelsInHeapHaveA_Bucket(LabelHeap    &labelHeap,
                                                             LabelingData &lData)
{

    for(int i = 0; i < labelHeap.heapSize; ++i)
    {
        Label  *label = labelHeap.vet[i];
        Bucket *bucket = lData.getBucket(label);

        bool error = false;

        if(label->posBucket >= bucket->sizeVetPtrLabel)
        {
            error = true;
            std::cout << "pos >= size\n";
            std::cout << "pos: " << label->posBucket << "\n";
            std::cout << "size: " << bucket->sizeVetPtrLabel << "\n\n";
        }
        else
        {
            if(bucket->vetPtrLabel[label->posBucket] != label)
                error = true;
        }

        if(error)
        {
            std::cout << "Label was not find in bucket!\n";
            std::cout << *label << "\n\n";
            return false;
        }
    }

    return true;
}

bool dominanceInterBuckets(int           cust,
                           Label        *label,
                           LabelingData &lData,
                           LabelHeap    *labelHeap,
                           int           numRes,
                           int           dest,
                           int          &correctPos)
{
    if(cust == dest)
        return false;

    for(int i = 0; i <= label->i; ++i)
    {
        for(int j = 0; j <= label->j; ++j)
        {
            if(i == label->i && j == label->j)
                continue;

            Bucket &bucket = lData.vetMatBucketForward[label->cust].mat(i, j);
        }
    }
}

void LabelingAlgorithmNS::removeBatchFromBucket(const VectorI &idx, int cnt, Bucket *bucket)
{
    if (!bucket || cnt <= 0) return;
    const int n = bucket->sizeVetPtrLabel;
    if (n <= 0 || idx[0] >= n) return;

    assert(idx[0] >= 0 && "Index cannot be negative");
    int w = idx[0];
    int k = 0;
    for (int r = idx[0]; r < n; ++r)
    {
        if (r == idx[k])
        {
            assert((k == 0 || idx[k] > idx[k - 1]) && "idx must be strictly ascending and unique");
            if (bucket->vetPtrLabel[r])
            {
                Label *label = bucket->vetPtrLabel[r];
                label->active = false;
                vetLabelPoolG[label->cust].delT(label);
            }
            ++k;
            if (k == cnt)
            {
                // All target elements removed! Bulk copy remaining pointers and exit.
                ++r;
                const int remaining = n - r;
                if (remaining > 0)
                {
                    std::memmove(&bucket->vetPtrLabel[w],
                                 &bucket->vetPtrLabel[r],
                                 remaining * sizeof(bucket->vetPtrLabel[0]));
                    w += remaining;
                }
                break;
            }
            continue;
        }
        bucket->vetPtrLabel[w] = bucket->vetPtrLabel[r];
        bucket->vetPtrLabel[w]->posBucket = w;
        w += 1;
    }

           // Clear trailing pointers
    for (int t = w; t < n; ++t)
        bucket->vetPtrLabel[t] = nullptr;

    bucket->sizeVetPtrLabel = w;
}
