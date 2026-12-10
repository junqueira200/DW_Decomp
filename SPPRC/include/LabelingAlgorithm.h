/*  *****************************************************************
 *  *****************************************************************
 *  File:    LabelingAlgorithm.h
 *  Project: DW_Decomp
 *  Author:  Igor de Andrade Junqueira
 *  Date:    20/11/24
 *
 *  *****************************************************************
 *  *****************************************************************/

#ifndef DW_LABELINGALGORITHM_H
#define DW_LABELINGALGORITHM_H

#include "Aux.h"
#include "LabelingConstants.h"
#include <Eigen/Eigen>
#include <bitset>
#include <unordered_map>
#include "psimd.h"
#include <boost/array.hpp>
#include <boost/container/set.hpp>
#include <boost/unordered_set.hpp>
#include "Label.h"
#include "NgSet.h"
#include "SrCut.h"

namespace LabelingAlgorithmNS
{

inline Vector<FloatType> vetValueOfReducedCostsG;
inline int               G_numRecDominance = 2;

enum LabelingTypeAlg
{
    AlgForward,
    AlgBackward,
    AlgBidirectional
};

class Arc
{
  public:
    int       i, j;
    FloatType redCost;

    void set(int i_, int j_, FloatType redCost_)
    {
        i = i_;
        j = j_;
        redCost = redCost_;
    }
};

INLINE
bool operator<(const Arc &arc0, const Arc &arc1) { return arc0.redCost < arc1.redCost; }

class SortRoute
{
  public:
    Eigen::VectorXi vetRoute;
    Eigen::VectorXi vetSortRoute;
    FloatType       dist;

    void computeDistance(const EigenMatrixRowD &matDist);
};

class HashSortRoute
{
  public:
    SortRoute &sortRoute;
    uint64_t   hash;

    HashSortRoute(SortRoute &sortRoute_);
};

inline bool operator==(const HashSortRoute &sol0, const HashSortRoute &sol1)
{
    if(sol0.hash != sol1.hash)
        return false;

    if(sol0.sortRoute.vetSortRoute.size() != sol1.sortRoute.vetSortRoute.size())
        return false;

    for(int i = 0; i < sol0.sortRoute.vetSortRoute.size(); ++i)
    {
        if(sol0.sortRoute.vetSortRoute[i] != sol1.sortRoute.vetSortRoute[i])
            return false;
    }

    return true;
}

inline std::size_t hash_value(const HashSortRoute &solXHash) { return solXHash.hash; }

// Data of the reduced-cost arc fixing run (see VrpLabelingSubProb::fixArcsColuna).
struct ArcFixingData
{
    FloatType       gap = 0.0;                  // labels with rc + completion >= gap are pruned
    EigenMatrixRowD matArcMin;                  // (i,j): min over labels L at i of
                                                //   rc(L) + c̄(i,j) + matDp(j, Q - load(L) - d_j)
    FloatType       minRouteRc = InfFloatType;  // min reduced cost of a complete route (< gap)
};

// Route enumeration (bidirectionalAlgorithm with enumData != nullptr). A forward run on
// elementary paths (the caller passes ng-sets with every customer) that keeps every route
// with reduced cost <= gap:
//  - labels with rc + completion bound > gap are pruned (instead of >= 0);
//  - dominance only between labels with the same last customer and the same set of
//    visited customers: the one with the lower distance (Label::cost) is kept. A route of
//    the other label has a cheaper twin that covers the same customers, so it is never
//    needed in a set-partitioning solution (Baldacci et al. 2008). Also at the
//    destination: one route per set of customers;
//  - stops when more than maxLabels labels (customers) or maxRoutes routes are kept.
// The reduced costs must come from converged duals: gap = UB - zLP (see c_api.h).
// Bidirectional enumeration (EnumBidirectionalG, VrpLabelingSubProb::mergeEnumeration): a
// forward and a backward run of this kind up to Q/2, then the halves are joined.
inline bool EnumBidirectionalG = true;
struct RouteEnumData
{
    FloatType gap       = 0.0;
    int       maxRoutes = 0;
    int64_t   maxLabels = 0;
    // false: complete routes at the destination are dropped (backward run of the
    // bidirectional enumeration: the forward run finds those routes)
    bool      keepRoutes = true;

    // Filled by the run
    int64_t   numLabels     = 0;       // labels kept at customers
    int       numRoutes     = 0;       // distinct routes at the destination
    bool      tooManyLabels = false;
    bool      tooManyRoutes = false;

    struct Key
    {
        std::bitset<NumMaxCust> visited;
        int                     cust;
        bool operator==(const Key &o) const { return cust == o.cust && visited == o.visited; }
    };
    struct KeyHash
    {
        size_t operator()(const Key &k) const
        {
            return std::hash<std::bitset<NumMaxCust>>()(k.visited) ^
                   (size_t(k.cust) * 0x9E3779B97F4A7C15ULL);
        }
    };
    // Cheapest label seen for (cust, visited). label/index identify it while it is alive
    // (the label pool reuses memory; index is unique within a run).
    struct Entry
    {
        FloatType cost;
        Label    *label;
        int64_t   index;
    };
    std::unordered_map<Key, Entry, KeyHash> best;

    void reset()
    {
        numLabels = 0;
        numRoutes = 0;
        tooManyLabels = false;
        tooManyRoutes = false;
        best.clear();
    }
};

typedef Vector<std::unique_ptr<LabelingAlgorithmNS::SortRoute>>       VetSortRoute;
typedef boost::unordered_multiset<LabelingAlgorithmNS::HashSortRoute> MultsetSortRoute;


bool bidirectionalAlgorithm(int                        	numRes,
                            int                        	numCust,
                            const Vet3D_ResCost       	&vetMatResCostForwardConst,
                            const Vet3D_ResCost       	&vetMatResCostBackward,
                            const MatBoundRes         	&vetVetBound,
                            int                        	dest,
                            const NgSet               	&ngSet,
                            LabelingData              	&lData,
                            int                       	&numSol,
                            int                        	NumMaxLabePerBucket,
                            bool                       	dominaceCheck,
                            FloatType                 	&maxDist,
                            Eigen::VectorX<FloatType> 	&vetRedCost,
                            bool                       	exact,
                            LabelingTypeAlg            	labelingTypeAlg,
                            bool                       	arc,
                            EigenMatrixRowD       		*ptrMatDp,
                            double                     	percentage,
                            int*					   	vetSol,
                            int					   		&sizeVetSol,
                            int							capacity_Q,
                            int                         capacityGcd = 1,
                            bool                       *complete    	= nullptr,
                            ArcFixingData              *fixing      	= nullptr,
                            bool                        heurUseNg   	= true,
                            bool					    resetLabelPool 	= true,
                            FloatType                   maxExtendLoad   = InfFloatType,
                            int                         maxSol          = NumMaxSolSubProb,
                            RouteEnumData              *enumData        = nullptr);

inline __attribute__((always_inline)) bool checkDominanceSubSet(const Label &l0, const Label &l1)
{
    return (l0.bitSetNg & l1.bitSetNg) == l0.bitSetNg;
}

std::pair<bool, bool> checkCompleteDominancePair(const Label &l0, const Label &l1, int numResources);


// first index i with vet[i]->vetResources[0] >= value
INLINE
int lowerBoundIdx(FloatType value, const Bucket* bucket)
{
    int lo = 0, hi = bucket->sizeVetPtrLabel;
    while (lo < hi)
    {
        int mid = lo + (hi - lo) / 2;
        if(bucket->vetPtrLabel[mid]->vetResources[0] < value)
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo;
}

// first index i with vet[i]->vetResources[0] > value
INLINE
int upperBoundIdx(FloatType value, const Bucket* bucket)
{
    int lo = 0, hi = bucket->sizeVetPtrLabel;
    while (lo < hi)
    {
        int mid = lo + (hi - lo) / 2;
        if(!(value < bucket->vetPtrLabel[mid]->vetResources[0]))
            lo = mid + 1;
        else
            hi = mid;
    }
    return lo;
}


    void removeBatchFromBucket(const VectorI& idx, int cnt, Bucket* bucket);

INLINE
void removeFromBucket(int i, Bucket* bucket)
{
    Label* labelPtr = bucket->vetPtrLabel[i];
    labelPtr->active = false;

    for(int t=i; t < (bucket->sizeVetPtrLabel-1); ++t)
        bucket->vetPtrLabel[t] = bucket->vetPtrLabel[t+1];

    bucket->vetPtrLabel[bucket->sizeVetPtrLabel-1] = nullptr;
    bucket->sizeVetPtrLabel -= 1;
}

// Rank-1 cuts: penalties that l0 may still pay and l1 not. SR cuts: counter 1 in l0, 0 in
// l1. General cuts: counter of l0 > counter of l1 (with the same future visits l0 reaches d
// at most once more than l1). l0 can only dominate l1 if cost(l0) + extra <= cost(l1).
//
// Both parts visit only the cuts that pay (set bits of a mask, lowest first, so the sum is in
// the same order as a plain loop over the cuts) and read the dense penalty arrays.
//  - SR: the bitset is read as 64-bit words (bit s = bit s%64 of word s/64, the layout of
//    libc++ and libstdc++); only the words that hold active cuts are scanned.
//  - General: 32 counters per step with psimd: unsigned byte compare c0 > c1 (cmpgt_u8x32) and
//    movemask, so bit j of the mask is counter base + j (AVX2: one 256-bit compare; NEON: two
//    128-bit cmhi).
static_assert(sizeof(std::bitset<MaxActiveCuts>) == MaxActiveCuts / 8 && MaxActiveCuts % 64 == 0,
              "rank1Extra reads the SR bitset as 64-bit words");
static_assert(MaxActiveCuts45 % 32 == 0, "rank1Extra compares 32 counters at a time");

INLINE
FloatType rank1Extra(const Label &l0, const Label &l1, const LabelingData &lData)
{
    FloatType extra = 0.0;
    const int nSr = lData.sizeVetRank1Cut;
    if(nSr > 0)
    {
        constexpr int NumWords = MaxActiveCuts / 64;
        uint64_t w0[NumWords], w1[NumWords];
        std::memcpy(w0, &l0.rank1State, sizeof(w0));
        std::memcpy(w1, &l1.rank1State, sizeof(w1));
        const int nWords = (nSr + 63) >> 6;
        for(int w = 0; w < nWords; ++w)
        {
            uint64_t diff = w0[w] & ~w1[w];
            while(diff)
            {
                extra += lData.rank1Penalty[(w << 6) + std::countr_zero(diff)];
                diff &= diff - 1;
            }
        }
    }

    const int n45 = lData.sizeVetRank1Cut45;
    if(n45 > 0)
    {
        for(int base = 0; base < n45; base += 32)
        {
            uint32_t mask = psimd_movemask_u8x32(psimd_cmpgt_u8x32(
                psimd_loadu_u8x32(l0.rank1Counter.data() + base),
                psimd_loadu_u8x32(l1.rank1Counter.data() + base)));
            while(mask)
            {
                extra += lData.rank1Penalty45[base + std::countr_zero(mask)];
                mask &= mask - 1;
            }
        }
    }
    return extra;
}

INLINE
bool checkCompleteDominance(const Label &l0, const Label &l1, int numResources, LabelingData& lData)
{
    if(l0.cust != l1.cust)
    {
        std::cout << "ERROR, lo.cust(" << l0.cust << ") != l1.cust(" << l1.cust << ")\n\n";
        PRINT_DEBUG("", "");
        throw "ERROR";
    }

    const FloatType extra = rank1Extra(l0, l1, lData);

    if(l0.typeLabel == Forward) [[likely]]
    {
        if(doubleGreater(l0.vetResources[0]+extra, l1.vetResources[0], FloatEp) ||
           doubleGreater(l0.vetResources[1], l1.vetResources[1], FloatEp))
            return false;

        for(int r=2; r < numResources; ++r)
        {
            if(doubleGreater(l0.vetResources[r], l1.vetResources[r], FloatEp))
                return false;
        }

    }
    else
    {
        if(doubleGreater(l0.vetResources[0], l1.vetResources[0], FloatEp) ||
           doubleLess(l0.vetResources[1], l1.vetResources[1], FloatEp))
            return false;

        for(int r=2; r < numResources; ++r)
        {
            if(doubleLess(l0.vetResources[r], l1.vetResources[r], FloatEp))
                return false;
        }
    }

    return checkDominanceSubSet(l0, l1);

}


// Resource-only dominance (ng-sets ignored), forward labels: l0 <= l1 in every resource.
// Used by the heuristic stages with HeurStage::useNg = false.
INLINE
bool checkResourceDominance(const Label &l0, const Label &l1, int numResources, LabelingData& lData)
{
    const FloatType extra = rank1Extra(l0, l1, lData);

    // the penalty is a cost: only on resource 0
    if(doubleGreater(l0.vetResources[0] + extra, l1.vetResources[0], FloatEp))
        return false;

    for(int r = 1; r < numResources; ++r)
    {
        if(doubleGreater(l0.vetResources[r], l1.vetResources[r], FloatEp))
            return false;
    }

    return true;
}

typedef Eigen::Array<FloatType, 1, NumMaxResources> VetBackwardMask;

bool extendLabelForward(Label*         		label,
                        Label*              newLabel,
                        const Vet3D_ResCost &vetMatResCost,
                        const MatBoundRes   &vetVetBound,
                        int                  custI,
                        int                  t,
                        const NgSet         &ngSet,
                        int                  numResources,
                        LabelingData		&lData);

bool extendLabelBackward(Label*		            label,
                         Label*                 newLabel,
                         const Vet3D_ResCost   &vetMatResCost,
                         const MatBoundRes     &vetVetBound,
                         int                    custI,
                         int                    t,
                         const NgSet           &ngSet,
                         int                    numResources,
                         const VetBackwardMask &vetBackwardMask);

inline __attribute__((always_inline)) void
applyLabelMask(Label *label, int numResorces, const VetBackwardMask &vetBackwardMask)
{
    for(int i = 0; i < numResorces; ++i)
        label->vetResources[i] *= vetBackwardMask[i];
}

void startBackwardLabel(Label             *labelPtr,
                        VetBackwardMask   &vetBackwardMask,
                        const MatBoundRes &vetVetBound,
                        int                numResources,
                        int                dest,
                        double             labelStart,
                        int                i,
                        LabelingData      &lData);

Bucket *dominanceIntraBucketForward(int           cust,
                                    Label        *label,
                                    LabelingData &lData,
                                    LabelHeap    &labelHeap,
                                    int           numRes,
                                    int           dest,
                                    int          &correctPos);

Bucket *dominanceIntraBucketBackward(int           cust,
                                     Label        *label,
                                     LabelingData &lData,
                                     LabelHeap    &labelHeap,
                                     int           numRes,
                                     int           dest,
                                     int          &correctPos);

Bucket *dominanceIntraBucketSlow(int           cust,
                                 Label        *label,
                                 LabelingData &lData,
                                 LabelHeap    *labelHeap,
                                 int           numRes,
                                 int           dest,
                                 int          &correctPos,
                                 bool          useNg = true);

Bucket *dominanceIntraBucketFast0(int           cust,
                                  Label        *label,
                                  LabelingData &lData,
                                  LabelHeap    *labelHeap,
                                  int           numRes,
                                  int           dest,
                                  int          &correctPos);

Bucket *dominanceIntraBucketFast1(int           cust,
                                  Label        *label,
                                  LabelingData &lData,
                                  LabelHeap    *labelHeap,
                                  int           numRes,
                                  int           dest,
                                  int          &correctPos);

bool dominanceInterBuckets(int           cust,
                           Label        *label,
                           LabelingData &lData,
                           LabelHeap    *labelHeap,
                           int           numRes,
                           int           dest,
                           int          &correctPos);

void changeTypeAlg(LabelingTypeAlg &labelingTypeAlg);

void        startGlobalMemory(const Vector<VectorI> &vetRoutes);
void        addToVetRoutesG(const VectorI &route);
void        cleanVetRouteG();
std::string printRoute(Label *label);
void        invertRoutes(Vector<VectorI> &vetRoutes);

bool checkIfAllLabelsInHeapHaveA_Bucket(LabelHeap &labelHeap, LabelingData &lData);

void selectXArcs(const Vet3D_ResCost &vetMatResCostForwardConst,
                 Vet3D_ResCost       &vetMatResCostForward,
                 double               percentage,
                 int                  numCust);
} // namespace LabelingAlgorithmNS
#endif // DW_LABELINGALGORITHM_H
