#ifndef LABELINGCONSTANTS_H
#define LABELINGCONSTANTS_H

#include "safe_3D_matrix.h"
#include <Eigen/Core>
#include <cfenv>
#include <iostream>
#include <vector>

typedef double FloatType;

#define HEAP_KEY vetResources[0]
#define KEY_TYPE FloatType
#define KEY_EXTREME -std::numeric_limits<KEY_TYPE>::max()

constexpr bool MinHeap = true;

#define INLINE inline __attribute__((always_inline))

namespace LabelingAlgorithmNS
{
inline FloatType minDistG = std::numeric_limits<FloatType>::max();
inline FloatType maxDistG = std::numeric_limits<FloatType>::min();
inline bool      exactLabelingG = false;
inline bool      PrintG = false;
// Prints per-call information of the pricing (number of iterations, routes, ...)
inline bool      PrintIterInfoG = false;
// Adaptive reduced-cost buckets (resource 0). The vetNumSteps[0] buckets were a fixed range
// [-1000, 1500): when the duals are large (e.g. a master still on artificial variables) the
// label reduced costs are far outside it and almost every label falls into one bucket
// (M-n121-k7: route reduced costs ~ -93000, 75% of the time in the intra-bucket dominance).
// Every RcBucketEvery pricing calls (resolveSubProbColuna), with a sample of the reduced costs
// of the labels put into buckets since the last update (LabelingData::adaptRcBuckets):
//  - more than RcOutsideFrac of the sample outside the default range: the range is set to the
//    5th..95th percentile of the sample;
//  - else the default range is used (the percentile grid made every pricing call 30-70%
//    slower on E-n76-k8 / E-n101-k8, where the default range fits).
// env SPPRC_ADAPTIVE_RC = 0 / 1 overrides it, SPPRC_RC_PRINT = 1 prints every change.
inline bool      AdaptiveRcBucketsG = true;
inline bool      PrintRcBucketsG    = false;
constexpr int    RcBucketEvery      = 10;
constexpr int    RcSampleMax        = 8192;   // sample size (halved with a doubled stride when full)
constexpr int    RcSampleMin        = 200;    // fewer values: keep the current range
constexpr double RcOutsideFrac      = 0.5;
// Rank-1 cuts: the NgHotCustomersG customers in S of the most loaded cuts go into every
// ng-set, each replacing the farthest non-hot customer, so |N(i)| stays NgSetSize
// (setRank1Cuts, before each pricing call). 0 = off. C API: setNgHotCustomers(k).
inline int       NgHotCustomersG = 0;   // 4 until 2026-12-04 (no gain with ng-set size 4)
// 0: global top-k customers in every ng-set; 1: per customer i, the k customers sharing the
// most cuts with i; 2: each of the top-k hot customers h goes into N(j) for j in its base
// ng-set N(h); 3: clique, each hot customer gets the other k-1 hot customers in its N(h)
// (C API: setNgHotMode).
inline int       NgHotModeG      = 0;
// true: each added customer replaces the farthest one of N(i) (|N(i)| fixed); false: only
// added, N(i) grows (C API: setNgHotSwap).
inline bool      NgHotSwapG      = true;
// ng-sets from the arc reduced costs of each pricing call (solveSpprc): 0 = off (distance
// ng-sets), 1: N(j) = NgSetSizeG customers i with the smallest rc(j,i), 2: smallest
// rc(j,i) + rc(i,j). C API: setNgRcMode.
inline int       NgRcModeG       = 0;
// Dynamic ng-sets (Roberti & Mingozzi): addNgMembers never makes an ng-set larger than this.
// C API: setNgMaxSize.
inline int       NgMaxSizeG      = 8;
// true: addNgMembers on a full ng-set replaces its farthest original member (size fixed).
// C API: setNgAugSwap.
inline bool      NgAugSwapG      = false;
inline bool      PrintNgHotG     = true;   // prints the customers when they change
// The hot customers change at most once every NgHotMinItersG pricing calls (CG iterations).
inline int       NgHotMinItersG  = 10;

constexpr int       NumMaxResources 	= 2;
constexpr int       NumMaxRoute 		= 100;
constexpr int       NumMaxCust 			= 128; // 100; 128 uses the same 2 words of bitset<>
constexpr int       MaxActiveCuts 		= 256;
// General rank-1 cuts (|S| = 3..5, multipliers a / d, Rank1Cut::vetA / d; in practice
// |S| = 4, 5): own numbering and arrays (LabelingData::vetRank1Cut45) and one counter byte
// per cut in the label (Label::rank1Counter). The SR cuts (|S| = 3, 1/2) keep the bitset.
constexpr int       MaxActiveCuts45 	= 64;
// Largest denominator d of a general cut: the counter (0 .. d-1) is one byte (Label::rank1Counter).
constexpr int       MaxRank1D 			= 255;
constexpr int       NgSetSize 			= 4;   // 8 until 2026-12-04 (size 4: E-n101-k8 tree 247 s vs 494 s)
constexpr int       NumBuckets 			= 10;
constexpr int       vetPtrLabelSize 	= 10;
constexpr bool      NullFlush 			= false;
constexpr bool      Print 				= false;
constexpr int       numMaxLabelG 		= 40;
constexpr bool      DominaIterBuckets 	= false;
constexpr FloatType FloatEp 			= 1E-6;
constexpr bool      TrackingRoutes 		= false;
constexpr bool      SortLabels 			= false;
// (ClosedBucketWindow removed 2026-11-15: the closed buckets are now scanned in all
// lower buckets, with the best reduced cost per row (vetMatClosedCBest) to stop early.)
// TEMP test: false = extended labels are not kept in closed buckets and never checked.
constexpr bool      UseClosedBuckets 	= true;
// ng-set size used when the ng-sets are built (setVrpLabelingSubProb). C API: setNgSetSize.
inline int          NgSetSizeG          = NgSetSize;

// NOT USED since 2026-11-17 (removed from funcStop: the heuristic now stops only at
// HeurMaxSolSubProb columns). Kept for reference.
// Early stop of the heuristic labeling (exact labeling never stops early).
// Each rule {minIt, minCols}: stop when at least minIt labels were processed and
// at least minCols columns were found.
struct HeurStopRule
{
    int minIt;
    int minCols;
};

constexpr HeurStopRule HeurStopRules[] = {
    {500, 20},
    {1000, 15},
    {10000, 10},
    {100000, 5},
    {1000000, 1},
};

// Heuristic labeling only: each customer keeps only its HeurNumBestArcs outgoing
// arcs (to other customers) with the lowest reduced cost. Arcs to the destination
// and arcs out of the depot are always kept. 0 = use the full graph.
// (see also HeurStages below)
constexpr int HeurNumBestArcs = 10;

// Heuristic pricing cascade: the stages run in this order until one of them finds
// columns with negative reduced cost. Exact pricing runs only if all stages fail.
//  - reducedGraph:    true  = graph with only the HeurNumBestArcs best arcs per customer
//                     false = full graph
//  - labelsPerBucket: maximum number of labels kept per bucket (NumMaxLabePerBucket)
//  - useNg:           true  = full dominance test (ng-sets included), as in the exact
//                             labeling
//                     false = dominance ignores the ng-sets (reduced cost and load only):
//                             more labels are pruned and each test is cheaper; routes stay
//                             ng-feasible (the ng-set is still checked on extension)
struct HeurStage
{
    bool reducedGraph;
    int  labelsPerBucket;
    bool useNg;
};

constexpr HeurStage HeurStages[] = {
    {true,  2, false},  // reduced graph, cheap, no ng in dominance
    {true,  4, false},  // reduced graph, more labels, no ng in dominance
    {true,  4, true},   // reduced graph, full dominance: catches what the stages above miss
    // {false, 4, true},   // full graph: catches what the reduced graph misses (off)
};

// Exact labeling: stop as soon as at least ExactStopMinCols columns with negative
// reduced cost were found. The search is then incomplete, so its best reduced cost is
// not a valid dual bound (the caller is told through `complete`).
// 0 = never stop early (always explore everything, as before).
constexpr int ExactStopMinCols = 0;

// Exact pricing with bidirectional labeling: forward run and backward run (forward
// labeling on the transposed graph) both stop at BidirSplitFraction * Q, then
// mergeBidirectional() joins them. Exact (same best route as the forward-only
// labeling on all recorded inputs), but OFF: each half costs 70-90% of a full run, so
// it is slower than ExactDestKeepAll (E-n76-k7 4-min tree, 2026-11-16: bound 672.85
// vs 672.92, 47 vs 53 nodes). false = forward-only exact labeling up to Q.
constexpr bool BidirExactBackwardRun = true;
// Split load of the bidirectional labeling, as a fraction of the capacity: labels
// above it are kept (for the merge) but not extended.
constexpr double BidirSplitFraction = 0.5;
// Debug (with BidirExactBackwardRun): both runs go up to Q, no merge; prints one
// "BIDIR check" line per exact call comparing their best routes.
constexpr bool BidirBackwardFullCheck = false;

// Exact (forward-only) labeling keeps every negative route at the destination (no
// dominance there), so up to NumMaxSolSubProb routes go back per exact call.
constexpr bool ExactDestKeepAll = true;
// Set by bidirectionalAlgorithm on each call (exact ? ExactDestKeepAll : HeurDestKeepAllG).
inline bool destNoDominanceG = false;

// Heuristic labeling, the same as ExactDestKeepAll (2026-12-14): no dominance among the
// complete routes at the destination. With dominance there, a route was removed by any
// route with a lower (or equal) reduced cost and load, whatever customers it visits, so
// only the Pareto front (rc, load) came back: few columns. Env SPPRC_HEUR_KEEPALL=0: off.
inline bool HeurDestKeepAllG = true;
// With HeurDestKeepAllG the destination fills fast, so the stop rule of the heuristic
// (destination holds HeurMaxSolSubProb routes) would return the first routes found, not
// the best ones. It stops instead at HeurStopDestRoutesG routes at the destination;
// 0 = never (each stage runs to the end). Env SPPRC_HEUR_STOP.
inline int HeurStopDestRoutesG = 0;
// Similarity filter of the heuristic output: the routes at the destination are taken by
// reduced cost (best first) and a route is skipped if it shares at least
// HeurMaxSimilarityG * max(|A|, |B|) customers with a route already taken (near-duplicate),
// until HeurMaxSolSubProb routes. > 1 = off. Env SPPRC_HEUR_SIM.
inline double HeurMaxSimilarityG = 0.8;
// Statistics of the filter: routes at the destination seen, routes skipped.
inline int64_t heurFilterSeenG = 0, heurFilterSkippedG = 0;

// Exact pricing: prune labels with the completion bound (matDp). false = no completion
// bound in the exact labeling (forward and backward runs); test only.
constexpr bool ExactUseCompletionBound = true;

// Completion bound in the heuristic labeling (it only has to find some negative
// columns, so an invalid prune is allowed: exact pricing catches what it misses).
//   0 = none;
//   1 = computed on every heuristic call, on the graph the stage searches (reduced
//       graph or full graph): a valid bound for that graph;
//   2 = the bound of the last exact call (or arc fixing run), reused as it is: free,
//       but computed from older duals.
// 2026-11-16: mode 1 made the heuristic ~3x slower (the bound costs more than a call);
// mode 2: heuristic -35% on the E-n76-k7 4-min tree (19.4 vs 30.0 s), 55 vs 52 nodes,
// bound 673.17 vs 672.86.
constexpr int HeurCompletionBound = 2;

constexpr double MaxFloatType = std::numeric_limits<FloatType>::max();
constexpr double MinFloatType = std::numeric_limits<FloatType>::min();
constexpr double InfFloatType = std::numeric_limits<FloatType>::infinity();

constexpr double InfDouble    = std::numeric_limits<double>::infinity();

constexpr int MaxInt = std::numeric_limits<int>::max();
constexpr int MinInt = std::numeric_limits<int>::min();
constexpr int InfInt = std::numeric_limits<int>::infinity();

constexpr int64_t MaxInt64 = std::numeric_limits<int64_t>::max();
constexpr int64_t MinInt64 = std::numeric_limits<int64_t>::min();
constexpr int64_t InfInt64 = std::numeric_limits<int64_t>::infinity();

struct Bound
{
    FloatType lowerBound = -std::numeric_limits<FloatType>::infinity();
    FloatType upperBound = std::numeric_limits<FloatType>::infinity();
};

/// Access (i,j,r) where (i,j) is an arc and r a resource
typedef Vector3D<FloatType, false> Vet3D_ResCost;
/// Access (i,r) where i is a customer and r a resource
typedef Eigen::Matrix<Bound, -1, -1, Eigen::RowMajor> MatBoundRes;
typedef Eigen::Array<FloatType, 1, NumMaxResources>   ArrayResources;
std::ostream &operator<<(std::ostream &out, const Bound &bound);

} // namespace LabelingAlgorithmNS
#endif // LABELINGCONSTANTS_H
