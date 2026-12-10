#ifndef LABEL_H
#define LABEL_H

#include "Aux.h"
#include "Grafo.h"
#include "LabelingConstants.h"
#include "NgSet.h"
#include "safe_matrix.h"
#include "safe_vector.h"
#include <Eigen/Eigen>
#include <array>
#include <bit>
#include <bitset>
#include <cstring>
#include <boost/array.hpp>
#include "SrCut.h"

namespace LabelingAlgorithmNS
{

constexpr double TolObjSubProb = 1E-3;
// TODO Retornar para 25!
// Most routes returned by one pricing call (size of the output buffers; limit of the
// exact labeling). 50 until 2026-11-16; 25 before.
constexpr int    NumMaxSolSubProb = 100;
// Limit of the heuristic labeling: it stops once it has this many routes and returns
// at most this many (100 for the heuristic too was slower: E-n76/E-n101 roots +10-12%).
constexpr int    HeurMaxSolSubProb = 50;
static_assert(HeurMaxSolSubProb <= NumMaxSolSubProb);

/// Stores the start indexes for the reduced cost and demand
typedef Eigen::Array<int, 1, 2> IndexStart;
/// Stores the end indexes for the reduced cost and demand
typedef Eigen::Array<int, 1, 2> IndexEnd;

struct Index
{
    IndexStart start;
    IndexEnd   end;
};

enum TypeLabel
{
    Forward,
    Backward
};

/// Label must be a FLAT data structure
struct Label
{
  public:
    std::bitset<NumMaxCust>                bitSetNg;
    std::array<FloatType, NumMaxResources> vetResources;
    // Route enumeration only (LabelingData::trackCost): distance (real cost) of the path.
    FloatType                              cost = 0.0;
    std::bitset<MaxActiveCuts> 			   rank1State;
    // General rank-1 cuts (LabelingData::vetRank1Cut45): counter of cut k in 0 .. d-1
    // (sum of the numerators since the last penalty / memory reset). Only the first
    // sizeVetRank1Cut45 entries are meaningful (written by every extension).
    std::array<uint8_t, MaxActiveCuts45>   rank1Counter;
    Label*								   ptrLabel = nullptr;
    int64_t                                index 	= -1;
    // Order of label's creation
    int posBucket = -1;
    // Position of the label from vetPtrLabel in Bucket class
    int posHeap = -1;
    int cust = -1;
    // Second dimension for MatBucket
    int j = -1;
    // First dimension for MatBucket
    int       i = -1;
    TypeLabel typeLabel = Forward;
    bool      active = false;

    Label() = default;
};

INLINE
void setVetResources0(Label &label)
{
    memset(&label.vetResources[0], 0, sizeof(FloatType) * NumMaxResources);
}

class LabelCmp
{
  public:
    INLINE
    bool operator()(Label *l0, Label *l1) const
    {
        return (l0->index < l1->index);
    }

    INLINE
    bool isGreater(Label *l0, Label *l1) const
    {
        if(MinHeap)
            return l0->HEAP_KEY > l1->HEAP_KEY;
        else
            return l0->HEAP_KEY < l1->HEAP_KEY;
    }
};

class LabelHeap
{
  public:
    Vector<Label *> vet;
    int             heapSize = 0;

    explicit LabelHeap(int tam) { vet = Vector<Label *>(tam, nullptr); }
    INLINE int  parent(int i) { return (i - 1) / 2; }
    INLINE int  left(int i) { return (2 * i + 1); }
    INLINE int  right(int i) { return (2 * i + 2); }
    INLINE bool empty() { return heapSize == 0; }

    void                 heapify(int i);
    [[nodiscard]] Label *extractTop();
    void                 decreaseKey(int i, KEY_TYPE val);
    [[nodiscard]] Label *getTop() { return vet[0]; }
    void                 deleteKey(int i);
    void                 insertKey(Label *label);
};

std::ostream &operator<<(std::ostream &out, Label &label);

struct Bucket
{
  public:
    Eigen::VectorX<Label *> vetPtrLabel;
    int                     sizeVetPtrLabel = 0;

    Bucket() { vetPtrLabel.resize(vetPtrLabelSize); }
    void flush()
    {
        if(NullFlush)
        {
            for(int i = 0; i < vetPtrLabel.size(); ++i)
                vetPtrLabel[i] = nullptr;
        }

        sizeVetPtrLabel = 0;
    }

    void        addLabel(Label *labelPtr);
    std::string print(int numResorces);
    void        removeElement(int i);
    void        addElement(int pos, Label *labelPtr);
};

class Step
{
  public:
    FloatType start;
    FloatType end;
    FloatType stepSize;
};

class MatBucket
{
  public:
    Eigen::Matrix<Bucket, -1, -1, Eigen::RowMajor> mat;
    MatBucket() = default;
};

class LabelingData
{
  public:
    /// Access first the customer and after (i,j), where i is the component of the first
    /// resource and j
    ///     the component of the second one.
    Eigen::VectorX<MatBucket> vetMatBucketForward;
    Eigen::VectorX<MatBucket> vetMatBucketBackward;

    /// Forward labels that were already extended, stored in the same (cust, i, j)
    /// bucket they were extended from and sorted by reduced cost. Used only to
    /// discard new labels: these labels have children, so they are never removed.
    Eigen::VectorX<MatBucket> vetMatBucketForwardClosed;

    /// Best (lowest) reduced cost of the closed labels, per customer: entry (i, j) is the
    /// minimum over the closed buckets (i, 0..j), i.e. the same reduced-cost row up to
    /// load bucket j (as c_best in the bucket graph, Sadykov et al. 2021). Used to stop
    /// scanning a row of closed buckets as soon as none of them can dominate a label.
    Eigen::VectorX<Eigen::Matrix<FloatType, -1, -1, Eigen::RowMajor>> vetMatClosedCBest;

  public:
    /// Access first the resorce
    Vector<Matrix<Bound, false>> vetMatBound;

    /// Each cell has 2 index for start and end. The index are valid for every
    ///  label(forward) make a merge in vetMatBucketBackward
    Eigen::MatrixX<Index> matForwardRange;

    /// Each cell has 2 index for start and end. The index are valid for every
    ///  label(backward) make a merge in vetMatBucketForward
    Eigen::MatrixX<Index> matBackwardRange;

    Eigen::Vector<Step, 2> vetStepSize;

    Eigen::Vector<int, 2> vetNumSteps;

    /// Given a bucket index (i, j)
    EigenMatrixRowI matBucketIndex;

    int numMainResources;

    /// Have a copy of the deposit
    int numCust;
    int numMaxSteps;

    // reverse index, for Rank 1 cuts
    Vector<Vector<int>> rank1CutsOfCust;   // cutsOfCust[j] = active cuts with j ∈ S
    VectorI 			sizeRank1CutsOfCust;


    // Active Rank 1 cuts
    Vector<Rank1Cut> vetRank1Cut;
    int sizeVetRank1Cut  = 0;

    // Limited memory: rank1KeepArc[i * numCust + j] bit c = 1 if arc (i, j) is in the memory
    // of cut c. A label extended along (i, j) keeps only those counters; the others are
    // forgotten (filled by updateRank1CutsData).
    // rank1Transposed: this data runs on the transposed graph (backward run: forward labeling
    // from the depot copy n), so the mask of arc (i, j) is the memory of the route arc (j, i).
    Vector<std::bitset<MaxActiveCuts>> rank1KeepArc;
    bool rank1Transposed = false;
    [[nodiscard]] const std::bitset<MaxActiveCuts> &keepArc(int i, int j) const
    {
        return rank1KeepArc[i * numCust + j];
    }

    // General rank-1 cuts (multipliers vetA / d; |S| = 3..5, not the SR cut), numbered
    // 0 .. sizeVetRank1Cut45-1 apart from the SR cuts above. Same reverse index and memory
    // masks, plus the numerator of each customer, so the extension to t reads a_t without
    // searching vetS:
    //   rank1CutsOfCust45[t][k] = cut, rank1MultOfCust45[t][k] = a_t in that cut,
    //   k < sizeRank1CutsOfCust45[t].
    // Filled by updateRank1CutsData. The label keeps one counter per cut (rank1Counter).
    Vector<Rank1Cut> vetRank1Cut45;
    int sizeVetRank1Cut45 = 0;
    Vector<VectorI>  rank1CutsOfCust45;
    Vector<VectorI>  rank1MultOfCust45;
    VectorI          sizeRank1CutsOfCust45;
    Vector<std::bitset<MaxActiveCuts45>> rank1KeepArc45;
    [[nodiscard]] const std::bitset<MaxActiveCuts45> &keepArc45(int i, int j) const
    {
        return rank1KeepArc45[i * numCust + j];
    }

    // Dense copies of vetRank1Cut[c].penalty / vetRank1Cut45[k].penalty for the dominance
    // test (rank1Extra): the loop reads only the cuts with a set bit, indexed directly, without
    // striding over the Rank1Cut structs. Entries past the active cuts are 0, so a stale bit
    // adds nothing. Filled by updateRank1CutsData.
    alignas(64) std::array<double, MaxActiveCuts>   rank1Penalty{};
    alignas(64) std::array<double, MaxActiveCuts45> rank1Penalty45{};

    // Route enumeration (bidirectionalAlgorithm with RouteEnumData): the extension also
    // sums the distance of the path in Label::cost (matDist; the destination = node 0).
    bool trackCost = false;

    GraphNS::Graph<int> graphBucket;

    ArrayResources vetMaxResources;

    EigenMatrixRowD matDist;

    LabelingData(const Eigen::Vector<Step, 2> &vetStepSize_,
                 int                           numMainResources_,
                 int                           numCust_,
                 const ArrayResources         &vetMaxResources_);
    LabelingData() = default;

    void   flushLabel();
    int    getIndex(int resource, FloatType val);

    // Adaptive reduced-cost buckets (AdaptiveRcBucketsG): sample of the reduced costs passed
    // to getIndex(0, .) since the last update. When the sample is full, every other value is
    // dropped and the stride doubles, so it covers the whole period.
    std::vector<FloatType> rcSample;
    int                    rcSampleStride = 1;
    int                    rcSampleTick   = 0;
    Step                   rcDefaultStep;   // range given to the constructor (resource 0)
    // vetMatBound, matForwardRange and matBackwardRange from vetStepSize (constructor and
    // adaptRcBuckets)
    void buildBucketBounds();
    // More than RcOutsideFrac of rcSample outside the default range: spreads the
    // vetNumSteps[0] reduced-cost buckets over the 5th..95th percentile of rcSample; else
    // back to the default range. Clears rcSample. Only between labeling calls (the buckets
    // are flushed at the start of each call). Returns true if the range changed.
    bool adaptRcBuckets();
    void   removeLabel(Label *label);
    Label *getBestLabel(int cust);

    INLINE
    int getIndexGraphBucket(int i, int j) { return i * vetNumSteps[1] + j; }

    INLINE
    Bucket *getBucket(Label *label)
    {

        if(label->typeLabel == Forward)
            return &vetMatBucketForward[label->cust].mat(label->i, label->j);
        else
            return &vetMatBucketBackward[label->cust].mat(label->i, label->j);
    }

    // std::set<Label*, LabelCmp> &setLabel
    void dominanceInterBuckets(LabelHeap                 &labelHeap,
                               int                        numRes,
                               int                        localNumMaxLabel,
                               Eigen::VectorX<MatBucket> &vetMatBucket,
                               TypeLabel                  typeLabel);

    void setupGraphBucket();

    INLINE
    void whiteLabelIndex(Label *label)
    {
        label->i = getIndex(0, label->vetResources[0]);
        label->j = getIndex(1, label->vetResources[1]);
    }

    void  checkVetMatBucketBackward();
    void  checkVetMatBucketForward();
    Index getListOfIndexForMerge(const Label &label);

    int doMerge(Label                *label,
                const ArrayResources &vetMaxResources,
                const MatBoundRes    &vetVetBound,
                int                   numResorces,
                const NgSet          &ngSet);

    INLINE
    int getSecondDeposit() { return numCust - 1; }

    INLINE
    int getNumberOfSolutions()
    {
        return vetMatBucketForward[getSecondDeposit()].mat(0, 0).sizeVetPtrLabel;
    }

    void checkLabels();

    void updateRank1CutsData();
    void resetRank1CutsData();
};

std::string printIndex(const Index &index);

INLINE
bool labelLessForward(Label *label0, Label *label1, int numResorces)
{
    int numEqual = 0;
    for(int i = 0; i < numResorces; ++i)
    {
        if(label0->vetResources[i] > label1->vetResources[i])
            return false;
        if(doubleEqual(label0->vetResources[i], label1->vetResources[i], 1E-5))
            numEqual += 1;
    }

    if(numEqual == numResorces)
        return false;

    return true;
}

// General rank-1 cuts, join of a forward label f (route up to u) and a backward label b
// (route from v) along the arc (u, v): a cut whose memory contains (u, v) pays one more
// penalty if the two counters reach d (each is < d, so at most one). Cuts without (u, v)
// in the memory are reset on that arc.
INLINE
double rank1JoinPenalty45(const Label &f, const Label &b, int u, int v, const LabelingData &lF)
{
    double pen = 0.0;
    const int n45 = lF.sizeVetRank1Cut45;
    if(n45 > 0)
    {
        const auto &keep = lF.keepArc45(u, v);
        for(int k = 0; k < n45; ++k)
        {
            if(keep[k] && f.rank1Counter[k] + b.rank1Counter[k] >= lF.vetRank1Cut45[k].d)
                pen += lF.vetRank1Cut45[k].penalty;
        }
    }
    return pen;
}

INLINE
bool labelEqual(Label *label0, Label *label1, int numResorces)
{
    for(int i = 0; i < numResorces; ++i)
    {
        if(!doubleEqual(label0->vetResources[i], label1->vetResources[i], 1E-5))
            return false;
    }

    return true;
}

} // namespace LabelingAlgorithmNS

#endif // LABEL_H
