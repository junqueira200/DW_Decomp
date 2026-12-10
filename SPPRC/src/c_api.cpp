#include "c_api.h"

#include <cmath>
#include <limits>

using namespace InstanceVRPTW_NS;
using namespace LabelingAlgorithmNS;
using namespace VrpTW_DecompLabelingNS;

// ng-sets built from the distances (setVrpLabelingSubProb) and the customers added to each
// of them (ngHotPicks[i], sorted; see updateNgHotCustomers).
static VetBitSet                     ngSetBase;
static std::vector<std::vector<int>> ngHotPicks;
static int                           ngHotIters = 0;     // pricing calls since the last change
static bool                          ngHotRebuild = false; // settings changed: rebuild the ng-sets

// Customers added to the ng-sets (from the base ng-sets), k = NgHotCustomersG:
//  NgHotModeG = 0 (global): the k customers in S of the most loaded cuts go into every
//      N(i). Ties: lower customer first. Customers in no cut are skipped.
//  NgHotModeG = 2 (neighbours): the global top-k hot customers; each hot customer h goes
//      into N(j) of every customer j in its base ng-set N(h) (used with NgHotSwapG = false).
//  NgHotModeG = 3 (clique): the global top-k hot customers; each hot customer gets the other
//      k-1 hot customers in its N(h); other ng-sets unchanged (used with NgHotSwapG = false).
//  NgHotModeG = 1 (pairs): C[i][j] = number of loaded cuts with i and j in S; N(i) gets
//      the k customers j with the largest C[i][j] > 0. Ties: closer to i first.
// NgHotSwapG = true: each added customer replaces the farthest (from i) customer of N(i)
// that is not added, so |N(i)| stays the same. false: only added (N(i) grows by up to k).
static void updateNgHotCustomers(const LabelingData &ld, int n)
{
    const int kMax = std::max(NgHotCustomersG, 0);
    std::vector<std::vector<int>> picks(n);
    std::vector<int> cnt;          // global: per customer; pairs: n x n
    std::vector<int> hot;          // global mode only (print)

    if(NgHotModeG == 1)
    {
        cnt.assign(n * n, 0);
        for(int c = 0; c < ld.sizeVetRank1Cut && kMax > 0; ++c)
        {
            const auto &cut = ld.vetRank1Cut[c];
            for(int a = 0; a < cut.sizeVetS; ++a)
                for(int b = 0; b < cut.sizeVetS; ++b)
                    if(a != b)
                        ++cnt[cut.vetS[a] * n + cut.vetS[b]];
        }
        std::vector<int> order;
        for(int i = 1; i < n && kMax > 0; ++i)
        {
            order.clear();
            for(int j = 1; j < n; ++j)
                if(j != i && cnt[i * n + j] > 0)
                    order.push_back(j);
            const int k = std::min<int>(kMax, (int)order.size());
            std::partial_sort(order.begin(), order.begin() + k, order.end(), [&](int a, int b) {
                const int ca = cnt[i * n + a], cb = cnt[i * n + b];
                if(ca != cb)
                    return ca > cb;
                const auto da = instanceVrptw.matDist(i, a), db = instanceVrptw.matDist(i, b);
                return da < db || (da == db && a < b);
            });
            picks[i].assign(order.begin(), order.begin() + k);
            std::sort(picks[i].begin(), picks[i].end());
        }
    }
    else
    {
        cnt.assign(n, 0);
        for(int c = 0; c < ld.sizeVetRank1Cut; ++c)
            for(int i = 0; i < ld.vetRank1Cut[c].sizeVetS; ++i)
                ++cnt[ld.vetRank1Cut[c].vetS[i]];

        std::vector<int> order;
        for(int i = 1; i < n; ++i)
            if(cnt[i] > 0)
                order.push_back(i);
        const int k = std::min<int>(kMax, (int)order.size());
        std::partial_sort(order.begin(), order.begin() + k, order.end(),
                          [&](int a, int b) { return cnt[a] > cnt[b] || (cnt[a] == cnt[b] && a < b); });
        hot.assign(order.begin(), order.begin() + k);
        std::sort(hot.begin(), hot.end());
        for(int i = 1; i < n; ++i)
            for(int h : hot)
                if(h != i && (NgHotModeG != 2 || ngSetBase[h][i]) &&
                   (NgHotModeG != 3 || std::binary_search(hot.begin(), hot.end(), i)))
                    picks[i].push_back(h);
    }

    ++ngHotIters;
    if(ngHotIters < NgHotMinItersG)
        return;
    if(ngHotPicks.empty())
        ngHotPicks.assign(n, {});
    if(picks == ngHotPicks && !ngHotRebuild)
        return;
    ngHotIters   = 0;
    ngHotRebuild = false;

    VetBitSet &ng = vrpLabelingSubProb->ngSet.vetNgSet;
    ng = ngSetBase;
    std::vector<int> members;
    int numSetsChanged = 0, numAdded = 0;
    for(int i = 1; i < n; ++i)
    {
        const std::vector<int> &add = picks[i];
        int numAdd = 0;
        for(int h : add)
            if(!ng[i][h])
                ++numAdd;
        if(numAdd == 0)
            continue;
        ++numSetsChanged;
        numAdded += numAdd;

        members.clear();
        for(int j = 1; j < n; ++j)
            if(ng[i][j] && j != i && !std::binary_search(add.begin(), add.end(), j))
                members.push_back(j);
        std::sort(members.begin(), members.end(), [&](int a, int b) {
            return instanceVrptw.matDist(i, a) > instanceVrptw.matDist(i, b);
        });
        for(int r = 0; NgHotSwapG && r < numAdd && r < (int)members.size(); ++r)
            ng[i].reset(members[r]);
        for(int h : add)
            ng[i].set(h);
        if(ng[i].count() != ngSetBase[i].count() + (NgHotSwapG ? 0 : numAdd))
        {
            std::printf("updateNgHotCustomers: |N(%d)| = %zu, base %zu\n", i,
                        ng[i].count(), ngSetBase[i].count());
            PRINT_THROW();
        }
    }

    if(PrintNgHotG)
    {
        if(NgHotModeG == 3)
            std::printf("ngHotCustomers (clique, k = %d, %s): %d ng-sets changed, %d added\n",
                        kMax, NgHotSwapG ? "swap" : "add", numSetsChanged, numAdded);
        else if(NgHotModeG == 2)
            std::printf("ngHotCustomers (neighbours, k = %d, %s): %d ng-sets changed, %d added\n",
                        kMax, NgHotSwapG ? "swap" : "add", numSetsChanged, numAdded);
        else if(NgHotModeG == 1)
            std::printf("ngHotCustomers (pairs, k = %d, %s): %d ng-sets changed, %d customers added\n",
                        kMax, NgHotSwapG ? "swap" : "add", numSetsChanged, numAdded);
        else
        {
            std::printf("ngHotCustomers:");
            for(int h : hot)
                std::printf(" %d(%d)", h, cnt[h]);
            std::printf("\n");
        }
    }
    ngHotPicks = std::move(picks);
}

extern "C"
void setNgHotCustomers(int k)
{
    NgHotCustomersG = k;
}

// Dynamic ng-sets (Roberti & Mingozzi): adds members[p] to N(owners[p]) for every pair p,
// unless N(owner) already has NgMaxSizeG customers. Changes the base ng-sets too (the hot
// customer rebuild starts from them), so the sets only grow, for the whole tree.
// Returns the number of customers added.
// NgAugSwapG = true: when N(owner) is full, the member replaces the farthest (from owner)
// customer of N(owner) that was not added by addNgMembers; skipped if there is none.
static VetBitSet ngDynAdded;          // customers added to each ng-set by addNgMembers

extern "C"
int addNgMembers(int num, const int* owners, const int* members)
{
    VetBitSet &ng = vrpLabelingSubProb->ngSet.vetNgSet;
    const int  n  = instanceVrptw.numClientes;
    if(ngDynAdded.size() != ngSetBase.size())
        ngDynAdded = VetBitSet(ngSetBase.size());
    int added = 0;
    for(int p = 0; p < num; ++p)
    {
        const int t = owners[p], i = members[p];
        if(t < 1 || t >= n || i < 1 || i >= n || t == i || ngSetBase[t][i])
            continue;
        if((int)ngSetBase[t].count() >= NgMaxSizeG)
        {
            if(!NgAugSwapG)
                continue;
            int out = -1;                              // farthest member not added here
            for(int j = 1; j < n; ++j)
                if(ngSetBase[t][j] && !ngDynAdded[t][j] &&
                   (out < 0 || instanceVrptw.matDist(t, j) > instanceVrptw.matDist(t, out)))
                    out = j;
            if(out < 0)
                continue;
            ngSetBase[t].reset(out);
            ng[t].reset(out);
        }
        ngSetBase[t].set(i);
        ng[t].set(i);
        ngDynAdded[t].set(i);
        ++added;
    }
    return added;
}

extern "C"
void setNgAugSwap(int swap)
{
    NgAugSwapG = swap != 0;
}

extern "C"
void setNgMaxSize(int size)
{
    NgMaxSizeG = size;
}

// Current ng-set of node i (customers written to custsOut); returns its size.
extern "C"
int getNgSet(int i, int* custsOut)
{
    const auto &ng = vrpLabelingSubProb->ngSet.vetNgSet[i];
    int size = 0;
    for(int j = 0; j < (int)ng.size(); ++j)
        if(ng[j])
            custsOut[size++] = j;
    return size;
}

// Size of the ng-sets built by setVrpLabelingSubProb (call it before). Default NgSetSize.
extern "C"
void setNgSetSize(int size)
{
    NgSetSizeG = size;
}

extern "C"
void setNgHotMode(int mode)
{
    NgHotModeG = mode;
    ngHotIters = NgHotMinItersG;  // the next call may change the ng-sets
}

extern "C"
void setNgHotSwap(int swap)
{
    NgHotSwapG   = swap != 0;
    ngHotRebuild = true;          // same picks may now give other ng-sets
    ngHotIters   = NgHotMinItersG;
}

extern "C"
void setNgHotMinIters(int it)
{
    NgHotMinItersG = it;
    ngHotIters     = it;        // the next call may change the hot customers
}

extern "C"
void setInstance(int n)
{
    PRINT_DEBUG("", "");
    std::printf("n: %d\n", n);

    instanceVrptw = InstanceVRPTW(n);
}

extern "C"
void setDistance(int i, int j, int dist)
{
    instanceVrptw.matDist(i, j) = dist;
}

extern "C"
void setDemand(int i, int dem)
{
    instanceVrptw.vetClieDem[i] = dem;
}

// ng-sets from the arc reduced costs of this pricing call (NgRcModeG != 0): N(j) = the
// NgSetSizeG customers i with the smallest cost of returning to i from j:
//   NgRcModeG = 1: rc(j, i)              (= c_ji - pi_i - capacity-cut duals)
//   NgRcModeG = 2: rc(j, i) + rc(i, j)   (2-cycle i -> j -> i)
// Ties: closer to j first. Arcs fixed to 0 (rc = Inf) come last.
static void updateNgFromReducedCosts(const double *rc, int n)
{
    VetBitSet &ng = vrpLabelingSubProb->ngSet.vetNgSet;
    const int  size = std::min(NgSetSizeG, std::max(n - 2, 0));
    std::vector<std::pair<double, int>> cand;
    for(int j = 1; j < n; ++j)
    {
        cand.clear();
        for(int i = 1; i < n; ++i)
        {
            if(i == j)
                continue;
            double v = rc[j * n + i];
            if(NgRcModeG == 2)
                v += rc[i * n + j];
            if(!std::isfinite(v))
                v = std::numeric_limits<double>::max();
            cand.emplace_back(v, i);
        }
        std::partial_sort(cand.begin(), cand.begin() + size, cand.end(),
                          [&](const auto &a, const auto &b) {
                              if(a.first != b.first)
                                  return a.first < b.first;
                              return instanceVrptw.matDist(j, a.second) < instanceVrptw.matDist(j, b.second);
                          });
        ng[j].reset();
        for(int k = 0; k < size; ++k)
            ng[j].set(cand[k].second);
    }
}

extern "C"
void setNgRcMode(int mode)
{
    NgRcModeG = mode;
    if(mode == 0 && vrpLabelingSubProb)
        vrpLabelingSubProb->ngSet.vetNgSet = ngSetBase;   // back to the distance ng-sets
    ngHotRebuild = true;                                  // hot customers (if on) re-applied
}

extern "C"
int solveSpprc(double*	reducedCosts,
               int* 	vetRoutesOutput,
               int* 	sizeVetRoutesOutput,
               double* 	reducedCostRoutes,
               int		exact,
               int*     isComplete)
{
    static ArrayReducedCost arrayReducedCost;
    int n = instanceVrptw.numClientes;

    if(NgRcModeG != 0)
        updateNgFromReducedCosts(reducedCosts, n);

    bool complete = false;
    int numSol =
        vrpLabelingSubProb->resolveSubProbColuna(reducedCosts,
                                                 vetRoutesOutput,
                                                 *sizeVetRoutesOutput,
                                                 arrayReducedCost,
                                                 (bool)exact,
                                                 complete);
    *isComplete = complete ? 1 : 0;

    for(int i=0; i < numSol; ++i)
        reducedCostRoutes[i] = arrayReducedCost[i];

    return numSol;
}

extern "C"
double fixArcsSpprc(double* reducedCosts, double gap, double* arcMinOut)
{
    return vrpLabelingSubProb->fixArcsColuna(reducedCosts, gap, arcMinOut);
}

extern "C"
void setVrpLabelingSubProb()
{

    ArrayResources vetMaxResources;
    vetMaxResources[1] = instanceVrptw.capVeic;

    vrpLabelingSubProb = new
        VrpLabelingSubProb(instanceVrptw, instanceVrptw.sumDist(), vetMaxResources);
    ngSetBase = vrpLabelingSubProb->ngSet.vetNgSet;
    ngDynAdded = VetBitSet(ngSetBase.size());
    ngHotPicks.clear();
    ngHotIters = NgHotMinItersG;
}

extern "C"
void setCapacityVehicle(int cap)
{
    instanceVrptw.capVeic = cap;
}

extern "C"
void setNumberOfVehicles(int k)
{
    instanceVrptw.numVeic = k;
}

extern "C"
int getSizeVetRoutesOutput()
{
    return NumMaxSolSubProb*NumMaxRoute;
}

extern "C"
int getMaxNumberOfRoutes()
{
    return NumMaxSolSubProb;
}

// Loads the cuts with sigma < 0. Cut c: customers custs[custStart[c] .. custStart[c+1]-1]
// with multipliers mults[...] / denoms[c]. arcMemory = false: memory c = memData[memStart[c]
// .. memStart[c+1]-1] (customers); true: memory c = the arcs (memData[2p], memData[2p+1])
// for p in memStart[c] .. memStart[c+1]-1. See setRank1CutsGen in c_api.h.
static int loadRank1Cuts(int numCuts, const int* custStart, const int* custs, const int* mults,
                         const int* denoms, const double* duals, const int* ids,
                         const int* memStart, const int* memData, bool arcMemory)
{
    LabelingData& ld = vrpLabelingSubProb->labelingDataForward;
    const int n = instanceVrptw.numClientes;

    // Check every cut (also those with sigma >= 0: the data must be right anyway).
    // isSr[c]: the SR cut (|S| = 3, a = 1, d = 2) -> bitset group; else general group.
    static std::vector<char> isSr;
    isSr.assign(numCuts, 0);
    int numNegSr = 0, numNeg45 = 0;
    for(int c = 0; c < numCuts; ++c)
    {
        const int size = custStart[c + 1] - custStart[c];
        const int d = denoms[c];
        if(size < 3 || size > 5 || d < 2 || d > MaxRank1D)
        {
            std::printf("setRank1Cuts: cut %d has |S| = %d, d = %d (|S| = 3..5, 2 <= d <= %d)\n",
                        c, size, d, MaxRank1D);
            PRINT_THROW();
        }
        bool sr = (size == 3 && d == 2);
        for(int i = 0; i < size; ++i)
        {
            const int cust = custs[custStart[c] + i];
            const int a = mults[custStart[c] + i];
            if(cust <= 0 || cust >= n)
            {
                std::printf("setRank1Cuts: customer %d out of range (n = %d)\n", cust, n);
                PRINT_THROW();
            }
            if(a < 1 || a >= d)
            {
                std::printf("setRank1Cuts: cut %d, multiplier %d/%d (1 <= a < d)\n", c, a, d);
                PRINT_THROW();
            }
            for(int k = 0; k < i; ++k)
                if(custs[custStart[c] + k] == cust)
                {
                    std::printf("setRank1Cuts: cut %d has customer %d twice\n", c, cust);
                    PRINT_THROW();
                }
            sr = sr && (a == 1);
        }
        isSr[c] = sr;
        if(duals[c] < -1e-9)
            (sr ? numNegSr : numNeg45) += 1;
    }

    if(numNegSr > MaxActiveCuts || numNeg45 > MaxActiveCuts45)
    {
        ld.sizeVetRank1Cut = 0;
        ld.sizeVetRank1Cut45 = 0;
        updateNgHotCustomers(ld, n);
        return -1;
    }

    int k = 0, k45 = 0;
    for(int c = 0; c < numCuts; ++c)
    {
        const double pen = -duals[c];           // sign fixed here: penalty >= 0
        if(pen <= 1e-9)
            continue;

        Rank1Cut& r = isSr[c] ? ld.vetRank1Cut[k++] : ld.vetRank1Cut45[k45++];
        r.S.reset();
        r.memory.reset();
        r.memArcs.clear();
        r.arcMemory = arcMemory;
        for(int p = memStart[c]; p < memStart[c + 1]; ++p)
        {
            if(arcMemory)
            {
                const int i = memData[2 * p], j = memData[2 * p + 1];
                if(i < 0 || i >= n || j < 0 || j >= n || i == j)
                {
                    std::printf("setRank1CutsArc: memory arc (%d, %d) out of range (n = %d)\n",
                                i, j, n);
                    PRINT_THROW();
                }
                // Arcs from/to the depot never matter (the counters are 0 there).
                if(i != 0 && j != 0)
                    r.memArcs.emplace_back(i, j);
            }
            else
            {
                const int v = memData[p];
                if(v <= 0 || v >= n)
                {
                    std::printf("setRank1Cuts: memory customer %d out of range (n = %d)\n", v, n);
                    PRINT_THROW();
                }
                r.memory.set(v);
            }
        }
        const int size = custStart[c + 1] - custStart[c];
        for(int i = 0; i < size; ++i)
        {
            const int cust = custs[custStart[c] + i];
            r.vetS[i] = cust;
            r.vetA[i] = mults[custStart[c] + i];
            r.S.set(cust);
            if(!arcMemory)
                r.memory.set(cust);             // S ⊆ memory
        }
        r.sizeVetS = size;
        r.d        = denoms[c];
        r.penalty  = pen;
        r.colunaId = ids[c];
    }

    ld.sizeVetRank1Cut   = k;                   // updateRank1CutsData() runs in the pricing
    ld.sizeVetRank1Cut45 = k45;
    updateNgHotCustomers(ld, n);
    return k + k45;
}

// The SR cuts of setRank1Cuts / setRank1CutsArc: custs has 3 customers per cut, a = 1, d = 2.
static int loadSrCuts(int numCuts, const int* custs, const double* duals, const int* ids,
                      const int* memStart, const int* memData, bool arcMemory)
{
    static std::vector<int> custStart, mults, denoms;
    custStart.resize(numCuts + 1);
    for(int c = 0; c <= numCuts; ++c)
        custStart[c] = 3 * c;
    mults.assign(3 * numCuts, 1);
    denoms.assign(numCuts, 2);
    return loadRank1Cuts(numCuts, custStart.data(), custs, mults.data(), denoms.data(), duals,
                         ids, memStart, memData, arcMemory);
}

extern "C"
int setRank1Cuts(int numCuts, const int* custs, const double* duals, const int* ids,
                 const int* memStart, const int* memCusts)
{
    return loadSrCuts(numCuts, custs, duals, ids, memStart, memCusts, false);
}

extern "C"
int setRank1CutsArc(int numCuts, const int* custs, const double* duals, const int* ids,
                    const int* memStart, const int* memArcs)
{
    return loadSrCuts(numCuts, custs, duals, ids, memStart, memArcs, true);
}

extern "C"
int setRank1CutsGen(int numCuts, const int* custStart, const int* custs, const int* mults,
                    const int* denoms, const double* duals, const int* ids,
                    const int* memStart, const int* memData, int arcMemory)
{
    return loadRank1Cuts(numCuts, custStart, custs, mults, denoms, duals, ids, memStart,
                         memData, arcMemory != 0);
}

extern "C"
int getMaxActiveCuts()
{
    return MaxActiveCuts;
}

extern "C"
int getMaxActiveCuts45()
{
    return MaxActiveCuts45;
}
