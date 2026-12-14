#include "c_api.h"

#include <cmath>
#include <algorithm>
#include <limits>
#include <vector>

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

// Similarity filter of the heuristic output (HeurMaxSimilarityG): destination routes seen
// and skipped since the last reset.
extern "C"
void getHeurFilterStats(long long *seen, long long *skipped, int reset)
{
    *seen    = heurFilterSeenG;
    *skipped = heurFilterSkippedG;
    if(reset)
        heurFilterSeenG = heurFilterSkippedG = 0;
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

// ---------------------------------------------------------------------------------------
// Route enumeration (see c_api.h)
// ---------------------------------------------------------------------------------------

namespace
{
long long lastEnumNumLabels = 0;     // labels of the last enumerateRoutesSpprc call

RoutePool *getPool(int poolId)
{
    if(poolId < 0 || poolId >= (int)vetRoutePool.size() || !vetRoutePool[poolId].active)
        return nullptr;
    return &vetRoutePool[poolId];
}

int newPool()
{
    for(int id = 0; id < (int)vetRoutePool.size(); ++id)
        if(!vetRoutePool[id].active)
        {
            vetRoutePool[id].clear();
            vetRoutePool[id].active = true;
            return id;
        }
    vetRoutePool.emplace_back();
    vetRoutePool.back().active = true;
    return (int)vetRoutePool.size() - 1;
}

// Reduced costs of every route of the pool (arc reduced costs + rank-1 penalties of the
// cuts loaded last).
void poolReducedCosts(const RoutePool &pool, const double *reducedCosts, std::vector<double> &rc)
{
    vrpLabelingSubProb->labelingDataForward.updateRank1CutsData();
    rc.resize(pool.size());
    for(int r = 0; r < pool.size(); ++r)
        rc[r] = vrpLabelingSubProb->routeReducedCost(reducedCosts, pool.route(r), pool.routeSize(r));
}

// Keeps the routes r with keep(r) (order preserved). Returns the new size.
template<typename Keep>
int compactPool(RoutePool &pool, Keep keep)
{
    int out = 0, pos = 0;
    for(int r = 0; r < pool.size(); ++r)
    {
        if(!keep(r))
            continue;
        const int b = pool.start[r], e = pool.start[r + 1];
        for(int p = b; p < e; ++p)
            pool.custs[pos++] = pool.custs[p];
        pool.cost[out] = pool.cost[r];
        pool.start[out + 1] = pos;
        ++out;
    }
    pool.custs.resize(pos);
    pool.cost.resize(out);
    pool.start.resize(out + 1);
    return out;
}
} // namespace

extern "C"
int enumerateRoutesSpprc(double* 		reducedCosts,
                         double 		gap,
                         int 			maxRoutes,
                         long long 		maxLabels,
                         int* 			poolIdOut,
                         int* 			numRoutesOut)
{
    if(poolIdOut)
        *poolIdOut = -1;
    if(numRoutesOut)
        *numRoutesOut = 0;
    if(maxRoutes < 1)
        return EnumTooManyRoutes;

    const int n = instanceVrptw.numClientes;

    // Output of the labeling: maxRoutes routes 0 c1 .. ck 0. k is at most the number of
    // customers whose smallest demands fit in the capacity (elementary routes), so the
    // buffer does not need NumMaxRoute entries per route (1M routes: ~100 MB, not 400 MB).
    static Vector<int>      vetRoutesOutput;
    static ArrayReducedCost arrayReducedCost;
    std::vector<int> dem;
    for(int i = 1; i < n; ++i)
        dem.push_back(instanceVrptw.vetClieDem[i]);
    std::sort(dem.begin(), dem.end());
    int maxLen = 0;
    for(int sum = 0; maxLen < (int)dem.size() && sum + dem[maxLen] <= instanceVrptw.capVeic; ++maxLen)
        sum += dem[maxLen];
    const size_t sizeNeeded = (size_t)maxRoutes * std::min(NumMaxRoute, std::max(maxLen, 1) + 2);
    if(vetRoutesOutput.size() < sizeNeeded)
        vetRoutesOutput.resize(sizeNeeded);

    RouteEnumData enumData;
    enumData.gap       = gap;
    enumData.maxRoutes = maxRoutes;
    enumData.maxLabels = maxLabels;

    int  sizeVetRoutesOutput = 0;
    bool complete = false;
    const int numSol =
        vrpLabelingSubProb->resolveSubProbColuna(reducedCosts,
                                                 vetRoutesOutput.data(),
                                                 sizeVetRoutesOutput,
                                                 arrayReducedCost,
                                                 true,
                                                 complete,
                                                 maxRoutes,
                                                 &enumData);

    lastEnumNumLabels = (long long)enumData.numLabels;
    if(PrintIterInfoG)
        std::printf("enumeration: gap %.4f, %d routes, %lld labels%s%s\n", gap, numSol,
                    (long long)enumData.numLabels,
                    enumData.tooManyLabels ? " (too many labels)" : "",
                    enumData.tooManyRoutes ? " (too many routes)" : "");

    if(enumData.tooManyLabels)
        return EnumTooManyLabels;
    if(enumData.tooManyRoutes)
        return EnumTooManyRoutes;

    // Routes are written one after the other as 0 c1 .. ck 0.
    const int id   = newPool();
    RoutePool &pool = vetRoutePool[id];
    pool.cost.reserve(numSol);
    pool.start.reserve(numSol + 1);
    int pos = 0;
    while(pos < sizeVetRoutesOutput)
    {
        int end = pos + 1;
        while(end < sizeVetRoutesOutput && vetRoutesOutput[end] != 0)
            ++end;

        double cost = 0.0;
        int    prev = 0;
        for(int p = pos + 1; p < end; ++p)
        {
            const int c = vetRoutesOutput[p];
            pool.custs.push_back(c);
            cost += instanceVrptw.matDist(prev, c);
            prev  = c;
        }
        cost += instanceVrptw.matDist(prev, 0);
        pool.cost.push_back(cost);
        pool.start.push_back((int)pool.custs.size());
        pos = end + 1;
    }

    if(pool.size() != numSol)
    {
        std::printf("Error, enumeration: %d routes parsed, %d returned\n", pool.size(), numSol);
        PRINT_THROW();
    }

    if(poolIdOut)
        *poolIdOut = id;
    if(numRoutesOut)
        *numRoutesOut = pool.size();
    return EnumOk;
}

extern "C"
long long getLastEnumNumLabels()
{
    return lastEnumNumLabels;
}

extern "C"
void setEnumBidirectional(int on)
{
    EnumBidirectionalG = (on != 0);
}

extern "C"
int getEnumPoolSize(int poolId)
{
    const RoutePool *pool = getPool(poolId);
    return pool ? pool->size() : EnumInvalidPool;
}

extern "C"
int getEnumRoutes(int poolId, int first, int num, int* routesOut, int* sizeRoutesOut,
                  double* costOut)
{
    const int capacity = sizeRoutesOut ? *sizeRoutesOut : 0;
    if(sizeRoutesOut)
        *sizeRoutesOut = 0;
    const RoutePool *pool = getPool(poolId);
    if(!pool)
        return EnumInvalidPool;

    int next = 0, copied = 0;
    for(int r = std::max(first, 0); r < pool->size() && copied < num; ++r)
    {
        const int k = pool->routeSize(r);
        if(next + k + 2 > capacity)
            break;
        routesOut[next++] = 0;
        for(int p = 0; p < k; ++p)
            routesOut[next++] = pool->route(r)[p];
        routesOut[next++] = 0;
        if(costOut)
            costOut[copied] = pool->cost[r];
        ++copied;
    }
    if(sizeRoutesOut)
        *sizeRoutesOut = next;
    return copied;
}

extern "C"
int priceEnumPool(int poolId, const double* reducedCosts, int* vetRoutesOutput,
                  int* sizeVetRoutesOutput, double* reducedCostRoutes, double* minRcOut)
{
    if(sizeVetRoutesOutput)
        *sizeVetRoutesOutput = 0;
    if(minRcOut)
        *minRcOut = -std::numeric_limits<double>::infinity();   // no bound
    const RoutePool *pool = getPool(poolId);
    if(!pool)
        return EnumInvalidPool;

    static std::vector<double> rc;
    static std::vector<int>    order;
    poolReducedCosts(*pool, reducedCosts, rc);

    double minRc = (pool->size() > 0) ? std::numeric_limits<double>::infinity() : 0.0;
    order.clear();
    for(int r = 0; r < pool->size(); ++r)
    {
        minRc = std::min(minRc, rc[r]);
        if(rc[r] < -TolObjSubProb)
            order.push_back(r);
    }
    if(minRcOut)
        *minRcOut = minRc;

    // the most negative first, at most NumMaxSolSubProb (the solveSpprc buffers)
    const int numOut = std::min((int)order.size(), (int)NumMaxSolSubProb);
    std::partial_sort(order.begin(), order.begin() + numOut, order.end(),
                      [&](int a, int b) { return rc[a] < rc[b]; });

    int next = 0;
    for(int o = 0; o < numOut; ++o)
    {
        const int r = order[o];
        vetRoutesOutput[next++] = 0;
        for(int p = 0; p < pool->routeSize(r); ++p)
            vetRoutesOutput[next++] = pool->route(r)[p];
        vetRoutesOutput[next++] = 0;
        reducedCostRoutes[o] = rc[r];
    }
    if(sizeVetRoutesOutput)
        *sizeVetRoutesOutput = next;
    return numOut;
}

extern "C"
int filterEnumPool(int poolId, const double* reducedCosts, double gap)
{
    RoutePool *pool = getPool(poolId);
    if(!pool)
        return EnumInvalidPool;

    static std::vector<double> rc;
    poolReducedCosts(*pool, reducedCosts, rc);
    return compactPool(*pool, [&](int r) { return rc[r] <= gap + 1e-9; });
}

extern "C"
int filterEnumPoolArcs(int poolId, const unsigned char* arcAllowed)
{
    RoutePool *pool = getPool(poolId);
    if(!pool)
        return EnumInvalidPool;

    const int n = instanceVrptw.numClientes;
    return compactPool(*pool, [&](int r)
    {
        const int *route = pool->route(r);
        const int  k     = pool->routeSize(r);
        int prev = 0;
        for(int p = 0; p < k; ++p)
        {
            if(!arcAllowed[prev * n + route[p]])
                return false;
            prev = route[p];
        }
        return arcAllowed[prev * n + 0] != 0;
    });
}

extern "C"
int copyEnumPool(int poolId)
{
    if(!getPool(poolId))
        return EnumInvalidPool;
    const int id = newPool();                 // may reallocate vetRoutePool
    vetRoutePool[id] = vetRoutePool[poolId];
    vetRoutePool[id].active = true;
    return id;
}

extern "C"
void freeEnumPool(int poolId)
{
    if(RoutePool *pool = getPool(poolId))
    {
        pool->clear();
        pool->active = false;
    }
}
