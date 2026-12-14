#ifndef C_API_H
#define C_API_H

#include "VrpTW_DecompLabeling.h"

InstanceVRPTW_NS::InstanceVRPTW instanceVrptw;
inline VrpTW_DecompLabelingNS::VrpLabelingSubProb* vrpLabelingSubProb = nullptr;

// Pool of enumerated routes (enumerateRoutesSpprc). Route r visits the customers
// custs[start[r] .. start[r+1]-1] (the depot is not stored) and has distance cost[r].
// Stored flat: a pool may hold millions of routes.
class RoutePool
{
  public:
    std::vector<int>    custs;
    std::vector<int>    start{0};
    std::vector<double> cost;
    bool                active = false;

    int  size() const { return (int)cost.size(); }
    const int *route(int r) const { return custs.data() + start[r]; }
    int  routeSize(int r) const { return start[r + 1] - start[r]; }
    void clear()
    {
        std::vector<int>().swap(custs);
        start.assign(1, 0);
        std::vector<double>().swap(cost);
    }
};

// Pools by id (index); a freed slot (active = false) is reused.
inline std::vector<RoutePool> vetRoutePool;

extern "C"
{

    void setInstance(int n);
    void setDistance(int i, int j, int dist);
    void setDemand(int i, int dem);
    void setCapacityVehicle(int cap);
    void setNumberOfVehicle(int k);
    int solveSpprc(double* 	reducedCosts,
                   int* 	vetRoutesOutput,
                   int* 	sizeVetRoutesOutput,
                   double* 	reducedCostRoutes,
                   int		exact,
                   int*     isComplete);      // out: 1 = exact search finished

    // Heuristic output filter (similar routes skipped): destination routes seen and
    // skipped since the last reset (reset != 0 zeroes the counters).
    void getHeurFilterStats(long long* seen, long long* skipped, int reset);

    // Reduced-cost arc fixing. reducedCosts: n*n, same layout as solveSpprc.
    // arcMinOut[i*n+j] = lower bound on the reduced cost of any route using (i,j)
    // (Inf if no route with value < gap uses it). Returns the min route reduced cost.
    double fixArcsSpprc(double* reducedCosts,
                        double  gap,
                        double* arcMinOut);

    void setVrpLabelingSubProb();
    // Rank-1 cuts: number of most-cut customers added to every ng-set (0 = off).
    void setNgHotCustomers(int k);
    // 0: the k most-cut customers go into every ng-set; 1: N(i) gets the k customers that
    // share the most cuts with i (pair counts).
    void setNgHotMode(int mode);
    // ng-sets from the arc reduced costs of each pricing call: 0 off, 1 rc(j,i), 2 rc(j,i)+rc(i,j).
    void setNgRcMode(int mode);
    // Dynamic ng-sets: adds members[p] to N(owners[p]) (up to NgMaxSizeG); returns the number added.
    int addNgMembers(int num, const int* owners, const int* members);
    void setNgMaxSize(int size);
    // 1: addNgMembers on a full ng-set replaces its farthest original member.
    void setNgAugSwap(int swap);
    // ng-set size used by setVrpLabelingSubProb (call before it; default NgSetSize = 4).
    void setNgSetSize(int size);
    // 1: added customers replace the farthest of N(i) (default); 0: only added (N(i) grows).
    void setNgHotSwap(int swap);
    // Minimum number of pricing calls between two changes of the hot customers.
    void setNgHotMinIters(int it);
    // Current ng-set of node i (written to custsOut, NumMaxCust entries); returns its size.
    int getNgSet(int i, int* custsOut);
    int getSizeVetRoutesOutput();
    int getMaxNumberOfRoutes();

    // Rank-1 cuts (subset-row, |S| = 3, multiplier 1/2) for the next pricing calls.
    // custs: 3*numCuts customers (0 = depot, 1..n-1), duals: sigma <= 0 of each cut,
    // ids: any id (kept in Rank1Cut::colunaId). Cuts with sigma >= -1e-9 are skipped.
    // Limited memory: the memory of cut c is memCusts[memStart[c] .. memStart[c+1]-1]
    // (memStart has numCuts+1 entries); S is always added to it.
    // Returns the number of cuts loaded, or -1 if more than MaxActiveCuts have sigma < 0
    // (then none is loaded: the exact pricing would not be exact).
    int setRank1Cuts(int numCuts, const int* custs, const double* duals, const int* ids,
                     const int* memStart, const int* memCusts);
    // Same with arc memory (Pecin et al. 2017): the memory of cut c is the arcs
    // (memArcs[2p], memArcs[2p+1]), p = memStart[c] .. memStart[c+1]-1, in the route
    // direction (customers 1..n-1; arcs with the depot are ignored). Traversing an arc
    // outside the memory resets the counter of the cut.
    int setRank1CutsArc(int numCuts, const int* custs, const double* duals, const int* ids,
                        const int* memStart, const int* memArcs);
    // General rank-1 cuts (|S| = 3, 4 or 5, multipliers a / d). Cut c has the customers
    // custs[custStart[c] .. custStart[c+1]-1] with multipliers mults[same range] / denoms[c]
    // (custStart has numCuts+1 entries; 1 <= mult < denom; distinct customers 1..n-1).
    // Memory as in setRank1Cuts (arcMemory = 0: customers memData[memStart[c] ..
    // memStart[c+1]-1]) or setRank1CutsArc (arcMemory = 1: arcs (memData[2p], memData[2p+1]),
    // p = memStart[c] .. memStart[c+1]-1).
    // SR cuts (|S| = 3, a = 1, d = 2) go to the bitset of the labeling, the others to the
    // general group (one counter per cut in the label).
    // Returns the number of cuts loaded (both groups); -1 if more than MaxActiveCuts SR cuts
    // or more than MaxActiveCuts45 general cuts have sigma < 0 (then no cut is loaded).
    // Invalid data throws.
    int setRank1CutsGen(int numCuts, const int* custStart, const int* custs, const int* mults,
                        const int* denoms, const double* duals, const int* ids,
                        const int* memStart, const int* memData, int arcMemory);
    int getMaxActiveCuts45();
    int getMaxActiveCuts();

    // ---------------------------------------------------------------------------------
    // Route enumeration (Baldacci et al. 2008; Contardo & Martinelli 2014; Pecin et al.
    // 2017).
    //
    // At a node whose column generation has CONVERGED (no dual smoothing in the duals),
    // every elementary route with reduced cost <= gap is stored in a pool, with
    // gap = UB - zLP (- (K-1) * min(0, r*)) as in fixArcsSpprc. Routes with a larger
    // reduced cost cannot be in a solution better than UB. When the pool is small, the
    // pricing of the node's subtree scans the pool instead of labeling (priceEnumPool),
    // and the master can be solved as a set-partitioning MIP over the pool.
    //
    // A pool belongs to a node: a child copies its parent's pool (copyEnumPool) and
    // filters it with its own duals and gap (filterEnumPool) and its removed arcs
    // (filterEnumPoolArcs). Pools are referenced by an id >= 0; free them with
    // freeEnumPool when the node is done.
    //
    // As in solveSpprc / fixArcsSpprc: reducedCosts is n*n (Inf = removed arc), the
    // rank-1 cuts are the ones loaded by the last setRank1Cuts* call (their duals enter
    // the reduced costs, also in priceEnumPool and filterEnumPool), and the routes are
    // written as 0 i j ... 0 (the vetRoutesOutput format).
    // ---------------------------------------------------------------------------------
    enum EnumStatus
    {
        EnumOk             =    0,
        EnumTooManyRoutes  =   -1,   // more than maxRoutes routes: nothing stored
        EnumTooManyLabels  =   -2,   // more than maxLabels labels kept: nothing stored
        EnumInvalidPool    =   -3,   // unknown or freed pool id
        EnumNotImplemented = -100
    };

    // Enumerates the elementary routes with reduced cost <= gap into a new pool: the exact
    // labeling (resolveSubProbColuna) in enumeration mode, forward, pruned at the gap.
    // Only the cheapest route of each set of customers is kept (the others are never
    // needed in a set-partitioning solution). maxLabels limits the labels created at the
    // customers, maxRoutes the routes kept.
    // Returns EnumOk with *poolIdOut = id of the new pool and *numRoutesOut = its size;
    // EnumTooManyRoutes / EnumTooManyLabels if a limit is exceeded (no pool created,
    // *poolIdOut = -1): enumeration is not worth it at this gap yet.
    int enumerateRoutesSpprc(double* 	   reducedCosts,
                             double        gap,
                             int           maxRoutes,
                             long long     maxLabels,
                             int*          poolIdOut,
                             int*          numRoutesOut);

    // 1 (default): bidirectional enumeration (forward and backward runs up to Q/2, then a
    // merge); 0: one forward run up to Q. Same routes, different cost.
    void setEnumBidirectional(int on);
    // Labels created by the last enumerateRoutesSpprc call (both runs), also when it failed.
    long long getLastEnumNumLabels();

    // Number of routes in the pool, or EnumInvalidPool.
    int getEnumPoolSize(int poolId);

    // Copies routes first .. first+num-1 of the pool (fewer at the end of the pool):
    // routesOut in the vetRoutesOutput format, at most *sizeRoutesOut entries (the number
    // of entries written is returned in it); costOut[k] = cost (distance) of route
    // first+k. Returns the number of routes copied, or EnumInvalidPool.
    int getEnumRoutes(int     poolId,
                      int     first,
                      int     num,
                      int*    routesOut,
                      int*    sizeRoutesOut,
                      double* costOut);

    // Pricing over the pool with the current duals: the routes with reduced cost
    // < -1e-3 (the tolerance of the pricing), most negative first, at most
    // getMaxNumberOfRoutes() (same outputs as solveSpprc). *minRcOut = minimum reduced
    // cost over the whole pool (0 for an empty pool): a valid dual bound (the pool holds
    // every route that can still improve UB). Returns the number of routes, or
    // EnumInvalidPool.
    int priceEnumPool(int           poolId,
                      const double* reducedCosts,
                      int*          vetRoutesOutput,
                      int*          sizeVetRoutesOutput,
                      double*       reducedCostRoutes,
                      double*       minRcOut);

    // Removes the routes with reduced cost > gap (duals and gap of a converged node).
    // Returns the new size, or EnumInvalidPool.
    int filterEnumPool(int poolId, const double* reducedCosts, double gap);

    // Removes the routes that use an arc (i, j) with arcAllowed[i*n+j] = 0 (removed by arc
    // fixing or by branching). Returns the new size, or EnumInvalidPool.
    int filterEnumPoolArcs(int poolId, const unsigned char* arcAllowed);

    // New pool with the same routes (for a child node). Returns its id, or EnumInvalidPool.
    int copyEnumPool(int poolId);

    // Releases the pool (unknown ids are ignored).
    void freeEnumPool(int poolId);
}

#endif // C_API_H
