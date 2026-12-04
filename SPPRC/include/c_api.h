#ifndef C_API_H
#define C_API_H

#include "VrpTW_DecompLabeling.h"

InstanceVRPTW_NS::InstanceVRPTW instanceVrptw;
inline VrpTW_DecompLabelingNS::VrpLabelingSubProb* vrpLabelingSubProb = nullptr;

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
    int getMaxActiveCuts();
}

#endif // C_API_H
