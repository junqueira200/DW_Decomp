#include "c_api.h"

using namespace InstanceVRPTW_NS;
using namespace LabelingAlgorithmNS;
using namespace VrpTW_DecompLabelingNS;

// ng-sets built from the distances (setVrpLabelingSubProb) and the customers added to
// all of them (NgHotCustomersG, sorted).
static VetBitSet        ngSetBase;
static std::vector<int> ngHotCusts;
static int              ngHotIters = 0;     // pricing calls since the last change

// The NgHotCustomersG customers in S of the most loaded cuts go into every ng-set
// (from the base ng-sets). Ties: lower customer first. Customers in no cut are skipped.
static void updateNgHotCustomers(const LabelingData &ld, int n)
{
    std::vector<int> cnt(n, 0);
    for(int c = 0; c < ld.sizeVetRank1Cut; ++c)
        for(int i = 0; i < ld.vetRank1Cut[c].sizeVetS; ++i)
            ++cnt[ld.vetRank1Cut[c].vetS[i]];

    std::vector<int> order;
    for(int i = 1; i < n; ++i)
        if(cnt[i] > 0)
            order.push_back(i);
    const int k = std::min<int>(std::max(NgHotCustomersG, 0), (int)order.size());
    std::partial_sort(order.begin(), order.begin() + k, order.end(),
                      [&](int a, int b) { return cnt[a] > cnt[b] || (cnt[a] == cnt[b] && a < b); });
    std::vector<int> hot(order.begin(), order.begin() + k);
    std::sort(hot.begin(), hot.end());

    ++ngHotIters;
    if(hot == ngHotCusts || ngHotIters < NgHotMinItersG)
        return;
    ngHotIters = 0;

    // Each customer i keeps |N(i)| = NgSetSize: every hot customer added to N(i) replaces
    // the farthest (from i) customer of N(i) that is not hot.
    VetBitSet &ng = vrpLabelingSubProb->ngSet.vetNgSet;
    ng = ngSetBase;
    std::vector<int> members;
    for(int i = 1; i < n; ++i)
    {
        int numAdd = 0;
        for(int h : hot)
            if(h != i && !ng[i][h])
                ++numAdd;
        if(numAdd == 0)
            continue;

        members.clear();
        for(int j = 1; j < n; ++j)
            if(ng[i][j] && !std::binary_search(hot.begin(), hot.end(), j))
                members.push_back(j);
        std::sort(members.begin(), members.end(), [&](int a, int b) {
            return instanceVrptw.matDist(i, a) > instanceVrptw.matDist(i, b);
        });
        for(int r = 0; r < numAdd && r < (int)members.size(); ++r)
            ng[i].reset(members[r]);
        for(int h : hot)
            if(h != i)
                ng[i].set(h);
        if(ng[i].count() != ngSetBase[i].count())
        {
            std::printf("updateNgHotCustomers: |N(%d)| = %zu, expected %zu\n", i,
                        ng[i].count(), ngSetBase[i].count());
            PRINT_THROW();
        }
    }

    if(PrintNgHotG)
    {
        std::printf("ngHotCustomers:");
        for(int h : hot)
            std::printf(" %d(%d)", h, cnt[h]);
        std::printf("\n");
    }
    ngHotCusts = hot;
}

extern "C"
void setNgHotCustomers(int k)
{
    NgHotCustomersG = k;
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
    ngHotCusts.clear();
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

// Loads the cuts with sigma < 0. arcMemory = false: memory c = memData[memStart[c] ..
// memStart[c+1]-1] (customers); true: memory c = the arcs (memData[2p], memData[2p+1]) for
// p in memStart[c] .. memStart[c+1]-1.
static int loadRank1Cuts(int numCuts, const int* custs, const double* duals, const int* ids,
                         const int* memStart, const int* memData, bool arcMemory)
{
    LabelingData& ld = vrpLabelingSubProb->labelingDataForward;
    const int n = instanceVrptw.numClientes;

    int numNeg = 0;
    for(int c = 0; c < numCuts; ++c)
        numNeg += (duals[c] < -1e-9);

    if(numNeg > MaxActiveCuts)
    {
        ld.sizeVetRank1Cut = 0;
        updateNgHotCustomers(ld, n);
        return -1;
    }

    int k = 0;
    for(int c = 0; c < numCuts; ++c)
    {
        const double pen = -duals[c];           // sign fixed here: penalty >= 0
        if(pen <= 1e-9)
            continue;

        Rank1Cut& r = ld.vetRank1Cut[k];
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
        for(int i = 0; i < 3; ++i)
        {
            const int cust = custs[3*c + i];
            if(cust <= 0 || cust >= n)
            {
                std::printf("setRank1Cuts: customer %d out of range (n = %d)\n", cust, n);
                PRINT_THROW();
            }
            r.vetS[i] = cust;
            r.S.set(cust);
            if(!arcMemory)
                r.memory.set(cust);             // S ⊆ memory
        }
        r.sizeVetS = 3;
        r.penalty  = pen;
        r.colunaId = ids[c];
        ++k;
    }

    ld.sizeVetRank1Cut = k;                     // updateRank1CutsData() runs in the pricing
    updateNgHotCustomers(ld, n);
    return k;
}

extern "C"
int setRank1Cuts(int numCuts, const int* custs, const double* duals, const int* ids,
                 const int* memStart, const int* memCusts)
{
    return loadRank1Cuts(numCuts, custs, duals, ids, memStart, memCusts, false);
}

extern "C"
int setRank1CutsArc(int numCuts, const int* custs, const double* duals, const int* ids,
                    const int* memStart, const int* memArcs)
{
    return loadRank1Cuts(numCuts, custs, duals, ids, memStart, memArcs, true);
}

extern "C"
int getMaxActiveCuts()
{
    return MaxActiveCuts;
}
