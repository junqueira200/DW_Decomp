/*  *****************************************************************
 *  *****************************************************************
 *  File:    VrpTW_DecompLabeling.cpp
 *  Project: DW_Decomp
 *  Author:  Igor de Andrade Junqueira
 *  Date:    20/11/24
 *
 *  *****************************************************************
 *  *****************************************************************/

#include "VrpTW_DecompLabeling.h"
#include "sefe_array.h"
#include "LowerBound.h"
#include <set>
#include <cstdlib>
#include <string>
#include <algorithm>
#include "LowerBound.h"

using namespace LabelingAlgorithmNS;
using namespace TestNS;
using namespace LowerBoundNS;

VrpTW_DecompLabelingNS::VrpLabelingSubProb::VrpLabelingSubProb(
    InstanceVRPTW_NS::InstanceVRPTW     &instVrpTw_,
    double                               startDist,
    LabelingAlgorithmNS::ArrayResources &vetMaxResouces)
{
    PRINT_DEBUG("", "");

    // Nodes are 0..numClientes (numClientes = destination, a copy of the depot),
    // so the ng bitset needs numClientes + 1 positions.
    if(instVrpTw_.numClientes + 1 > NumMaxCust)
    {
        PRINT_DEBUG("",
                    "ERRO; Const NumMaxCust(" << NumMaxCust << ") < NumCust + 1("
                                              << instVrpTw_.numClientes + 1 << ")\n\t");
        throw "ERRO";
    }

    instVrpTw = &instVrpTw_;
    double numSteps = 10.0; // 20 // 10

    if(const char *e = std::getenv("SPPRC_ADAPTIVE_RC"))
        AdaptiveRcBucketsG = std::string(e) != "0";
    if(const char *e = std::getenv("SPPRC_RC_PRINT"))
        PrintRcBucketsG = std::string(e) == "1";

    vetStepSize[0].stepSize = 500.0; // 200
    vetStepSize[0].start = -1000;       // -500
    vetStepSize[0].end = 1000;          // 500

    std::printf("instVrpTw->capVeic: %d\n", instVrpTw->capVeic);

    vetStepSize[1].stepSize = instVrpTw->capVeic / numSteps; // 50
    vetStepSize[1].start = 0;
    vetStepSize[1].end = (FloatType)instVrpTw->capVeic+1;

    labelingDataForward = LabelingAlgorithmNS::LabelingData(
        vetStepSize, 2, instVrpTw->numClientes + 1, vetMaxResouces);
    labelingDataForward.matDist = instVrpTw->matDist;

    labelingDataBackward = LabelingAlgorithmNS::LabelingData(
        vetStepSize, 2, instVrpTw->numClientes + 1, vetMaxResouces);
    labelingDataBackward.matDist = instVrpTw->matDist;
    labelingDataBackward.rank1Transposed = true;   // backward run = transposed graph

    vetMatResCostForward = Vet3D_ResCost(instVrpTw->numClientes + 1, instVrpTw->numClientes + 1, 2);
    vetMatResCostForward.setVal(0.0);

    vetMatResCostBackward =
        Vet3D_ResCost(instVrpTw->numClientes + 1, instVrpTw->numClientes + 1, 2);
    vetMatResCostBackward.setVal(0.0);

    double val = vetStepSize[0].start;
    std::printf("Resorce 0: %d\n", labelingDataForward.vetNumSteps(0));
    std::printf("\nResorce 1: %d\n", labelingDataForward.vetNumSteps(0));
    std::printf("start: %f\n", vetStepSize[0].start);

    for(int i=0; i < labelingDataForward.vetNumSteps(0); ++i)
    {
        std::cout<<"["<<val<<";"<<val+vetStepSize[0].stepSize<<") ";
        val += vetStepSize[0].stepSize;
    }

    std::cout<<"\n\n";

    std::printf("\nResorce 1: %d\n", labelingDataForward.vetNumSteps(1));
    std::printf("start: %f\n", vetStepSize[1].start);

    val = vetStepSize[1].start;
    for(int i=0; i < labelingDataForward.vetNumSteps(1); ++i)
    {
        std::cout<<"["<<val<<";"<<val+vetStepSize[1].stepSize<<") ";
        val += vetStepSize[1].stepSize;
    }

    const int dest = instVrpTw->numClientes;   // copy of the depot

    for(int i = 0; i < instVrpTw->numClientes + 1; ++i)
    {
        for(int j = 0; j < (instVrpTw->numClientes + 1); ++j)
        {
            if(i == j)
                continue;

            // vetClieDem has only numClientes entries (0..numClientes-1).
            // The destination node (dest == numClientes) is a copy of the depot,
            // so it has no demand of its own.
            const FloatType demJ = (j == dest) ? (FloatType)0.0
                                               : (FloatType)instVrpTw->vetClieDem[j];

            vetMatResCostForward.get(i, j, 1)  = demJ;
            vetMatResCostBackward.get(j, i, 1) = demJ;
        }
    }

    // Same size as vetMatResCostForward; filled on every heuristic call.
    vetMatResCostForwardHeur =
        Vet3D_ResCost(instVrpTw->numClientes + 1, instVrpTw->numClientes + 1, 2);

    // Completion bound of the exact pricing and of the arc fixing.
    matDpColuna = EigenMatrixRowD(instVrpTw->numClientes + 1, instVrpTw->capVeic + 1);
    matDpHeur   = EigenMatrixRowD(instVrpTw->numClientes + 1, instVrpTw->capVeic + 1);

    // Bidirectional labeling (backward run). Resource 1 is copied from the forward
    // graph (demand of the head) and never changes; resource 0 is set on every exact
    // call by updateVetMatResCostBackward().
    vetMatResCostTransposed =
        Vet3D_ResCost(instVrpTw->numClientes + 1, instVrpTw->numClientes + 1, 2);
    vetMatResCostTransposed.copy(vetMatResCostForward);
    matDpBackward = EigenMatrixRowD(instVrpTw->numClientes + 1, instVrpTw->capVeic + 1);

    vetVetResBound = LabelingAlgorithmNS::MatBoundRes(instVrpTw->numClientes + 1, 2);

    Bound bound0;
    bound0.lowerBound = -std::numeric_limits<FloatType>::infinity();
    bound0.upperBound = std::numeric_limits<FloatType>::infinity();

    Bound bound1;
    bound1.lowerBound = 0;
    bound1.upperBound = (FloatType)instVrpTw->capVeic;

    for(int i = 0; i < instVrpTw->numClientes + 1; ++i)
    {
        vetVetResBound(i, 0) = bound0;
        vetVetResBound(i, 1) = bound1;
    }

    ngSet = NgSet(instVrpTw->numClientes + 1, NgSetSizeG);
    ngSet.setNgSets(instVrpTw->matDist);
    ngSet.active = true;
}

VrpTW_DecompLabelingNS::VrpLabelingSubProb::VrpLabelingSubProb()
{
}

bool VrpTW_DecompLabelingNS::VrpLabelingSubProb::checkEnumeratedRoutesFinal(
    Eigen::RowVectorXd &vetRowPi)
{
    return false;

    cleanVetRouteG();
    std::cout << "Start checkEnumeratedRoutes\n\n";
    int  t = 0;
    bool ret = false;
    for(const Route &route : routeHash)
    {
        FloatType redCost = computeReducedCost(route, vetRowPi);
        if(t < 10)
            std::cout << redCost << "\n";
        t += 1;
        if(redCost < -TolObjSubProb)
        {
            std::cout << "Route(" << route.vetRoute << ") have a NEGATIVE(" << redCost
                      << ") reduced cost!\n";
            if(redCost <= -1.0)
            {
                addToVetRoutesG(route.vetRoute);
                ret = true;
            }
        }
    }

    return ret;
}

// Reduced costs of the transposed graph (resource 0 of vetMatResCostTransposed), from
// vetMatResCostForward. Nodes: 0 = source (depot), 1..n-1 = customers, n = destination
// (depot copy). A path 0 -> v -> ... -> n here is a route suffix read backwards.
void VrpTW_DecompLabelingNS::VrpLabelingSubProb::updateVetMatResCostBackward()
{
    const int n = instVrpTw->numClientes;          // dest = n

    // Customer arcs: (i, j) here is (j, i) in the forward graph.
    for(int i = 1; i < n; ++i)
    {
        for(int j = 1; j < n; ++j)
        {
            if(i == j)
                continue;

            vetMatResCostTransposed.get(i, j, 0) = vetMatResCostForward(j, i, 0);
        }
    }

    for(int i = 1; i < n; ++i)
    {
        // First arc of the backward path: forward arc (i, depot) = (i, dest).
        vetMatResCostTransposed.get(0, i, 0) = vetMatResCostForward(i, n, 0);
        // Last arc of the backward path: forward arc (depot, i) = (0, i).
        vetMatResCostTransposed.get(i, n, 0) = vetMatResCostForward(0, i, 0);
        // Arcs into the source are never used.
        vetMatResCostTransposed.get(i, 0, 0) = InfFloatType;
    }

    // Empty route (source -> destination): same arc in both directions.
    vetMatResCostTransposed.get(0, n, 0) = vetMatResCostForward(0, n, 0);
}

// Merge of the bidirectional labeling.
//
// Forward label F at u: path 0 -> ... -> u, load(F) includes d_u. Backward label B at v:
// path v -> ... -> depot (built on the transposed graph), load(B) includes d_v. Through
// the arc (u, v) they give the route 0 ... u v ... 0 with
//     rc = rc(F) + c(u, v) + rc(B),   load = load(F) + load(B) <= Q.
// ng: the memories must not share a customer (this also excludes v in F and u in B).
//
// Completeness (every elementary route is found or dominated): for a route, let u be the
// last customer whose prefix load is <= splitLoad (u = 0, the start label, if the first
// customer alone is above it) and v the next one. The prefix up to u was extended (load
// <= splitLoad), so F exists (or a label that dominates it). The suffix from v exists in
// the backward run: its parent has load = total - (prefix load up to v) < Q - splitLoad
// = splitLoad (split at Q/2), so the parent was extended. Routes whose load stays <=
// splitLoad up to the last customer are found by the forward run itself.
// Dominance keeps this true: a dominating label has lower or equal rc and load and an
// ng memory contained in the dominated one, so the same join stays feasible.
//
// So only the forward labels with load <= splitLoad are joined (they are the closed
// ones; the others were kept but not extended), with every backward label.
int VrpTW_DecompLabelingNS::VrpLabelingSubProb::mergeBidirectional(
    FloatType                        splitLoad,
    int                              numSolForward,
    const Eigen::VectorX<FloatType> &vetRedCostForward,
    int                             *vetRoutesOut,
    int                             &sizeVetRoutesOut,
    ArrayReducedCost                &vetRedCost)
{
    const int    n   = instVrpTw->numClientes;     // nodes 0..n-1, dest = n
    const int    Q   = instVrpTw->capVeic;
    const int    K   = NumMaxSolSubProb;
    const double inf = std::numeric_limits<double>::infinity();

    LabelingData &lF = labelingDataForward;
    LabelingData &lB = labelingDataBackward;
    const int numI = lF.vetNumSteps(0);
    const int numJ = lF.vetNumSteps(1);
    const int nCuts = lF.sizeVetRank1Cut;

    // 1. Backward labels per customer v, sorted by reduced cost, and
    //    bestB(v, r) = best reduced cost of a backward label at v with load <= r.
    struct BackLabel
    {
        double       rc;
        int          load;
        const Label *label;
    };
    static std::vector<std::vector<BackLabel>> vetBack;
    static EigenMatrixRowD                     bestB;
    vetBack.resize(n);
    bestB.resize(n, Q + 1);
    bestB.setConstant(inf);

    for(int v = 1; v < n; ++v)
    {
        std::vector<BackLabel> &list = vetBack[v];
        list.clear();

        for(int i = 0; i < numI; ++i)
        {
            for(int j = 0; j < numJ; ++j)
            {
                // Open buckets (labels above the split, never extended) and closed ones.
                for(const Bucket *bucket : {&lB.vetMatBucketForward[v].mat(i, j),
                                            &lB.vetMatBucketForwardClosed[v].mat(i, j)})
                {
                    for(int t = 0; t < bucket->sizeVetPtrLabel; ++t)
                    {
                        const Label *label = bucket->vetPtrLabel[t];
                        if(!label || !label->active)
                            continue;

                        const int load = (int)std::lround(label->vetResources[1]);
                        if(load > Q)
                            continue;

                        const double rc = label->vetResources[0];
                        list.push_back({rc, load, label});
                        bestB(v, load) = std::min(bestB(v, load), rc);
                    }
                }
            }
        }

        std::sort(list.begin(), list.end(),
                  [](const BackLabel &a, const BackLabel &b) { return a.rc < b.rc; });

        for(int r = 1; r <= Q; ++r)
            bestB(v, r) = std::min(bestB(v, r), bestB(v, r - 1));
    }

    // 2. G(u, R) = min over v of c(u, v) + bestB(v, R): best completion of a forward
    //    label at u with remaining capacity R (skips whole forward labels).
    static EigenMatrixRowD G;
    G.resize(n, Q + 1);
    G.setConstant(inf);
    for(int u = 0; u < n; ++u)
    {
        for(int v = 1; v < n; ++v)
        {
            if(v == u)
                continue;
            const double c = vetMatResCostForward(u, v, 0);
            if(c == InfFloatType)
                continue;
            for(int r = 0; r <= Q; ++r)
                G(u, r) = std::min(G(u, r), c + bestB(v, r));
        }
    }

    // 3. Candidate routes: the forward run's own routes, then the joins. Kept: the K
    //    best distinct routes; once there are K of them, the K-th reduced cost is the
    //    threshold a new join must beat.
    struct Candidate
    {
        double           rc;
        std::vector<int> route;    // 0 c1 ... ck 0
    };
    static std::vector<Candidate> cands;
    cands.clear();
    double threshold = -TolObjSubProb;

    auto compact = [&]()
    {
        std::sort(cands.begin(), cands.end(),
                  [](const Candidate &a, const Candidate &b) { return a.rc < b.rc; });
        std::vector<Candidate>       kept;
        std::set<std::vector<int>>   seen;
        for(Candidate &c : cands)
        {
            if((int)kept.size() == K)
                break;
            if(seen.insert(c.route).second)
                kept.push_back(std::move(c));
        }
        cands.swap(kept);
        if((int)cands.size() == K)
            threshold = std::min(threshold, cands.back().rc);
    };

    // Forward routes (already complete): numSolForward routes, each 0 ... 0.
    {
        int pos = 0;
        for(int k = 0; k < numSolForward && pos < sizeVetRoutesOut; ++k)
        {
            int end = pos + 1;
            while(end < sizeVetRoutesOut && vetRoutesOut[end] != 0)
                ++end;
            cands.push_back({(double)vetRedCostForward[k],
                             std::vector<int>(vetRoutesOut + pos, vetRoutesOut + end + 1)});
            pos = end + 1;
        }
    }

    std::vector<int> route;
    auto buildRoute = [&](const Label *F, const Label *B)
    {
        route.clear();
        for(const Label *l = F; l; l = l->ptrLabel)      // u ... 0
            route.push_back(l->cust);
        std::reverse(route.begin(), route.end());        // 0 ... u
        for(const Label *l = B; l; l = l->ptrLabel)      // v ... 0
            route.push_back(l->cust);
    };

    for(int u = 0; u < n; ++u)
    {
        for(int i = 0; i < numI; ++i)
        {
            for(int j = 0; j < numJ; ++j)
            {
                const Bucket &bucket = lF.vetMatBucketForwardClosed[u].mat(i, j);
                for(int t = 0; t < bucket.sizeVetPtrLabel; ++t)
                {
                    const Label *F = bucket.vetPtrLabel[t];
                    if(!F || !F->active || F->vetResources[1] > splitLoad)
                        continue;

                    const int R = Q - (int)std::lround(F->vetResources[1]);
                    if(R < 0)
                        continue;

                    const double rcF = F->vetResources[0];
                    if(rcF + G(u, R) >= threshold)
                        continue;

                    for(int v = 1; v < n; ++v)
                    {
                        if(v == u)
                            continue;
                        const double c = vetMatResCostForward(u, v, 0);
                        if(c == InfFloatType)
                            continue;

                        const double base = rcF + c;
                        if(base + bestB(v, R) >= threshold)
                            continue;

                        for(const BackLabel &b : vetBack[v])
                        {
                            if(base + b.rc >= threshold)
                                break;                // sorted by reduced cost
                            if(b.load > R)
                                continue;

                            auto common = F->bitSetNg & b.label->bitSetNg;
                            common.reset(0);
                            common.reset(n);
                            if(common.any())
                                continue;

                            // Rank-1 cuts: a cut with an odd counter on both sides
                            // reaches 2 across the arc (u, v) -> one more penalty, if
                            // (u, v) is in its memory (else the counter is reset there).
                            // Penalties >= 0, so bestB / G / the sort stay valid bounds.
                            double rc = base + b.rc;
                            if(nCuts > 0)
                            {
                                const auto both = F->rank1State & b.label->rank1State &
                                                  lF.keepArc(u, v);
                                if(both.any())
                                {
                                    for(int c = 0; c < nCuts; ++c)
                                        if(both[c])
                                            rc += lF.vetRank1Cut[c].penalty;
                                }
                            }
                            // General cuts: counters reaching d across (u, v)
                            rc += rank1JoinPenalty45(*F, *b.label, u, v, lF);
                            if(rc >= threshold)
                                continue;

                            buildRoute(F, b.label);
                            cands.push_back({rc, route});
                            if((int)cands.size() >= 4 * K)
                                compact();
                        }
                    }
                }
            }
        }
    }

    compact();

    // 4. Output.
    int next = 0;
    int num  = 0;
    for(const Candidate &c : cands)
    {
        if(next + (int)c.route.size() > NumMaxSolSubProb * NumMaxRoute)
            break;
        for(int node : c.route)
            vetRoutesOut[next++] = node;
        vetRedCost[num] = c.rc;
        ++num;
    }
    sizeVetRoutesOut = next;

    if(PrintIterInfoG)
        std::printf("merge: %d forward routes, %d routes returned, best rc %.6f\n",
                    numSolForward, num, num > 0 ? cands[0].rc : 0.0);

    return num;
}

int VrpTW_DecompLabelingNS::VrpLabelingSubProb::resolveSubProb(
    const Eigen::VectorXd        &vetC,
    Eigen::RowVectorXd           &vetRowPi,
    int                           itCG,
    bool                         &custoRedNeg,
    void                         *data,
    const int                     iniConv,
    int                           indSubProb,
    Eigen::VectorXd              &vetCooefRestConv,
    const std::pair<int, int>    &pairSubProb,
    Eigen::MatrixXd              &matColX,
    int                          &numSol,
    ArrayReducedCost			 &vetRedCost,
    double                        constPiValue,
    const VectorI                &vetVar0,
    const VectorI                &vetVar1,
    bool                          exact)
{
    static Eigen::VectorXd vetDist(instVrpTw->numClientes + 1);
    Eigen::VectorXd       *ptrVetDist = nullptr; //&vetDist;
    vetDist.setConstant(-MaxFloatType);

    {

        minDistG = std::numeric_limits<FloatType>::max();
        maxDistG = std::numeric_limits<FloatType>::min();
    }

    static Eigen::VectorX<FloatType> vetRedCostFT(NumMaxSolSubProb);

    for(int i = 0; i < instVrpTw->numClientes; ++i)
    {
        for(int j = 0; j < instVrpTw->numClientes; ++j)
        {
            if(i == j)
                continue;

            FloatType value0 = 0.0;

            FloatType dual = 0.0;
            if(j != 0)
                dual = (FloatType)vetRowPi[j];

            value0 = -dual;

            {
                value0 += (FloatType)instVrpTw->matDist(i, j); // - (FloatType)vetRowPi[j];
            }

            vetMatResCostForward.get(i, j, 0) = value0;
            vetMatResCostBackward.get(i, j, 0) = value0;
        }

        if(i != 0)
        {

            FloatType value = 0.0;

            value = (FloatType)instVrpTw->matDist(i, 0);

            vetMatResCostForward.get(i, instVrpTw->numClientes, 0) = value;
            vetMatResCostBackward.get(i, instVrpTw->numClientes, 0) = value;
        }
    }

    for(int i = 0; i < instVrpTw->numClientes; ++i)
    {
        if(!doubleEqual(vetMatResCostBackward(0, i, 0), vetMatResCostForward(0, i, 0)))
        {
            std::cout << "backward(" << vetMatResCostBackward(0, i, 0) << ") != forward("
                      << vetMatResCostForward(0, i, 0) << ")\n";
            exit(-1);
        }
    }

    for(int varId : vetVar0)
    {
        int i = varId / instVrpTw->numClientes;
        int j = varId % instVrpTw->numClientes;

        if(j == 0)
            j = instVrpTw->numClientes;

        vetMatResCostForward.get(i, j, 0) = std::numeric_limits<FloatType>::infinity();
    }

    std::set<int> setI;
    int           t = 0;

    int       it = 0;
    FloatType maxDist;

    ngSet.active = true;
    numSol = 0;

    exactLabelingG = false;

    G_numRecDominance = 2;

    if(!exact)
    {
        for(int i = 1; i <= 2; i += 1)
        {
            if(PrintIterInfoG)
                std::cout << i << ": ";
            matColX.setZero();

            it += 1;
            if(custoRedNeg && numSol >= NumMaxSolSubProb) // 20
                break;
        }
    }

    if(!custoRedNeg || numSol < NumMaxSolSubProb)
    {
        matColX.setZero();
    }

    if(!custoRedNeg)
    {
        G_numRecDominance = 2;

        matColX.setZero();
    }

    if(!custoRedNeg)
    {
        if(checkEnumeratedRoutesFinal(vetRowPi))
        {
            PRINT_EXIT();
        }
    }

    vetCooefRestConv[0] = 1;

    if(PrintIterInfoG)
        std::cout << "*************\n\n";

    for(int i = 0; i < numSol; ++i)
        vetRedCost[i] = (double)vetRedCostFT[i];

    return 0;
}

void VrpTW_DecompLabelingNS::VrpLabelingSubProb::
    loadReducedCostsColuna(const double *vetReducedCostInput)
{
    const int n = instVrpTw->numClientes;          // nodes 0..n-1, dest = n

    for(int i = 0; i < n; ++i)
    {
        for(int j = 0; j < n; ++j)
        {
            int k = getIndex(i, j, n);
            vetMatResCostForward.get(i, j, 0) = vetReducedCostInput[k];
        }
    }

    // Arc (i, 0) of Coluna is the arc (i, dest) of the labeling.
    for(int i = 1; i < n; ++i)
    {
        int k = getIndex(i, 0, n);
        vetMatResCostForward.get(i, n, 0) = vetReducedCostInput[k];
    }
}

/// Reduced-cost arc fixing, Pecin et al. (2017), Algorithm 6: a full exact forward run and a
/// full exact backward run (forward labeling on the transposed graph), both with the rank-1
/// cuts of the last pricing call, then for every arc (u, v) the labels are concatenated:
///     arcMin(u, v) = min over F at u, B at v of rc(F) + c̄(u, v) + rc(B) + rank-1 join penalty
/// with the join rules of mergeBidirectional (load(F) + load(B) <= Q, disjoint ng memories,
/// one more penalty per cut with an odd counter on both sides). Labels are pruned only when
/// rc(L) + completion bound >= gap, so arcMin(u, v) is the exact minimum reduced cost of the
/// (bidirectional ng-) routes through (u, v) when it is < gap, and InfFloatType otherwise.
/// These routes include every elementary route, so removing an arc with arcMin > gap is
/// valid (decided by the caller). Returns the minimum route reduced cost (forward run).
double VrpTW_DecompLabelingNS::VrpLabelingSubProb::
    fixArcsColuna(const double *vetReducedCostInput, double gap, double *vetArcMinOut)
{
    const int    n   = instVrpTw->numClientes;     // nodes 0..n-1, dest = n
    const int    Q   = instVrpTw->capVeic;
    const double inf = std::numeric_limits<double>::infinity();

    loadReducedCostsColuna(vetReducedCostInput);

    // Rank-1 cuts: the ones loaded by the last setRank1Cuts call, which belong to the same
    // duals as vetReducedCostInput (Coluna/model.jl loads both in the same pricing callback
    // and fixes right after column generation). Copied to the backward data as in the
    // exact pricing.
    LabelingData &lF = labelingDataForward;
    LabelingData &lB = labelingDataBackward;
    lF.updateRank1CutsData();
    for(int c = 0; c < lF.sizeVetRank1Cut; ++c)
        lB.vetRank1Cut[c] = lF.vetRank1Cut[c];
    lB.sizeVetRank1Cut = lF.sizeVetRank1Cut;
    for(int c = 0; c < lF.sizeVetRank1Cut45; ++c)
        lB.vetRank1Cut45[c] = lF.vetRank1Cut45[c];
    lB.sizeVetRank1Cut45 = lF.sizeVetRank1Cut45;
    lB.updateRank1CutsData();
    const int nCuts = lF.sizeVetRank1Cut;

    // Completion bounds of both directions (pruning at the gap).
    int capacityGcd = 1;
    getDistLowerBound(vetMatResCostForward, n, vetVetResBound, matDpColuna, capacityGcd);
    matDpColunaValid = true;
    matDpColunaGcd   = capacityGcd;

    updateVetMatResCostBackward();
    int capacityGcdBackward = 1;
    getDistLowerBound(vetMatResCostTransposed, n, vetVetResBound, matDpBackward,
                      capacityGcdBackward);

    static ArcFixingData fixingF, fixingB;
    for(ArcFixingData *f : {&fixingF, &fixingB})
    {
        f->gap = (FloatType)gap;
        f->matArcMin.setConstant(n + 1, n + 1, InfFloatType);   // filled, not used
        f->minRouteRc = InfFloatType;
    }

    static Eigen::VectorX<FloatType> vetRedCostFT(NumMaxSolSubProb);
    static int vetRoutesDummy[NumMaxSolSubProb * NumMaxRoute];   // nothing is written
    int        sizeRoutesDummy = 0;
    int        numSol = 0;
    FloatType  maxDist;

    // 1. Full forward run (no split load).
    bidirectionalAlgorithm(2, n + 1, vetMatResCostForward, vetMatResCostBackward,
                           vetVetResBound, n, ngSet, lF, numSol,
                           MaxInt,                  // no label limit per bucket
                           true, maxDist, vetRedCostFT,
                           true,                    // exact: never stops early
                           LabelingAlgorithmNS::AlgForward, true, &matDpColuna, 1.0,
                           vetRoutesDummy, sizeRoutesDummy, Q, capacityGcd,
                           nullptr, &fixingF);

    // 2. Full backward run: forward labeling on the transposed graph; keeps the forward
    //    labels alive (resetLabelPool = false).
    sizeRoutesDummy = 0;
    bidirectionalAlgorithm(2, n + 1, vetMatResCostTransposed, vetMatResCostTransposed,
                           vetVetResBound, n, ngSet, lB, numSol,
                           MaxInt, true, maxDist, vetRedCostFT, true,
                           LabelingAlgorithmNS::AlgForward, true, &matDpBackward, 1.0,
                           vetRoutesDummy, sizeRoutesDummy, Q, capacityGcdBackward,
                           nullptr, &fixingB,
                           true,
                           false);                  // keep the forward labels

    // 3. Labels of each customer, sorted by reduced cost.
    struct LabelRc
    {
        double       rc;
        int          load;
        const Label *label;
    };
    static std::vector<std::vector<LabelRc>> vetF, vetB;
    vetF.resize(n);
    vetB.resize(n);
    const int numI = lF.vetNumSteps(0);
    const int numJ = lF.vetNumSteps(1);

    auto collect = [&](LabelingData &lData, int v, std::vector<LabelRc> &list)
    {
        list.clear();
        for(int i = 0; i < numI; ++i)
            for(int j = 0; j < numJ; ++j)
                for(const Bucket *bucket : {&lData.vetMatBucketForward[v].mat(i, j),
                                            &lData.vetMatBucketForwardClosed[v].mat(i, j)})
                    for(int t = 0; t < bucket->sizeVetPtrLabel; ++t)
                    {
                        const Label *label = bucket->vetPtrLabel[t];
                        if(!label || !label->active)
                            continue;
                        const int load = (int)std::lround(label->vetResources[1]);
                        if(load > Q)
                            continue;
                        list.push_back({(double)label->vetResources[0], load, label});
                    }
        std::sort(list.begin(), list.end(),
                  [](const LabelRc &a, const LabelRc &b) { return a.rc < b.rc; });
    };

    for(int v = 1; v < n; ++v)
    {
        collect(lF, v, vetF[v]);
        collect(lB, v, vetB[v]);
    }

    // minB[v] = best backward reduced cost at v (any load): early break of the F loop.
    static std::vector<double> minB;
    minB.assign(n, inf);
    for(int v = 1; v < n; ++v)
        if(!vetB[v].empty())
            minB[v] = vetB[v].front().rc;

    // 4. Concatenation. Only values < gap matter (the caller removes arc a if
    //    arcMin(a) > gap): every search starts with gap as its bound.
    static EigenMatrixRowD arcMin;
    arcMin.setConstant(n + 1, n + 1, inf);
    const double limit = gap;

    // Depot arcs: (0, v) is the first arc of a route -> only the backward label at v;
    // (u, dest) the last one -> only the forward label at u.
    for(int v = 1; v < n; ++v)
    {
        const double c0 = vetMatResCostForward(0, v, 0);
        if(c0 != InfFloatType && !vetB[v].empty() && c0 + vetB[v].front().rc < limit)
            arcMin(0, v) = c0 + vetB[v].front().rc;

        const double cEnd = vetMatResCostForward(v, n, 0);
        if(cEnd != InfFloatType && !vetF[v].empty() && vetF[v].front().rc + cEnd < limit)
            arcMin(v, n) = vetF[v].front().rc + cEnd;
    }

    // Customer arcs (u, v).
    for(int u = 1; u < n; ++u)
    {
        for(int v = 1; v < n; ++v)
        {
            if(v == u)
                continue;
            const double c = vetMatResCostForward(u, v, 0);
            if(c == InfFloatType || vetB[v].empty())
                continue;

            double best = limit;
            for(const LabelRc &f : vetF[u])
            {
                const double base = f.rc + c;
                if(base + minB[v] >= best)
                    break;                          // F sorted by reduced cost
                const int R = Q - f.load;

                for(const LabelRc &b : vetB[v])
                {
                    double rc = base + b.rc;
                    if(rc >= best)
                        break;                      // B sorted by reduced cost
                    if(b.load > R)
                        continue;

                    auto common = f.label->bitSetNg & b.label->bitSetNg;
                    common.reset(0);
                    common.reset(n);
                    if(common.any())
                        continue;

                    if(nCuts > 0)
                    {
                        const auto both = f.label->rank1State & b.label->rank1State &
                                          lF.keepArc(u, v);   // join along (u, v)
                        if(both.any())
                        {
                            for(int k = 0; k < nCuts; ++k)
                                if(both[k])
                                    rc += lF.vetRank1Cut[k].penalty;
                        }
                    }
                    // General cuts: counters reaching d across (u, v)
                    rc += rank1JoinPenalty45(*f.label, *b.label, u, v, lF);
                    if(rc >= best)
                        continue;
                    best = rc;
                }
            }

            if(best < limit)
                arcMin(u, v) = best;
        }
    }

    // Back to Coluna's indexing: arc (i, dest) is (i, 0).
    for(int i = 0; i < n; ++i)
    {
        for(int j = 0; j < n; ++j)
        {
            const int jj = (j == 0) ? n : j;
            vetArcMinOut[getIndex(i, j, n)] =
                (i == j || (i == 0 && j == 0)) ? InfDouble : (double)arcMin(i, jj);
        }
    }

    fflush(stdout);
    std::cout.flush();

    return (double)fixingF.minRouteRc;
}

int VrpTW_DecompLabelingNS::VrpLabelingSubProb::
    resolveSubProbColuna(double 		  *vetReducedCostInput,
                         int              *vetRoutesOut,
                         int              &sizeVetRoutesOut,
                         ArrayReducedCost &vetRedCost,
                         bool			   exact,
                         bool             &complete)
{
    // A heuristic result is never complete; the exact call sets it below.
    complete = !exact;

    // Adaptive reduced-cost buckets: every RcBucketEvery calls, the range follows the label
    // reduced costs seen since the last update (forward and backward data separately).
    static int numPricingCalls = 0;
    if(AdaptiveRcBucketsG && ++numPricingCalls % RcBucketEvery == 0)
    {
        labelingDataForward.adaptRcBuckets();
        labelingDataBackward.adaptRcBuckets();
    }

    static Eigen::VectorX<FloatType> vetRedCostFT(NumMaxSolSubProb);
    EigenMatrixRowD       *ptrMatDp = &matDpColuna;

    loadReducedCostsColuna(vetReducedCostInput);

    // Load Rank1 Cuts ...
    labelingDataForward.updateRank1CutsData();

    // Bidirectional: the backward run (transposed graph, same customer ids) uses the
    // same cuts. The SR rule with vertex memory is symmetric (coef = sum over the
    // maximal runs of memory vertices of floor(|S in run| / 2)), so the backward
    // labels charge their penalties the same way; the merge adds one more penalty for
    // each cut with the bit set in both labels.
    if(BidirExactBackwardRun)
    {
        LabelingData &lF = labelingDataForward;
        LabelingData &lB = labelingDataBackward;
        for(int c = 0; c < lF.sizeVetRank1Cut; ++c)
            lB.vetRank1Cut[c] = lF.vetRank1Cut[c];
        lB.sizeVetRank1Cut = lF.sizeVetRank1Cut;
        for(int c = 0; c < lF.sizeVetRank1Cut45; ++c)
            lB.vetRank1Cut45[c] = lF.vetRank1Cut45[c];
        lB.sizeVetRank1Cut45 = lF.sizeVetRank1Cut45;
        lB.updateRank1CutsData();
    }

    // The completion bound is computed only for the exact labeling: it is
    // expensive (O(n^2 * Q)) and the heuristic does not need it.
    int capacityGcd = 1;
    if(exact && ExactUseCompletionBound)
    {
        getDistLowerBound(vetMatResCostForward, instVrpTw->numClientes, vetVetResBound,
                          matDpColuna, capacityGcd);
        matDpColunaValid = true;
        matDpColunaGcd   = capacityGcd;
    }
    else
        ptrMatDp = nullptr;

    int numSol;
    FloatType maxDist;

    if(!exact)
    {
        // Reduced graph for the heuristic: every customer keeps only its
        // HeurNumBestArcs cheapest arcs to other customers. The copy keeps
        // resource 1 (demands), arcs out of the depot and arcs to the destination.
        const int n = instVrpTw->numClientes;          // nodes 0..n-1, dest = n
        vetMatResCostForwardHeur.copy(vetMatResCostForward);

        if(HeurNumBestArcs > 0 && HeurNumBestArcs < (n - 2))
        {
            static std::vector<std::pair<FloatType, int>> vetCand;

            for(int i = 1; i < n; ++i)
            {
                vetCand.clear();
                for(int j = 1; j < n; ++j)
                {
                    if(j == i)
                        continue;

                    const FloatType c = vetMatResCostForward(i, j, 0);
                    if(c != InfFloatType)               // skip arcs removed by branching
                        vetCand.emplace_back(c, j);
                }

                if((int)vetCand.size() <= HeurNumBestArcs)
                    continue;

                // The HeurNumBestArcs cheapest arcs end up in [0, HeurNumBestArcs).
                std::nth_element(vetCand.begin(),
                                 vetCand.begin() + HeurNumBestArcs,
                                 vetCand.end());

                for(size_t t = HeurNumBestArcs; t < vetCand.size(); ++t)
                    vetMatResCostForwardHeur.get(i, vetCand[t].second, 0) = InfFloatType;
            }
        }

        // Without a reduced graph, the "reduced" stages already run on the full
        // graph, so the full-graph stages would only repeat work: skip them.
        const bool reducedGraphActive = (HeurNumBestArcs > 0 && HeurNumBestArcs < (n - 2));

        int stageId = 0;
        const Vet3D_ResCost *boundGraph = nullptr;   // graph of matDpHeur (this call)
        int                  boundGcd   = 1;         // its capacity divisor
        for(const HeurStage &stage : HeurStages)
        {
            ++stageId;

            if(!stage.reducedGraph && !reducedGraphActive)
                continue;

            const Vet3D_ResCost &graph =
                stage.reducedGraph ? vetMatResCostForwardHeur : vetMatResCostForward;

            // Completion bound of the heuristic (see HeurCompletionBound).
            ptrMatDp    = nullptr;
            capacityGcd = 1;
            if(HeurCompletionBound == 1)
            {
                if(boundGraph != &graph)
                {
                    getDistLowerBound(graph, instVrpTw->numClientes, vetVetResBound,
                                      matDpHeur, boundGcd);
                    boundGraph = &graph;
                }
                capacityGcd = boundGcd;
                ptrMatDp    = &matDpHeur;
            }
            else if(HeurCompletionBound == 2 && matDpColunaValid)
            {
                ptrMatDp    = &matDpColuna;
                capacityGcd = matDpColunaGcd;
            }

            bool reducedCostNeg =
            bidirectionalAlgorithm(2,
                                   (instVrpTw->numClientes + 1),
                                   graph,
                                   vetMatResCostBackward,
                                   vetVetResBound,
                                   instVrpTw->numClientes,
                                   ngSet,
                                   labelingDataForward,
                                   numSol,
                                   stage.labelsPerBucket,
                                   true,
                                   maxDist,
                                   vetRedCostFT,
                                   exact,
                                   typeLabel,
                                   true,
                                   ptrMatDp,
                                   1.0,
                                   vetRoutesOut,
                                   sizeVetRoutesOut,
                                   instVrpTw->capVeic,
                                   capacityGcd,
                                   nullptr,
                                   nullptr,
                                   stage.useNg);

            if(reducedCostNeg)
            {
                if(PrintIterInfoG)
                    std::printf("heuristic stage %d found %d columns\n", stageId, numSol);

                fflush(stdout);
                std::cout.flush();
                return numSol;
            }
        }

        sizeVetRoutesOut = 0;
        fflush(stdout);
        std::cout.flush();
        return 0;
    }

    // Bidirectional labeling (exact pricing): forward run up to the split load, backward
    // run (forward labeling on the transposed graph) up to the split load, then the merge
    // of the two writes the routes that go back to Coluna.
    const bool      bidirMerge = BidirExactBackwardRun && !BidirBackwardFullCheck;
    const FloatType splitLoad  = (FloatType)(BidirSplitFraction * instVrpTw->capVeic);
    const FloatType forwardStopLoad = bidirMerge ? splitLoad : (FloatType)InfFloatType;

    // Forward run.
    bidirectionalAlgorithm(2,
                           (instVrpTw->numClientes + 1),
                           vetMatResCostForward,
                           vetMatResCostBackward,
                           vetVetResBound,
                           instVrpTw->numClientes,
                           ngSet,
                           labelingDataForward,
                           numSol,
                           MaxInt,
                           true,
                           maxDist,
                           vetRedCostFT,
                           exact,
                           typeLabel,
                           true,
                           ptrMatDp,
                           1.0,
                           vetRoutesOut,
                           sizeVetRoutesOut,
                           instVrpTw->capVeic,      // full Q: only used by the matDp pruning
                           capacityGcd,
                           &complete,
                           nullptr,
                           true,
                           true,
                           // Bidirectional: stops extending at the split load (labels
                           // above it are kept, not extended); the merge below completes
                           // the routes. Otherwise (or in the check mode): full Q.
                           forwardStopLoad);

    if(BidirExactBackwardRun)
    {
        // Backward run (forward labeling on the transposed graph). Its own routes are
        // not used (scratch variables): the merge uses its labels, which stay alive in
        // labelingDataBackward (and the forward ones in labelingDataForward, since the
        // label pool is not reset).
        static Eigen::VectorX<FloatType> vetRedCostBackward(NumMaxSolSubProb);
        static std::vector<int>          vetRoutesBackward(NumMaxSolSubProb * NumMaxRoute);
        int       numSolBackward     = 0;
        int       sizeRoutesBackward = 0;
        bool      completeBackward   = false;
        FloatType maxDistBackward;

        updateVetMatResCostBackward();

        // Completion bound of the transposed graph (the forward matDp is not valid
        // here unless the reduced costs are symmetric). getDistLowerBound keeps the
        // demands and the capacity in static variables from its first call; they are
        // the same for both graphs.
        int capacityGcdBackward = 1;
        if(ExactUseCompletionBound)
            getDistLowerBound(vetMatResCostTransposed, instVrpTw->numClientes, vetVetResBound,
                              matDpBackward, capacityGcdBackward);

        // Labels with a load above this are kept but not extended.
        const FloatType backwardStopLoad =
            BidirBackwardFullCheck ? (FloatType)InfFloatType : splitLoad;

        bidirectionalAlgorithm(2,
                               (instVrpTw->numClientes + 1),
                               vetMatResCostTransposed,
                               vetMatResCostTransposed,
                               vetVetResBound,
                               instVrpTw->numClientes,
                               ngSet,
                               labelingDataBackward,
                               numSolBackward,           // scratch
                               MaxInt,
                               true,
                               maxDistBackward,          // scratch
                               vetRedCostBackward,       // scratch
                               exact,
                               typeLabel,
                               true,
                               ExactUseCompletionBound ? &matDpBackward : nullptr,
                               1.0,
                               vetRoutesBackward.data(), // scratch
                               sizeRoutesBackward,       // scratch
                               instVrpTw->capVeic,       // full Q: only used by the matDp pruning
                               capacityGcdBackward,
                               &completeBackward,        // scratch
                               nullptr,
                               true,
                               false,                    // keep the forward labels
                               backwardStopLoad);

        if(bidirMerge)
        {
            numSol   = mergeBidirectional(splitLoad, numSol, vetRedCostFT,
                                          vetRoutesOut, sizeVetRoutesOut, vetRedCost);
            complete = complete && completeBackward;
        }

        if(BidirBackwardFullCheck)
        {
            // Best route of each run (routes are written one after the other, each
            // as 0 c1 ... ck 0) and whether it visits a customer twice. ng-routes
            // with a cycle can differ between the two directions, so the runs must
            // agree only when the better route is elementary.
            auto best = [](const int *vet, int size, const Eigen::VectorX<FloatType> &rc,
                           int num, double &bestRc, bool &elementary)
            {
                bestRc = 0.0;
                elementary = true;
                if(num <= 0)
                    return;

                int bestK = 0;
                for(int k = 1; k < num; ++k)
                    if(rc[k] < rc[bestK])
                        bestK = k;
                bestRc = rc[bestK];

                int k = -1, pos = 0;
                std::vector<int> route;
                while(pos < size)
                {
                    // Route starts at a 0; it ends at the next 0.
                    int end = pos + 1;
                    while(end < size && vet[end] != 0)
                        ++end;
                    ++k;
                    if(k == bestK)
                    {
                        route.assign(vet + pos + 1, vet + end);
                        break;
                    }
                    pos = end + 1;
                }
                std::sort(route.begin(), route.end());
                elementary = std::adjacent_find(route.begin(), route.end()) == route.end();
            };

            double fwdRc, bwdRc;
            bool   fwdElem, bwdElem;
            best(vetRoutesOut, sizeVetRoutesOut, vetRedCostFT, numSol, fwdRc, fwdElem);
            best(vetRoutesBackward.data(), sizeRoutesBackward, vetRedCostBackward,
                 numSolBackward, bwdRc, bwdElem);

            const double tol = 1e-6;
            // A run is wrong if the other one found a better elementary route.
            const bool bug = (fwdElem && numSol > 0 && bwdRc > fwdRc + tol) ||
                             (bwdElem && numSolBackward > 0 && fwdRc > bwdRc + tol);
            const char *status = bug ? "MISMATCH"
                               : (std::abs(fwdRc - bwdRc) > tol ? "differ (ng cycle)" : "ok");

            std::printf("BIDIR check: %s; forward %d routes best %.6f%s, backward %d routes best %.6f%s\n",
                        status, numSol, fwdRc, fwdElem ? "" : " (cycle)",
                        numSolBackward, bwdRc, bwdElem ? "" : " (cycle)");
        }
    }

    fflush(stdout);
    std::cout.flush();

    return numSol;

}


void VrpTW_DecompLabelingNS::VrpLabelingSubProb::setTypeLabelToForward()
{
    typeLabel = LabelingAlgorithmNS::AlgForward;
}

void VrpTW_DecompLabelingNS::VrpLabelingSubProb::setTypeLabelToBackward()
{
    typeLabel = LabelingAlgorithmNS::AlgBackward;
}

void VrpTW_DecompLabelingNS::VrpLabelingSubProb::setTypeLabelToBidirectional()
{
    typeLabel = LabelingAlgorithmNS::AlgBidirectional;
}
