/*  *****************************************************************
 *  *****************************************************************
 *  File:    VrpTW_DecompLabeling.h
 *  Project: DW_Decomp
 *  Author:  Igor de Andrade Junqueira
 *  Date:    20/11/24
 *
 *  *****************************************************************
 *  *****************************************************************/

#ifndef DW_VRPTW_DECOMPLABELING_H
#define DW_VRPTW_DECOMPLABELING_H

#include "InstanceVRPTW.h"
#include "LabelingAlgorithm.h"
#include "Test.h"

extern "C"
{
#include <stdio.h>
}

constexpr int NumNodesMaxEnumerate = 15;

namespace VrpTW_DecompLabelingNS
{
// Linear index for a nxn matrix
inline __attribute__((always_inline))
int getIndex(int i, int j, int numClie)
{
    return i * numClie + j;
}

inline __attribute__((always_inline))
void reverseIndex(int index, int numClie, int &i, int &j)
{
    i = index / numClie;
    j = index % numClie;
}

// Reduced costs of the routes returned by a pricing call. resolveSubProbColuna resizes it to
// maxRoutes (default NumMaxSolSubProb) when it is smaller.
typedef Vector<double> ArrayReducedCost;

class VrpLabelingSubProb// : public DW_DecompNS::SubProb
{
  public:
    int                              numSubProb = 1;
    bool                             convConstIni = false;
    InstanceVRPTW_NS::InstanceVRPTW *instVrpTw = nullptr; // DON'T DELETE!
    // Forward
    Eigen::Vector<LabelingAlgorithmNS::Step, 2> vetStepSize;
    LabelingAlgorithmNS::LabelingData           labelingDataForward;
    LabelingAlgorithmNS::LabelingData           labelingDataBackward;
    LabelingAlgorithmNS::Vet3D_ResCost          vetMatResCostForward;
    LabelingAlgorithmNS::Vet3D_ResCost          vetMatResCostBackward;
    /// Same as vetMatResCostForward, but each customer keeps only its
    /// HeurNumBestArcs cheapest arcs (used by the heuristic labeling only).
    LabelingAlgorithmNS::Vet3D_ResCost          vetMatResCostForwardHeur;
    LabelingAlgorithmNS::MatBoundRes            vetVetResBound;
    LabelingAlgorithmNS::NgSet                  ngSet;

    LabelingAlgorithmNS::LabelingTypeAlg typeLabel = LabelingAlgorithmNS::AlgForward;
    TestNS::RouteHash                    routeHash;

    Vector<std::unique_ptr<LabelingAlgorithmNS::SortRoute>>
        vetSortRoute; // kepes all generated routes
    boost::unordered_multiset<LabelingAlgorithmNS::HashSortRoute>
        setSortRoute; // Kepes the hash of all route

    void setTypeLabelToForward();
    void setTypeLabelToBackward();
    void setTypeLabelToBidirectional();

    VrpLabelingSubProb();
    explicit VrpLabelingSubProb(InstanceVRPTW_NS::InstanceVRPTW     &instVrpTw,
                                double                               startDis,
                                LabelingAlgorithmNS::ArrayResources &vetMaxResouces);
    ~VrpLabelingSubProb() = default;

    int resolveSubProb(const Eigen::VectorXd	&vetC,
                       Eigen::RowVectorXd      	&vetRowPi,
                       int                       itCG,
                       bool                     &custoRedNeg,
                       void                     *data,
                       const int                 iniConv,
                       int                       indSubProb,
                       Eigen::VectorXd           &vetCooefRestConv,
                       const std::pair<int, int> &pairSubProb,
                       Eigen::MatrixXd           &matColX,
                       int                       &numSol,
                       ArrayReducedCost 	     &vetRedCost,
                       double                     constPiValue,
                       const VectorI             &vetVar0,
                       const VectorI             &vetVar1,
                       bool                       exact);

    /// Pricing for Coluna. maxRoutes = most routes returned; vetRoutesOut must hold
    /// maxRoutes * NumMaxRoute entries (enumeration, elementary routes:
    /// maxRoutes * min(NumMaxRoute, n + 2), n = numClientes); vetRedCost is resized.
    /// enumData != nullptr: route enumeration instead of pricing (exact must be true): every
    /// elementary route with reduced cost <= enumData->gap, one per set of customers, in a
    /// forward run (see LabelingAlgorithmNS::RouteEnumData). If a limit is exceeded,
    /// enumData->tooManyLabels / tooManyRoutes is set and no route is returned.
    int resolveSubProbColuna(double* 			vetReducedCostInput,
                             int*				vetRoutesOut,
                             int               &sizeVetRoutesOut,
                             ArrayReducedCost  &vetRedCost,
                             bool				exact,
                             bool              &complete,
                             int                maxRoutes = LabelingAlgorithmNS::NumMaxSolSubProb,
                             LabelingAlgorithmNS::RouteEnumData *enumData = nullptr);

    /// Route enumeration: completion bounds of the forward and backward enumeration runs,
    /// (customer, remaining load) in load units (capacity divisor 1); row n = destination.
    /// From full ng labelings pruned at the gap (buildEnumBounds), much tighter than matDp.
    EigenMatrixRowD matEnumBoundF, matEnumBoundB;
    /// matEnumBoundF(u, R) = best reduced cost of a route end u -> ... -> depot with load <= R
    /// (ng backward labels joined through an arc, or the arc back to the depot);
    /// matEnumBoundB(v, R) = best reduced cost of a route start depot -> ... -> u -> v with
    /// load <= R (ng forward labels). Each entry is also at least the matDp bound.
    void buildEnumBounds(FloatType gap, int capacityGcdF, int capacityGcdB);

    /// Route enumeration: ng-sets with every customer (elementary routes). Built on first use.
    LabelingAlgorithmNS::NgSet ngSetElementary;
    bool                       ngSetElementaryBuilt = false;

    /// Reduced cost of the route 0 custs[0] .. custs[k-1] 0 with the arc reduced costs
    /// reducedCosts (n x n, Coluna layout: (i, 0) = arc back to the depot) plus the
    /// penalties of the rank-1 cuts in labelingDataForward (updateRank1CutsData must have
    /// run), charged as in extendLabelForward (limited memory included).
    double routeReducedCost(const double *reducedCosts, const int *custs, int k);


    /// Completion bound (shared by the exact pricing and the arc fixing).
    EigenMatrixRowD matDpColuna;
    /// matDpColuna holds a bound (from the last exact call or arc fixing run) and its
    /// capacity divisor (HeurCompletionBound == 2 reuses it in the heuristic).
    bool            matDpColunaValid = false;
    int             matDpColunaGcd   = 1;
    /// Completion bound of the heuristic (HeurCompletionBound == 1).
    EigenMatrixRowD matDpHeur;

    /// Bidirectional labeling: the backward run is a forward labeling on this graph.
    /// Arc (i, j) here is arc (j, i) of vetMatResCostForward; the source 0 and the
    /// destination keep their roles: (0, j) = (j, depot) and (i, dest) = (depot, i).
    /// Resource 1 = demand of the head (j), as in vetMatResCostForward, so a label at v
    /// has the load of the route suffix that starts at v (d_v included).
    /// (vetMatResCostBackward is not used for this: the old backward labels read it
    /// with the opposite convention.)
    LabelingAlgorithmNS::Vet3D_ResCost          vetMatResCostTransposed;
    /// Completion bound of the backward run (computed on vetMatResCostTransposed).
    EigenMatrixRowD matDpBackward;

    /// Copies the reduced costs from Coluna (n x n, row-major; (i,0) = arc to the destination).
    void loadReducedCostsColuna(const double *vetReducedCostInput);

    /// Reduced-cost arc fixing: exact forward labeling with prune threshold `gap`.
    /// vetArcMinOut[i*n + j] = lower bound on the reduced cost of a route using (i,j)
    /// (Inf if no route with value < gap uses it). Returns the min route reduced cost.
    double fixArcsColuna(const double *vetReducedCostInput, double gap, double *vetArcMinOut);

    bool checkEnumeratedRoutesFinal(Eigen::RowVectorXd &vetRowPi);

    void updateVetMatResCostBackward();

    /// Bidirectional labeling: joins the forward labels (load <= splitLoad) with the
    /// backward labels through every arc (u, v) and writes the best routes (the forward
    /// run's own routes included) to vetRoutesOut / vetRedCost. Returns their number.
    int mergeBidirectional(FloatType          splitLoad,
                           int                                     numSolForward,
                           const Eigen::VectorX<FloatType> &vetRedCostForward,
                           int                                    *vetRoutesOut,
                           int                                    &sizeVetRoutesOut,
                           ArrayReducedCost                       &vetRedCost,
                           int                                     maxRoutes);

    /// Bidirectional route enumeration: joins the forward enumeration labels (load <=
    /// splitLoad) with the backward ones through every arc (u, v) when the visited sets are
    /// disjoint, the load fits and rc <= gap; keeps the cheapest route (distance) of every
    /// set of customers, the forward run's own routes included. Writes them to vetRoutesOut
    /// / vetRedCost and returns their number; more than enumData.maxRoutes: sets
    /// enumData.tooManyRoutes and returns 0.
    int mergeEnumeration(FloatType                        splitLoad,
                         int                              numSolForward,
                         const Eigen::VectorX<FloatType> &vetRedCostForward,
                         int                             *vetRoutesOut,
                         int                             &sizeVetRoutesOut,
                         ArrayReducedCost                &vetRedCost,
                         LabelingAlgorithmNS::RouteEnumData &enumData);

}; // END MySubProb

bool exactPricing(const LabelingAlgorithmNS::Vet3D_ResCost      &vetMatResCost,
                  const FloatType                                startVal,
                  Eigen::Matrix<double, -1, 1, Eigen::ColMajor> &vetColSolX,
                  InstanceVRPTW_NS::InstanceVRPTW               &instVrpTw,
                  double                                        &cost);

} // namespace VrpTW_DecompLabelingNS

#endif // DW_VRPTW_DECOMPLABELING_H
