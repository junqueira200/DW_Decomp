/*  *****************************************************************
 *  *****************************************************************
 *  File:    Cvrp_DecompLabeling.h
 *  Project: DW_Decomp
 *  Author:  Igor de Andrade Junqueira
 *  Date:    20/07/25
 *
 *  *****************************************************************
 *  *****************************************************************/

#ifndef CVRP_DECOMPLABELING_H
#define CVRP_DECOMPLABELING_H

#include "InstanceVRPTW.h"
#include "LabelingAlgorithm.h"
#include "Test.h"
#include "VrpTW_DecompLabeling.h"

extern "C"
{
#include <stdio.h>
}

namespace Cvrp_DecompLabelingNS
{
inline __attribute__((always_inline)) int computeIndexEdge(int i, int j, int n)
{
    return (((2 * n - i - 1) * i) / 2) + (j - i - 1);
}

class CvrpLabelingSubProb
{
  public:
    std::map<std::pair<int, int>, int> mapEdgeToLinearIndex;
    std::map<int, std::pair<int, int>> mapLinearIndexToEdge;

    int                              numSubProb = 1;
    bool                             convConstIni = false;
    InstanceVRPTW_NS::InstanceVRPTW *instVrpTw = nullptr; // DON'T DELETE!
    // Forward
    Eigen::Vector<LabelingAlgorithmNS::Step, 2> vetStepSize;
    LabelingAlgorithmNS::LabelingData           labelingData;
    LabelingAlgorithmNS::Vet3D_ResCost          vetMatResCostForward;
    LabelingAlgorithmNS::Vet3D_ResCost          vetMatResCostBackward;
    LabelingAlgorithmNS::MatBoundRes            vetVetResBound;
    LabelingAlgorithmNS::NgSet                  ngSet;

    LabelingAlgorithmNS::LabelingTypeAlg typeLabel = LabelingAlgorithmNS::AlgForward;
    TestNS::RouteHash                    routeHash;

    void setTypeLabelToForward();
    void setTypeLabelToBackward();

    int getNumConvConstr()  { return 1; }
    CvrpLabelingSubProb();
    explicit CvrpLabelingSubProb(InstanceVRPTW_NS::InstanceVRPTW &instVrpTw, double startDis);
    ~CvrpLabelingSubProb() = default;

    int resolveSubProb(const Eigen::VectorXd                                  &vetC,
                       Eigen::RowVectorXd                                     &vetRowPi,
                       int                                                     itCG,
                       bool                                                   &custoRedNeg,
                       void                                                   *data,
                       const int                                               iniConv,
                       int                                                     indSubProb,
                       Eigen::VectorXd                                        &vetCooefRestConv,
                       const std::pair<int, int>                              &pairSubProb,
                       Eigen::MatrixXd                                        &matColX,
                       int                                                    &numSol,
                       VrpTW_DecompLabelingNS::ArrayReducedCost               &vetRedCost,
                       double                                                  constPiValue,
                       const VectorI                                          &vetVar0,
                       const VectorI                                          &vetVar1,
                       bool                                                    exact);

    bool checkEnumeratedRoutesFinal(Eigen::RowVectorXd &vetRowPi);
    bool
    checkEnumeratedRoutesMid(Eigen::RowVectorXd &vetRowPi, Eigen::MatrixXd &matColX, int &numSol);

}; // END MySubProb

} // namespace Cvrp_DecompLabelingNS

#endif // CVRP_DECOMPLABELING_H
