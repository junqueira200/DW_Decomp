/*  *****************************************************************
 *  *****************************************************************
 *  File:    Cvrp_DecompLabeling.cpp
 *  Project: DW_Decomp
 *  Author:  Igor de Andrade Junqueira
 *  Date:    20/07/25
 *
 *  *****************************************************************
 *  *****************************************************************/

#include "Cvrp_DecompLabeling.h"
#include <set>

using namespace LabelingAlgorithmNS;
using namespace TestNS;

Cvrp_DecompLabelingNS::CvrpLabelingSubProb::CvrpLabelingSubProb(
    InstanceVRPTW_NS::InstanceVRPTW &instVrpTw_,
    double                           startDist)
{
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

    vetStepSize[0].stepSize = 1700.0;                   // 1700
    vetStepSize[0].start = (FloatType)-1.0 * startDist; // 1.0
    vetStepSize[0].end = (FloatType)1.0 * startDist;    // 1.0

    vetStepSize[1].stepSize = 100; // 50
    vetStepSize[1].start = 0;
    vetStepSize[1].end = (FloatType)instVrpTw->capVeic;

    ArrayResources arrayMaxResorces;
    arrayMaxResorces[1] = instVrpTw->capVeic;

    labelingData = LabelingAlgorithmNS::LabelingData(
        vetStepSize, 2, instVrpTw->numClientes + 1, arrayMaxResorces);
    vetMatResCostForward = Vet3D_ResCost(instVrpTw->numClientes + 1, instVrpTw->numClientes + 1, 2);
    vetMatResCostForward.setVal(0.0);

    vetMatResCostBackward =
        Vet3D_ResCost(instVrpTw->numClientes + 1, instVrpTw->numClientes + 1, 2);
    vetMatResCostBackward.setVal(0.0);

    for(int i = 0; i < instVrpTw->numClientes + 1; ++i)
    {
        for(int j = 0; j < (instVrpTw->numClientes + 1); ++j)
        {
            if(i == j)
                continue;

            vetMatResCostForward.get(i, j, 1) = (FloatType)instVrpTw->vetClieDem[j];
            vetMatResCostBackward.get(j, i, 1) = (FloatType)instVrpTw->vetClieDem[j];
        }
    }

    vetVetResBound = LabelingAlgorithmNS::MatBoundRes(instVrpTw->numClientes + 1, 2);

    double distTotal = instVrpTw->sumDist();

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

    ngSet = NgSet(instVrpTw->numClientes + 1, NgSetSize);
    ngSet.setNgSets(instVrpTw->matDist);
    ngSet.active = true;

    enumerateRoutes(*instVrpTw, instVrpTw->numClientes - 1, routeHash);

    int k = 0;
    for(int i = 0; i < instVrpTw->numClientes; ++i)
    {
        for(int j = i + 1; j < instVrpTw->numClientes; ++j)
        {
            mapEdgeToLinearIndex[{i, j}] = k;
            mapEdgeToLinearIndex[{j, i}] = k;
            mapLinearIndexToEdge[k] = {i, j};

            k += 1;
        }
    }
}

Cvrp_DecompLabelingNS::CvrpLabelingSubProb::CvrpLabelingSubProb()
{
}

bool Cvrp_DecompLabelingNS::CvrpLabelingSubProb::checkEnumeratedRoutesFinal(
    Eigen::RowVectorXd &vetRowPi)
{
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

bool Cvrp_DecompLabelingNS::CvrpLabelingSubProb::checkEnumeratedRoutesMid(
    Eigen::RowVectorXd &vetRowPi,
    Eigen::MatrixXd    &matColX,
    int                &numSol)
{
}

void Cvrp_DecompLabelingNS::CvrpLabelingSubProb::setTypeLabelToForward()
{
    typeLabel = LabelingAlgorithmNS::AlgForward;
}

void Cvrp_DecompLabelingNS::CvrpLabelingSubProb::setTypeLabelToBackward()
{
    typeLabel = LabelingAlgorithmNS::AlgBackward;
}
