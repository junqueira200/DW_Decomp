//
// Created by igor on 15/11/24.
//

#ifndef DW_VRPTW_DECOMP_H
#define DW_VRPTW_DECOMP_H

#include "InstanceVRPTW.h"
#include "LabelingUtils.h"

namespace VrpTW_DecompNS
{

double geraSolHeuristica(const InstanceVRPTW_NS::InstanceVRPTW &instVrpTw,
                         Eigen::VectorXd                       &vetRedCost,
                         Eigen::VectorXi                       &rota,
                         int                                   &routeTam);

} // namespace VrpTW_DecompNS

#endif // DW_VRPTW_DECOMP_H
