/* ****************************************
 * ****************************************
 *  Data:    09/12/26
 *  Arquivo: GA2.h
 *  Autor:   Igor de Andrade Junqueira
 *  Projeto: 2L-SDVRP
 * ****************************************
 * ****************************************/

// BRKGA for model 2: the loading must be feasible at every stop and the items can change
// position between stops (same problem as ContainerLoadingCP_MultDrop, OPP_CP_3D2.h).
//
// Stops s = 0, ..., K-1 (s = 0: departure from the depot, all items on board). At stop s the
// vehicle carries the items of the customers of stops s, ..., K-1. The loading of stop s is
// checked as one loading (model 0 checks) over the remaining route, with LIFO only for the
// customer served at stop s (ConstrutivoBin2NS::lifoOnlyFirstStop).
//
// Chromosome: K random-key vectors, one per stop. Each vector has 2 * numItens genes, indexed
// by item id: gene[itemId] = packing order key, gene[numItens + itemId] = choice among the
// feasible positions of the item. The same gene values at two stops give the same decisions.
//
// Objective (minimized):
//   some stop infeasible:  1 + sum_s penalty_s            (penalty_s: weighted penalties of GA)
//   every stop feasible:   move / (moveNorm + 1)  in [0, 1)
// move = sum_{s >= 1} sum_{i on board at s} |p_s(i) - p_{s-1}(i)|_1 (start position, cm), as in
// the objective of model 2; moveNorm = sum_{s >= 1} |items on board at s| * (L + W + H).
// The BRKGA stops only when the objective is 0 (feasible at every stop, no item moves: optimal)
// or after input.gaNumberOfGenerations generations (--gaGenerations).

#ifndef GA2_H
#define GA2_H

#include "RandomKey.h"
#include "Solucao.h"

namespace GA2_NS
{

struct Ga2Result
{
    bool   feasible    = false;   // a loading feasible at every stop was found
    bool   optimal     = false;   // objective 0: feasible and no item moves
    bool   checkOk     = false;   // the best loading passed Bin::checkFeasibility at every stop
    double objective   = 0.0;     // best objective (see above)
    double movement    = -1.0;    // total movement of the best feasible loading (cm), -1: none
    int    movedItems  = 0;       // items that change position at least once
    int    generations = 0;       // generations run
    double residual    = 0.0;     // if not feasible: sum_s sum_t penalty_t / norm_t (weights 1)
};

// binModel: an empty bin with the vehicle dimensions. route: depot, customers, depot.
// vetItems[0..sizeVetItems): items of the route. vetBinStop[s] (size >= number of stops): best
// loading of stop s (only meaningful if res.feasible).
bool ga2(const SolucaoNS::Bin     &binModel,
         SolucaoNS::Rota          &route,
         const VectorI            &vetItems,
         int                       sizeVetItems,
         Vector<SolucaoNS::Bin>   &vetBinStop,
         Ga2Result                *res = nullptr);

} // namespace GA2_NS

#endif // GA2_H
