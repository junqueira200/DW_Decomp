/*  *****************************************************************
 *  *****************************************************************
 *  File:    SrCut.h
 *  Project: SPPCR
 *  Author:  Igor de Andrade Junqueira
 *  Date:    23/11/26
 *
 *  *****************************************************************
 *  *****************************************************************/

#ifndef SRCUT_H
#define SRCUT_H

#include "LabelingConstants.h"   // NumMaxCust
#include "sefe_array.h"
#include <bitset>
#include <utility>
#include <vector>

namespace LabelingAlgorithmNS
{

    struct Rank1Cut
    {
        std::bitset<NumMaxCust> S;        // customers of the cut (|S| = 3, k = 2)
        Array<int, 5> vetS;
        Array<int, 5> vetA;              // numerator of vetS[i]
        int sizeVetS;
        // Limited memory (Pecin et al. 2017), one of the two forms:
        //  - vertex memory (arcMemory = false): memory = customers M, S ⊆ M. Same as the arc
        //    memory {(i, j): i, j ∈ M} (a label outside M has the counter at 0 anyway);
        //  - arc memory (arcMemory = true): memArcs = arcs (i, j) of the routes (forward
        //    direction). Traversing an arc outside memArcs resets the counter.
        std::bitset<NumMaxCust> memory;
        bool arcMemory = false;
        std::vector<std::pair<int, int>> memArcs;
        double penalty;                   // = -sigma >= 0, already with the sign fixed
        int    colunaId;                  // which Coluna cut it is (to match the dual each call)
        int d = 2;
    };


}

#endif // SRCUT_H
