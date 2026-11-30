#ifndef LABELINGUTILS_H
#define LABELINGUTILS_H

#include "Label.h"

namespace LabelingAlgorithmNS
{

void checkHeap(LabelHeap &heap, LabelingData &lData);
void convertLabelBackwardToForward(Label                *label,
                                   const ArrayResources &vetMaxResources,
                                   int                   numResources);
void copyLabel(const Label &labelSrc, Label &labelDest, int numResorces);
void whiteLabelIndex(Label *label);

// Linear index for a nxn matrix
inline __attribute__((always_inline)) int getIndex(int i, int j, int numClie)
{
    return i * numClie + j;
}

bool checkDistance(const Eigen::Matrix<FloatType, -1, -1, Eigen::RowMajor> &matDist);

} // namespace LabelingAlgorithmNS

#endif // LABELINGUTILS_H
