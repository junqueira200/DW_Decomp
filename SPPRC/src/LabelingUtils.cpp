#include "LabelingUtils.h"

using namespace LabelingAlgorithmNS;

void LabelingAlgorithmNS::copyLabel(const Label &labelSrc, Label &labelDest, int numResorces)
{
    PRINT_THROW();
    for(int r = 0; r < numResorces; ++r)
        labelDest.vetResources[r] = labelSrc.vetResources[r];

    labelDest.active = labelSrc.active;
    labelDest.bitSetNg = labelSrc.bitSetNg;
    labelDest.i = labelSrc.i;
    labelDest.j = labelSrc.j;
    labelDest.typeLabel = labelSrc.typeLabel;

    labelDest.posBucket = -1;
    labelDest.posHeap = -1;
}
