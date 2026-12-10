#include "Label.h"
#include "LabelingAlgorithm.h"

using namespace LabelingAlgorithmNS;

void LabelingAlgorithmNS::LabelingData::checkVetMatBucketBackward()
{
    // TODO remover
    return;
    for(int k = 1; k < vetMatBucketBackward.size(); ++k)
    {
        for(int i = 0; i < vetNumSteps[0]; ++i)
        {
            for(int j = 0; j < vetNumSteps[1]; ++j)
            {
                Bucket &bucket = vetMatBucketBackward[k].mat(i, j);

                for(int t = 0; t < bucket.sizeVetPtrLabel; ++t)
                {
                    for(int tt = (t + 1); tt < bucket.sizeVetPtrLabel; ++tt)
                    {
                        FloatType a = bucket.vetPtrLabel[t]->vetResources[0];
                        FloatType b = bucket.vetPtrLabel[tt]->vetResources[0];

                        if(doubleGreater(a, b, (FloatType)1E-3))
                        {
                            std::cout << "ERROR\n"
                                      << *bucket.vetPtrLabel[t] << "\n"
                                      << *bucket.vetPtrLabel[tt] << "\n";
                            std::cout << a << "\n" << b << "\n";
                            std::cout << "doubleGreater(" << doubleGreater(a, b, (FloatType)1E-3)
                                      << "); >" << (a > b) << "\n";

                            std::cout << bucket.print(2) << "\n";

                            PRINT_EXIT();
                        }
                    }
                }
            }
        }
    }
}

void LabelingAlgorithmNS::LabelingData::checkVetMatBucketForward()
{
    // TODO remover
    return;
    for(int k = 1; k < vetMatBucketBackward.size(); ++k)
    {
        for(int i = 0; i < vetNumSteps[0]; ++i)
        {
            for(int j = 0; j < vetNumSteps[1]; ++j)
            {
                Bucket &bucket = vetMatBucketBackward[k].mat(i, j);

                for(int t = 0; t < bucket.sizeVetPtrLabel; ++t)
                {
                    for(int tt = (t + 1); tt < bucket.sizeVetPtrLabel; ++tt)
                    {
                        if(doubleGreater(bucket.vetPtrLabel[t]->vetResources[0],
                                         bucket.vetPtrLabel[tt]->vetResources[0],
                                         (FloatType)1E-3))
                        {
                            std::cout << "ERROR\n"
                                      << *bucket.vetPtrLabel[t] << "\n"
                                      << *bucket.vetPtrLabel[tt] << "\n";
                            std::cout << bucket.vetPtrLabel[t]->vetResources[0] << "\n"
                                      << bucket.vetPtrLabel[tt]->vetResources[0] << "\n";
                            PRINT_EXIT();
                        }
                    }
                }
            }
        }
    }
}

static LabelCmp labelCmp;

Label *LabelHeap::extractTop()
{
    if(heapSize == 0)
        return nullptr;
    if(heapSize == 1)
    {
        heapSize += -1;
        Label *root = vet[0];
        vet[0] = nullptr;
        return root;
    }

    Label *root = vet[0];
    vet[0] = vet[heapSize - 1];
    vet[0]->posHeap = 0;
    heapSize += -1;
    heapify(0);
    return root;
}

void LabelHeap::decreaseKey(int i, KEY_TYPE val)
{
    if(vet[i] == nullptr)
    {
        std::cout << "heapSize(" << heapSize << ")\n";
        std::cout << "vet[" << i << "] is equal to null\n";
        PRINT_DEBUG("", "");
        throw "ERROR";
    }

    vet[i]->HEAP_KEY = val;
    int iParent = parent(i);

    while(i != 0 &&
          labelCmp.isGreater(vet[iParent],
                             vet[i]))
    {
        std::swap(vet[i], vet[iParent]);
        std::swap(vet[i]->posHeap, vet[iParent]->posHeap);
        i = iParent;
        iParent = parent(i);
    }
}

void LabelHeap::deleteKey(int i)
{
    if(i > heapSize)
    {
        std::cout << "i(" << i << "); size(" << heapSize << ")\n";
        PRINT_DEBUG("", "");
        throw "ERROR";
    }

    Label *labelI = vet[i];
    decreaseKey(i, KEY_EXTREME);

    Label *label = extractTop();

    if(labelI != label)
    {
        std::cout << "labelI(" << labelI << ") diffrent from top label (" << label << ")\n\n";
        std::cout << "Size: " << heapSize << "\n\n";
        PRINT_EXIT();
    }
}

void LabelHeap::heapify(int i)
{
    int  l, r, smallert;
    bool cond;

    do
    {
        l = left(i);
        r = right(i);
        smallert = i;

        if(l < heapSize &&
           labelCmp(vet[l], vet[i]))
            smallert = l;

        if(r < heapSize && labelCmp(vet[r],
                                    vet[smallert]))
            smallert = r;

        cond = (smallert != i);
        if(cond)
        {
            std::swap(vet[i], vet[smallert]);
            std::swap(vet[i]->posHeap, vet[smallert]->posHeap);
        }

    } while(cond);
}

void LabelHeap::insertKey(Label *label)
{
    if(heapSize == (int)vet.size())
    {
        vet.resize(2 * heapSize);
        for(int i = heapSize; i < (int)vet.size(); ++i)
            vet[i] = nullptr;
    }

    heapSize += 1;
    int i = heapSize - 1;
    int iParent = parent(i);
    vet[i] = label;
    label->posHeap = i;

    while(i != 0 && labelCmp.isGreater(vet[iParent], vet[i]))
    {
        std::swap(vet[i], vet[iParent]);
        std::swap(vet[i]->posHeap, vet[iParent]->posHeap);
        i = iParent;
        iParent = parent(i);
    }
}


std::string LabelingAlgorithmNS::Bucket::print(int numResorces)
{
    PRINT_THROW();

    std::string str;

    for(int i = 0; i < sizeVetPtrLabel; ++i)
    {
        Label *label = vetPtrLabel[i];
        if(label)
        {

            str += "(" + std::to_string(label->cust) + "[";
            for(int t = 0; t < numResorces; ++t)
                str += std::format("{:.5f}", label->vetResources[t]) + ", ";
            str += "]; ";
            str += ");  ";
        }
    }

    return str;
}

void LabelingAlgorithmNS::Bucket::removeElement(int i)
{
    for(int t = i; t < (sizeVetPtrLabel - 1); ++t)
    {
        vetPtrLabel[t] = vetPtrLabel[t+1];
        vetPtrLabel[t]->posBucket = t;
    }

    sizeVetPtrLabel += -1;
}

void LabelingAlgorithmNS::Bucket::addElement(int pos, Label *labelPtr)
{

    if(sizeVetPtrLabel > 0)
    {

        int size = sizeVetPtrLabel + 1;
        if(size > vetPtrLabel.size())
            vetPtrLabel.conservativeResize(2 * size);

        for(int i = sizeVetPtrLabel - 1; i >= pos; --i)
        {
            int index = i + 1;
            vetPtrLabel[index] = vetPtrLabel[i];
            vetPtrLabel[index]->posBucket = index;
        }
    }

    vetPtrLabel[pos] = labelPtr;
    labelPtr->posBucket = pos;

    sizeVetPtrLabel += 1;
}

Index LabelingAlgorithmNS::LabelingData::getListOfIndexForMerge(const Label &label)
{

    Eigen::Array<double, 1, 2> arrayResorces;
    Eigen::Array<int, 1, 2>    indexStart, indexEnd;
    arrayResorces.setZero();
    indexStart.setZero();

    indexEnd(0) = vetNumSteps(0) - 1;
    indexEnd(1) = vetNumSteps(1) - 1;

    Vector<std::pair<int, int>> vetPoints;
    vetPoints.reserve(10);

    for(int i = (vetNumSteps(0) - 1); i >= 0; --i)
    {
        double lb = vetMatBound[0](i, 0).lowerBound;
        if(lb == -std::numeric_limits<double>::infinity() ||
           (lb + label.vetResources[0]) < -TolObjSubProb)
        {
            indexEnd(0) = i;
            break;
        }
    }

    if(label.typeLabel == Forward)
    {
        for(int i = 0; i < vetNumSteps(1); ++i)
        {
            double ub = vetMatBound[1](0, i).upperBound;

            if(label.vetResources[1] < ub)
            {
                indexStart(1) = i;
                break;
            }
        }
    }
    else
    {
        double forwardDemand = vetMaxResources[1] - label.vetResources[1];
        for(int i = (vetNumSteps(1) - 1); i >= 0; --i)
        {
            double lb = vetMatBound[1](0, i).lowerBound;

            if((forwardDemand + lb) <= vetMaxResources[1])
            {
                indexEnd(1) = i;
                break;
            }
        }
    }

    return {indexStart, indexEnd};
}

std::string LabelingAlgorithmNS::printIndex(const Index &index)
{
    std::string str;

    str += "[" + std::to_string(index.start(0)) + "; " + std::to_string(index.end(0)) + "]\n";
    str += "[" + std::to_string(index.start(1)) + "; " + std::to_string(index.end(1)) + "]\n";

    return str;
}

int LabelingAlgorithmNS::LabelingData::doMerge(Label                *label,
                                               const ArrayResources &vetMaxResources,
                                               const MatBoundRes    &vetVetBound,
                                               int                   numResorces,
                                               const NgSet          &ngSet)
{

    PRINT_THROW();

    return getNumberOfSolutions();
}

void LabelingAlgorithmNS::LabelingData::checkLabels()
{

    for(int t = 0; t < 2; ++t)
    {
        Eigen::VectorX<MatBucket> *vetMatBucket = nullptr;
        TypeLabel                  type;

        if(t == 0)
        {
            vetMatBucket = &vetMatBucketForward;
            type = Forward;
        }
        else
        {
            vetMatBucket = &vetMatBucketBackward;
            type = Backward;
        }

        for(int k = 0; k < numCust; ++k)
        {
            MatBucket &matBucket = (*vetMatBucket)(k);
            for(int i = 0; i < vetNumSteps[0]; ++i)
            {
                for(int j = 0; j < vetNumSteps[1]; ++j)
                {
                    Bucket &bucket = matBucket.mat(i, j);

                    for(int l = 0; l < bucket.sizeVetPtrLabel; ++l)
                    {
                        Label *label = bucket.vetPtrLabel[l];
                        if(label->typeLabel != type)
                        {
                            std::cout << "Error in label of (" << k << "), pos: (" << i << ", " << j
                                      << ")\n";
                            std::cout << "Label Type(" << label->typeLabel << ") shuld be: " << type
                                      << "\n\n";
                            std::cout << *label << "\n\n";
                            PRINT_EXIT();
                        }

                        if(label->cust != k)
                        {
                            std::cout << "Error in label of (" << k << "), pos: (" << i << ", " << j
                                      << ")\n";
                            std::cout << "Cust(" << label->cust << ") shuld be " << k << "\n";
                            std::cout << *label << "\n\n";
                            PRINT_EXIT();
                        }
                    }
                }
            }
        }
    }
}

namespace
{
// Reverse index customer -> cuts (and, if multOfCust != nullptr, the numerator of the
// customer in each cut) and the limited-memory masks per arc, for one group of cuts
// (SR cuts or |S| = 4, 5). Vertex memory M (S ⊆ M) = the arcs with both ends in M. On the
// transposed graph (backward run) the labeling arc (i, j) is the route arc (j, i).
template <std::size_t N>
void buildRank1Index(const Vector<LabelingAlgorithmNS::Rank1Cut> &cuts, int numCuts,
                     int sizeMin, int sizeMax, int numCust, bool transposed,
                     Vector<VectorI> &cutsOfCust, VectorI &sizeCutsOfCust,
                     Vector<VectorI> *multOfCust, Vector<std::bitset<N>> &keepArc,
                     const char *name)
{
    if(numCuts > (int)N || numCuts > (int)cuts.size())
    {
        std::printf("Error, %d active %s rank-1 cuts, max is %d\n", numCuts, name, (int)N);
        PRINT_THROW();
    }

    sizeCutsOfCust.setAll(0);
    for(int cut = 0; cut < numCuts; ++cut)
    {
        const LabelingAlgorithmNS::Rank1Cut &r = cuts[cut];
        if(r.sizeVetS < sizeMin || r.sizeVetS > sizeMax)
        {
            std::printf("Error, %s cut %d has |S| = %d\n", name, cut, r.sizeVetS);
            PRINT_THROW();
        }
        for(int i = 0; i < r.sizeVetS; ++i)
        {
            const int cust = r.vetS[i];
            if(cust <= 0 || cust >= numCust)
            {
                std::printf("Error, %s cut %d has customer %d out of range\n", name, cut, cust);
                PRINT_THROW();
            }
            const int next = sizeCutsOfCust[cust];
            cutsOfCust[cust][next] = cut;
            if(multOfCust)
            {
                if(r.vetA[i] < 1 || r.vetA[i] >= r.d || r.d > MaxRank1D)
                {
                    std::printf("Error, %s cut %d: multiplier %d/%d\n", name, cut, r.vetA[i], r.d);
                    PRINT_THROW();
                }
                (*multOfCust)[cust][next] = r.vetA[i];
            }
            sizeCutsOfCust[cust] += 1;
        }
    }

    for(auto &mask : keepArc)
        mask.reset();
    static std::vector<int> vetMem;
    for(int cut = 0; cut < numCuts; ++cut)
    {
        const LabelingAlgorithmNS::Rank1Cut &r = cuts[cut];
        if(r.arcMemory)
        {
            for(const auto &[i, j] : r.memArcs)
            {
                if(i < 0 || j < 0 || i >= numCust || j >= numCust)
                {
                    std::printf("Error, %s cut %d has memory arc (%d, %d) out of range\n", name,
                                cut, i, j);
                    PRINT_THROW();
                }
                if(transposed)
                    keepArc[j * numCust + i].set(cut);
                else
                    keepArc[i * numCust + j].set(cut);
            }
        }
        else
        {
            vetMem.clear();
            for(int v = 0; v < numCust; ++v)
                if(r.memory[v])
                    vetMem.push_back(v);
            for(int i : vetMem)
                for(int j : vetMem)
                    keepArc[i * numCust + j].set(cut);   // symmetric
        }
    }
}
} // namespace

void LabelingAlgorithmNS::LabelingData::updateRank1CutsData()
{
    // SR cuts (|S| = 3, multiplier 1/2): no numerators needed (a = 1)
    buildRank1Index(vetRank1Cut, sizeVetRank1Cut, 3, 3, numCust, rank1Transposed,
                    rank1CutsOfCust, sizeRank1CutsOfCust, nullptr, rank1KeepArc, "SR");
    // General cuts (|S| = 3..5, multipliers a / d): with the numerator of each customer
    buildRank1Index(vetRank1Cut45, sizeVetRank1Cut45, 3, 5, numCust, rank1Transposed,
                    rank1CutsOfCust45, sizeRank1CutsOfCust45, &rank1MultOfCust45,
                    rank1KeepArc45, "general");

    // Dense penalties for rank1Extra (0 past the active cuts)
    rank1Penalty.fill(0.0);
    for(int c = 0; c < sizeVetRank1Cut; ++c)
        rank1Penalty[c] = vetRank1Cut[c].penalty;
    rank1Penalty45.fill(0.0);
    for(int k = 0; k < sizeVetRank1Cut45; ++k)
        rank1Penalty45[k] = vetRank1Cut45[k].penalty;
}

/// Ret ALL data related with Rank1Cuts (also the cuts)
void LabelingAlgorithmNS::LabelingData::resetRank1CutsData()
{
    sizeRank1CutsOfCust.setAll(0);
    sizeVetRank1Cut = 0;
    sizeRank1CutsOfCust45.setAll(0);
    sizeVetRank1Cut45 = 0;
    rank1Penalty.fill(0.0);
    rank1Penalty45.fill(0.0);
}
