/* ****************************************
 * ****************************************
 *  Data:    09/12/26
 *  Arquivo: GA2.cpp
 *  Autor:   Igor de Andrade Junqueira
 *  Projeto: 2L-SDVRP
 * ****************************************
 * ****************************************/

// BRKGA for model 2 (feasible at every stop, the items can change position). See GA2.h.

#include "GA2.h"
#include "AxleWeights.h"
#include "ConstrutivoBin2.h"
#include "InputOutput.h"
#include "rand.h"

#include <algorithm>
#include <cmath>
#include <limits>
#include <memory>
#include <vector>

using namespace SolucaoNS;
using namespace RandomKeyNS;
using namespace ParseInputNS;
using namespace StopDataNS;
using namespace ConstrutivoBin2NS;
using namespace AxleWeightsNS;
using namespace InstanceNS;

namespace
{
constexpr bool PrintGA2 = false;   // progress of the BRKGA (every 100 generations)

// One stop of the route: the vehicle leaves the previous customer with these items.
struct StopInfo
{
    Rota     rota;       // depot, customers of stops s, ..., K-1, depot
    VectorI  items;      // items on board (sorted)
    int      size = 0;
    StopData stopData;   // computed over rota / items
    Penalty  penalty;    // penalties of the last decoding of this stop

    explicit StopInfo(const Rota &r) : rota(r), items(instanciaG.numItens) {}
};

struct Chromosome
{
    std::vector<RandomKey> blocks;   // one random-key vector per stop
    double                 fitness = std::numeric_limits<double>::max();
    bool                   evaluated = false;
};

using ChromPair = std::pair<double, Chromosome *>;

// Random genes. With probability 1/2 every stop gets the genes of stop 0 (same decisions at
// every stop, so the items tend to keep their positions).
void randomChromosome(Chromosome &c, int numGenes)
{
    for(RandomKey &b : c.blocks)
        for(int t = 0; t < numGenes; ++t)
            b.vetRandomKey[t] = RandNs::getRandDouble();

    if(c.blocks.size() > 1 && RandNs::getRandDouble() < 0.5)
    {
        for(std::size_t b = 1; b < c.blocks.size(); ++b)
            for(int t = 0; t < numGenes; ++t)
                c.blocks[b].vetRandomKey[t] = c.blocks[0].vetRandomKey[t];
    }

    c.evaluated = false;
}

void copyChromosome(const Chromosome &from, Chromosome &to, int numGenes)
{
    for(std::size_t b = 0; b < from.blocks.size(); ++b)
        for(int t = 0; t < numGenes; ++t)
            to.blocks[b].vetRandomKey[t] = from.blocks[b].vetRandomKey[t];
    to.fitness = from.fitness;
    to.evaluated = from.evaluated;
}
} // namespace

bool GA2_NS::ga2(const Bin    &binModel,
                 Rota         &route,
                 const VectorI &vetItemsIn,
                 int           sizeVetItems,
                 Vector<Bin>  &vetBinStop,
                 Ga2Result    *res)
{
    Ga2Result result;
    const int numItens = instanciaG.numItens;
    const int numGenes = 2 * numItens;
    const int K = route.numPos - 2;   // number of stops

    if(K <= 0 || sizeVetItems <= 0)
    {
        if(res)
            *res = result;
        return false;
    }

    if((int)vetBinStop.size() < K)
    {
        std::printf("Error in ga2: vetBinStop has %d bins, the route has %d stops\n",
                    (int)vetBinStop.size(), K);
        PRINT_THROW();
    }

    // Each stop is checked as one loading (model 0 checks) with LIFO only for its customer
    const int  modelTypeSave = input.modelType;
    const bool lifoSave = lifoOnlyFirstStop;
    input.modelType = 0;
    lifoOnlyFirstStop = true;

    // ---------------------------------------------------------------- stops
    std::vector<std::unique_ptr<StopInfo>> vetStop;
    static const double maxF = 2 * semiTrailer.computeMaxF();
    double moveNorm = 0.0;
    const double sumDim = binModel.binDim[0] + binModel.binDim[1] + binModel.binDim[2];

    for(int s = 0; s < K; ++s)
    {
        auto st = std::make_unique<StopInfo>(route);
        Rota &r = st->rota;
        r.numPos = route.numPos - s;
        for(int k = 1; k < r.numPos - 1; ++k)
            r.vetRota[k] = route.vetRota[k + s];
        r.vetRota[r.numPos - 1] = route.vetRota[route.numPos - 1];

        // Items of the customers of stops s, ..., K-1 (route position >= s + 1)
        for(int i = 0; i < sizeVetItems; ++i)
        {
            if(findPos(route, vetItemsIn[i]) >= s + 1)
            {
                st->items[st->size] = vetItemsIn[i];
                st->size += 1;
            }
        }
        std::sort(st->items.begin(), st->items.begin() + st->size);
        st->stopData.compute(r, st->items, st->size);

        const double totalVolume = getTotalVolume(binModel, st->items, st->size);
        const double areaLeft = getTotalLeftArea(binModel, st->items, st->size);
        const double totalWeight = getTotalWeight(binModel, st->items, st->size);

        using TP = Penalty::TypePenalty;
        st->penalty.setNorm(TP::AxleWeights, maxF);
        st->penalty.setNorm(TP::Compactness, std::max(areaLeft, 1.0));
        st->penalty.setNorm(TP::Lifo, std::max(totalVolume, 1.0));
        st->penalty.setNorm(TP::LoadBalancing, std::max(totalWeight, 1.0));
        st->penalty.setNorm(TP::Support, std::max(totalVolume, 1.0));
        st->penalty.setNorm(TP::VolItemsNotPacked, std::max(totalVolume, 1.0));

        if(s >= 1)
            moveNorm += st->size * sumDim;

        vetStop.push_back(std::move(st));
    }

    // ---------------------------------------------------------------- decoder
    Bin binEmpty;
    copiaBin(binModel, binEmpty);
    binEmpty.reset();
    binEmpty.addEp(PontoZero);

    Vector<Bin>          vetBinWork(K);
    std::vector<VectorI> vetIdx(K, VectorI(numItens));   // item id -> index in vetBinWork[s]
    RandomKey            rk;                              // genes of one stop, decoder layout

    double movement = 0.0;   // of the last feasible evaluation
    int    moved = 0;

    // Total movement between consecutive stops of the loadings in vetBinWork
    auto computeMovement = [&]() -> double
    {
        for(int s = 0; s < K; ++s)
        {
            vetIdx[s].setAll(-1);
            for(int k = 0; k < vetBinWork[s].numItens; ++k)
                vetIdx[s][vetBinWork[s].vetItemId[k]] = k;
        }

        double total = 0.0;
        moved = 0;
        static std::vector<bool> isMoved;
        isMoved.assign(numItens, false);

        for(int s = 1; s < K; ++s)
        {
            const StopInfo &st = *vetStop[s];
            for(int i = 0; i < st.size; ++i)
            {
                const int id = st.items[i];
                const int kNow = vetIdx[s][id];
                const int kPrev = vetIdx[s - 1][id];
                if(kNow < 0 || kPrev < 0)
                    continue;

                double d = 0.0;
                for(int t = 0; t < 3; ++t)
                    d += std::abs(vetBinWork[s].vetPosItem[kNow].vetDim[t] -
                                  vetBinWork[s - 1].vetPosItem[kPrev].vetDim[t]);
                total += d;
                if(d > 1e-6 && !isMoved[id])
                {
                    isMoved[id] = true;
                    moved += 1;
                }
            }
        }
        return total;
    };

    double lastResidual = 0.0;

    // Decodes the K stops of the chromosome into vetBinWork and returns the objective
    auto evaluate = [&](Chromosome &c) -> double
    {
        double totalPen = 0.0;
        bool   feasible = true;
        lastResidual = 0.0;

        for(int s = 0; s < K; ++s)
        {
            StopInfo  &st = *vetStop[s];
            RandomKey &blk = c.blocks[s];
            Bin       &bin = vetBinWork[s];
            copiaBin(binEmpty, bin);

            // Item-indexed genes -> layout of decoderRandomKey / packItemsIntoBin:
            // [i] = order key of the i-th item, [size + itemId] = position choice
            for(int i = 0; i < st.size; ++i)
            {
                const int id = st.items[i];
                rk.vetRandomKey[i] = blk.vetRandomKey[id];
                rk.vetRandomKey[st.size + id] = blk.vetRandomKey[numItens + id];
            }

            if(!decoderRandomKey(rk, bin, st.items, st.size, st.rota, st.penalty, st.stopData))
            {
                feasible = false;
                totalPen += st.penalty.getValue();
                for(std::size_t t = 0; t < (std::size_t)Penalty::TypePenalty::Count; ++t)
                    lastResidual += st.penalty.penalties[t] / st.penalty.vetNorm[t];
            }
        }

        if(!feasible)
            return 1.0 + totalPen;

        movement = computeMovement();
        return movement / (moveNorm + 1.0);
    };

    // ---------------------------------------------------------------- BRKGA
    const int popSize = input.gaPopulationSize;
    const int numIslands = input.gaNumberOfIslands;
    if(popSize % numIslands != 0)
    {
        std::printf("Error, gaPopulationSize(%d) dont divide gaNumberOfIslands(%d)!\n", popSize,
                    numIslands);
        PRINT_THROW();
    }

    const int subPop = popSize / numIslands;
    const int numElite = subPop * input.gaElitePercetence;
    const int numDiscard = subPop * input.gaDiscartPercetence;
    const int numRest = subPop - numDiscard - numElite;
    int       numMigration = std::ceil(subPop * input.gaMigrationRate);
    if(numIslands >= 2)
        numMigration = std::max(1, std::min({numMigration, numDiscard - 1, numElite - 1}));

    if(numRest <= 0 || numDiscard <= 0 || numElite <= 0)
    {
        std::printf("Error, numberOfElite(%d), numberOfDiscart(%d), numberOfRest(%d)<=0\n",
                    numElite, numDiscard, numRest);
        PRINT_THROW();
    }

    std::vector<Chromosome> population(popSize);
    std::vector<Chromosome> sons(numRest);
    for(Chromosome &c : population)
        c.blocks.resize(K);
    for(Chromosome &c : sons)
        c.blocks.resize(K);

    std::vector<ChromPair>    vetPop(popSize);
    std::vector<Chromosome *> vetSonsPtr(numRest);
    for(int i = 0; i < popSize; ++i)
    {
        vetPop[i].second = &population[i];
        randomChromosome(population[i], numGenes);
    }
    for(int i = 0; i < numRest; ++i)
        vetSonsPtr[i] = &sons[i];

    double bestFitness = std::numeric_limits<double>::max();
    bool   optimal = false;

    int gen = 0;
    for(gen = 0; gen < input.gaNumberOfGenerations && !optimal; ++gen)
    {
        // Evaluate
        for(ChromPair &it : vetPop)
        {
            Chromosome &c = *it.second;
            if(!c.evaluated)
            {
                c.fitness = evaluate(c);
                c.evaluated = true;

                if(c.fitness < bestFitness)
                {
                    bestFitness = c.fitness;
                    for(int s = 0; s < K; ++s)
                        copiaBin(vetBinWork[s], vetBinStop[s]);

                    if(bestFitness < 1.0)   // feasible at every stop
                    {
                        result.feasible = true;
                        result.movement = movement;
                        result.movedItems = moved;
                        result.residual = 0.0;
                    }
                    else
                        result.residual = lastResidual;

                    if(bestFitness <= 1e-12)
                    {
                        optimal = true;   // feasible and no item moves
                        break;
                    }
                }
            }
            it.first = c.fitness;
        }

        if(optimal)
            break;

        if constexpr(PrintGA2)
        {
            if(gen % 100 == 0)
                std::printf("GA2 gen %d: best %.6f\n", gen, bestFitness);
        }

        for(int island = 0; island < numIslands; ++island)
        {
            const int first = island * subPop;
            const int eliteEnd = first + numElite;           // [first, eliteEnd)
            const int restEnd = eliteEnd + numRest;          // [eliteEnd, restEnd)
            const int last = first + subPop;                 // discard: [restEnd, last)

            std::sort(vetPop.begin() + first, vetPop.begin() + last,
                      [](const ChromPair &a, const ChromPair &b) { return a.first < b.first; });

            // Discard: new random chromosomes
            for(int i = restEnd; i < last; ++i)
                randomChromosome(*vetPop[i].second, numGenes);

            // Crossover elite x rest (only the genes of the items on board at each stop)
            for(int j = 0; j < numRest; ++j)
            {
                const Chromosome &elite = *vetPop[RandNs::getRandInt(first, eliteEnd - 1)].second;
                const Chromosome &other = *vetPop[RandNs::getRandInt(eliteEnd, restEnd - 1)].second;
                Chromosome       &son = *vetSonsPtr[j];

                for(int s = 0; s < K; ++s)
                {
                    const StopInfo &st = *vetStop[s];
                    for(int i = 0; i < st.size; ++i)
                    {
                        const int id = st.items[i];
                        const Chromosome &from =
                            RandNs::getRandDouble() < input.gaProbToInheritFromElite ? elite : other;
                        son.blocks[s].vetRandomKey[id] = from.blocks[s].vetRandomKey[id];
                        son.blocks[s].vetRandomKey[numItens + id] =
                            from.blocks[s].vetRandomKey[numItens + id];
                    }
                }
                son.evaluated = false;
            }

            // Sons replace the rest
            for(int j = 0; j < numRest; ++j)
                std::swap(vetPop[eliteEnd + j].second, vetSonsPtr[j]);
        }

        // Migration: best of each island replace the worst of the next island
        if(numIslands > 1 && gen > 0 && (gen % input.gaMigrationInterval) == 0)
        {
            for(int island = 0; island < numIslands; ++island)
            {
                const int to = (island + 1) % numIslands;
                for(int j = 0; j < numMigration; ++j)
                {
                    const Chromosome &from = *vetPop[island * subPop + j].second;
                    Chromosome       &dest = *vetPop[to * subPop + subPop - 1 - j].second;
                    copyChromosome(from, dest, numGenes);
                }
            }
        }
    }

    result.optimal = optimal;
    result.objective = bestFitness;
    result.generations = gen;

    // Check the best loading of every stop (model 0 checks, LIFO only for the stop's customer)
    if(result.feasible)
    {
        result.checkOk = true;
        for(int s = 0; s < K; ++s)
        {
            StopInfo &st = *vetStop[s];
            if(vetBinStop[s].numItens != st.size ||
               !vetBinStop[s].checkFeasibility(&st.rota, false, false, nullptr, &st.stopData, true))
            {
                std::printf("Error in ga2: the loading of stop %d is not feasible "
                            "(%d of %d items)\n", s, vetBinStop[s].numItens, st.size);
                result.checkOk = false;
            }
        }
    }

    input.modelType = modelTypeSave;
    lifoOnlyFirstStop = lifoSave;

    if(res)
        *res = result;

    return result.feasible;
}
