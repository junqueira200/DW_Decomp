#include "OPP_CP_3D.h" // must precede c_api.h (global using ParseInputNS clashes with or-tools File)
#include "OPP_CP_3D2.h"
#include "TesteOroloc3D.h"
#include "AxleWeights.h"
#include "ConstrutivoBin.h"
#include "ConstrutivoBin2.h"
#include "DualFeasibleFunctions.h"
#include "GA.h"
//#include "IBM_CpOptimizer.h"
#include "InputOutput.h"
//#include "MILP.h"
#include "RandomKey.h"
#include "SCIP.h"
#include "Solucao.h"
#include "c_api.h"
#include "Model2MILP.h"
#include <fstream>
#include <omp.h>

using namespace TesteOroloc3D_NS;
using namespace InstanceNS;
using namespace ParseInputNS;
using namespace ContainerLoading;
using namespace VehicleRouting;
using namespace VehicleRouting::Algorithms;
//using namespace MILP_NS;
using namespace SolucaoNS;
using namespace AxleWeightsNS;
using namespace ConstrutivoBinNS;
//using namespace IBM_CpOptimizerNS;
using namespace DualFeasibleFunctionsNS;
using namespace ConstrutivoBin2NS;
using namespace RandomKeyNS;
using namespace GA_NS;
//using namespace ContainerLoadingCP;

constexpr bool RunIrace 		= false;
constexpr bool PrintBrkgaStat 	= false;

// using namespace SCIP_NS;

/*
void TesteOroloc3D_NS::testeOroloc3D()
{
    EXIT_PRINT();

    // std::printf("testeOroloc3D\n");
    // std::printf("%s\n", ParseInputNS::input.strInstCompleto.c_str());
    //= ParseInputNS::input.strInstCompleto.replace(".oroloc3D", ".csv")
    std::string strFileSol = ParseInputNS::input.strInstCompleto;
    std::string strFileSolItems = ParseInputNS::input.strInstCompleto;

    strFileSol.replace(
        strFileSol.find_last_of("."), std::string::npos, "_sol_orders.csv");
    strFileSolItems.replace(
        strFileSolItems.find_last_of("."), std::string::npos, "_sol_items.csv");

    std::printf("Reading %s\n", strFileSol.c_str());
    std::printf("Reading %s\n", strFileSolItems.c_str());

    std::ifstream file(strFileSol), fileItems(strFileSolItems);
    assertm(!file.is_open(), "Cant open the file: : " << strFileSol);
    assertm(!fileItems.is_open(), "Cant open the file: : " << strFileSolItems);

    std::string trash;
    std::getline(file, trash);
    std::getline(fileItems, trash);

    Vector<VectorI>              vetOrders;
    Vector<InstanceNS::Rotation> vetRot;
    Vector<VectorI>              vetVetRoutes;
    Vector<Bin>                  vetBin(instanciaG.numVeiculos);

    VectorI       vetAux;
    int           truckIdOld = 1;
    int           itemId = -1;
    int           truckId = -1;
    int           orderId = -1;
    int           unloadOrder = -1;
    int           rot = -1;
    int           unload = -1;
    Array<int, 7> vetTrash;

    std::map<int, InstanceNS::Rotation> mapRotation_axisToRot;
    mapRotation_axisToRot[-1] = InstanceNS::Rot0;
    mapRotation_axisToRot[2] = InstanceNS::Rot1;
    mapRotation_axisToRot[0] = InstanceNS::Rot2;

    std::multimap<int, PontoRot> mapItem_idToPontRot;

    int px, py, pz;
    int nextItemId = 0;

    Vector<PontoRot> vetPontoRot(instanciaG.numItens);
    // truckId = 0;

    while(true)
    {
        fileItems >> itemId >> orderId >> truckId >> unload >> px >> py >> pz >> rot;
        if(truckId == -1)
        {
            break;
        }

        vetPontoRot[instanciaG.mapItem_IdItem[itemId]].set(
            px, py, pz, mapRotation_axisToRot[rot]);

        mapItem_idToPontRot.insert(
            {itemId, PontoRot(px, py, pz, mapRotation_axisToRot[rot])});

        // std::printf("%d %d %d %d\n",truckId, px, py, pz);
        Bin &bin = vetBin[truckId - 1];
        int  nextItem = bin.numItens;
        bin.vetPosItem[nextItem] = Ponto(px, py, pz);
        bin.vetRotacao[nextItem] = mapRotation_axisToRot[rot];
        bin.numItens += 1;
    }

    // std::cout<<"map size: "<<instanciaG.mapOrderIdItem.size()<<"\n";
    for(int i = 0; i < instanciaG.mapOrderIdItem.size(); ++i)
    {
        file >> orderId >> truckId >> unloadOrder;
        // std::printf("%d %d\n", orderId, truckId);

        // fileItems>>px>>py>>pz>>rot;
        // std::printf("%d %d %d\n", px, py, pz);

        // vetRot.push_back(mapRotation_axisToRot[rot]);
        // std::printf("\n%d\n", (int)mapRotation_axisToRot[rot]);

        if(truckId == truckIdOld)
            vetAux.push_back(orderId);
        else
        {

            // std::cout<<vetAux<<"\n";
            vetOrders.push_back(vetAux);

            if(truckId == -1)
                break;

            vetAux = VectorI();
            vetAux.push_back(orderId);
            truckIdOld = truckId;
        }
    }

    truckId = 0;

    Vector<VectorI> vetVetItems(instanciaG.numVeiculos);
    for(int i = 0; i < instanciaG.numVeiculos; ++i)
    {
        vetBin[i].numItens = 0;
    }

    truckId = 0;
    for(auto &vet : vetOrders)
    {
        // std::cout<<"Truck "<<truckId<<": "<<vet<<"\n";
        VectorI vetRoute;
        for(int order : vet)
        {
            const VectorI &vetItens = instanciaG.mapOrderIdItem[order];
            for(int itemId : vetItens)
                vetVetItems[truckId].push_back(itemId);

            int cust = instanciaG.mapOrderIdCust[order];
            if(!vetRoute.empty())
            {
                if(vetRoute[vetRoute.size() - 1] != cust)
                    vetRoute.push_back(cust);
            }
            else
                vetRoute.push_back(cust);
        }

        // std::cout<<"Truck "<<truckId<<": "<<vetVetItems[truckId]<<"\n";
        for(int i = 0; i < vetVetItems[truckId].size(); ++i)
        {
            int       item = vetVetItems[truckId][i];
            PontoRot &pontoRot = vetPontoRot[item];

            int &next = vetBin[truckId].numItens;

            vetBin[truckId].vetItemId[next] = item;
            vetBin[truckId].vetPosItem[next].vetDim = pontoRot.ponto.vetDim;
            vetBin[truckId].vetRotacao[next] = pontoRot.rot;

            next += 1;
        }

        vetVetRoutes.push_back(vetRoute);

        truckId += 1;
    }

    // std::cout<<"*************\n";

    truckId = 0;

    auto vetPackingType = {
        PackingType::Complete}; //, PackingType::NoSupport, PackingType::LoadingOnly};
    std::map<PackingType, std::string> mapPackingTypeToString;

    mapPackingTypeToString[PackingType::Complete] = "Complete";
    mapPackingTypeToString[PackingType::NoSupport] = "NoSupport";
    mapPackingTypeToString[PackingType::LoadingOnly] = "LoadingOnly";
    //    mapPackingTypeToString[PackingType::NoSupportNoFragility] = "NoSupport";

    std::map<StatusOroloc3D, std::string> mapStatusOroloc3D_ToString;
    mapStatusOroloc3D_ToString[INFEASIBLE] = "INFEASIBLE";
    mapStatusOroloc3D_ToString[TIME_LIMIT] = "TIME_LIMIT";
    mapStatusOroloc3D_ToString[FEASIBLE] = "FEASIBLE";

    std::printf("\n*****************\n\n");

    GRBEnv env;
    // exit(-1);
    int numCompleteFeasible = 0;
    for(auto &vet : vetVetRoutes)
    {

        // if(truckId == 2)
        {
            std::string output = std::format("{}; {}; ", input.strInst, truckId);
            // std::cout<<"Truck "<<truckId<<": "<<vet<<"; \n";
            // VectorI vetItems;
            // copiaItensClientes(vet, vet.size(), vetItems, true);

            // PRINT_DEBUGG("", "");
            // exit(-1);

            Bin &bin = vetBin[truckId];
            // bin.vetItemId = vetVetItems[truckId];
            // bin.numItens  = (int)vetVetItems[truckId].size();

            std::printf("%d ", truckId);

            // semiTrailer.checkAxleWeights(bin);
            // truckId += 1;
            // continue;

            // PRINT_DEBUGG("", "");
            // exit(-1);

            // truckId += 1;
            // continue;

            // std::cout<<vetItems<<"\n";

            std::vector<Cuboid>   vetCuboids;
            Collections::IdVector stopIds;

            // convertVectorOfItensToVectorOfCuboids(bin.vetItemId, vetCuboids,
            // bin.numItens);
            for(int cust : vet)
                stopIds.push_back(cust);

            std::cout << vet << "\n";

            InputParameters inputParam;
            inputParam.ContainerLoading.LoadingProblem.Variant =
                LoadingProblemParams::VariantType::AllConstraints;
            inputParam.SetLoadingFlags();

            LoadingChecker loadingChecker(inputParam.ContainerLoading);
            Container      container((int)instanciaG.vetDimVeiculo[0],
                                     (int)instanciaG.vetDimVeiculo[1],
                                     (int)instanciaG.vetDimVeiculo[2],
                                     (int)instanciaG.maxPayload);

            //
            PackingType    lastType;
            StatusOroloc3D statusOroc3D;
            double         tempoCpu;

            bool inputAxleWights = input.axleWights;

            int n = 1;
            for(PackingType type : vetPackingType)
            {

                double ompStart = omp_get_wtime();
                // PackingType::LoadingOnly
                if(n == 0)
                    input.axleWights = true;
                else
                    input.axleWights = false;

                std::vector<Array<int, 4>> vetArray;

                auto status = loadingChecker.ConstraintProgrammingSolver(
                    type, container, stopIds, vetCuboids, 10 * 60, vetArray);

                double ompEnd = omp_get_wtime();

                tempoCpu = ompEnd - ompStart;
                std::printf("\t%2.f S; ", tempoCpu);

                lastType = type;

                bool doBreak = false;

                if(status != LoadingStatus::FeasOpt)
                {
                    // std::printf("Error in ConstraintProgrammingSolver: ");
                    if(status == LoadingStatus::Infeasible)
                    {
                        std::printf("INFEASIBLE\n");
                        statusOroc3D = INFEASIBLE;
                        output += "INFEASIBLE; ";
                        // break;
                    }
                    else
                    {
                        std::printf("Time Limit\n");
                        statusOroc3D = TIME_LIMIT;
                        output += "TIME_LIMIT; ";
                    }
                }
                else
                {
                    std::printf("Loading was successful!\n");
                    statusOroc3D = FEASIBLE;
                    output += "FEASIBLE; ";
                    doBreak = true;

                    if(n == 0)
                        numCompleteFeasible += 1;
                }

                output += std::format("{:.1f}; ", tempoCpu);

                if(doBreak)
                    break;

                n += 1;
            }

            input.axleWights = inputAxleWights;
            if(n == 0)
                output += "NO_RUN; Inf";
            // output += std::format("{:.1f}; {}; {}", tempoCpu,
            // mapPackingTypeToString[lastType],
            // mapStatusOroloc3D_ToString[statusOroc3D]); std::cout<<output<<"\n";
            appendToFile("../oroloc3D.csv", output);
        }

        truckId += 1;
    }

    std::printf("numCompleteFeasible: %d\n", numCompleteFeasible);

    file.close();
    fileItems.close();
}
*/

void TesteOroloc3D_NS::convertVectorOfItensToVectorOfCuboids(const VectorI       &vetItens,
                                                             std::vector<Cuboid> &vetCuboids,
                                                             int                  numItems,
                                                             Rota                &rota)
{
    vetCuboids = std::vector<Cuboid>(numItems);

    // int pos = numItems;
    // std::printf("Items, solver: \n\n");

    for(int i = 0; i < numItems; ++i)
    {
        Cuboid &cuboid = vetCuboids[i];
        Item   &item = instanciaG.vetItens[vetItens[i]];
        int     pos = findPos(rota, vetItens[i]);

        // std::printf("%d: %s\n", item.itemId, item.print(InstanceNS::Rot0, true).c_str());

        Model::Fragility fragility = Model::Fragility::None;
        if(input.fragility && item.fragility)
            fragility = Model::Fragility::Fragile;
        // std::cout<<pos<<" ";
        // std::printf("(%d, %d) ", vetItens[i], pos);
        cuboid = Cuboid((size_t)i,
                        (size_t)vetItens[i],
                        item.vetDim[0],
                        item.vetDim[1],
                        item.vetDim[2],
                        true,
                        fragility,
                        pos,
                        item.weight,
                        pos);
    }

    // std::cout<<"\n";
}

void TesteOroloc3D_NS::appendToFile(const std::string &fileName, const std::string &content)
{
    std::ofstream file(fileName, std::ios::app); // Append

    if(!file.is_open())
    {
        std::cerr << "Erro ao abrir o arquivo: " << fileName << std::endl;
        PRINT_DEBUGG("", "");
        exit(-1);
    }

    file << content << "\n";

    file.close();
}

// Model 2 (--modelType 2): multi-drop loading, feasible at every stop, the items can be moved
// between stops, minimizing the movement. Solves ContainerLoadingCP_MultDrop and checks the
// loading of every stop with Bin::checkFeasibility: items in the vehicle at that stop, remaining
// route (customer of that stop first), LIFO only for the customer served at that stop
// (onlyFirstStop). Also recomputes the objective from the positions.
namespace
{
struct MultDropResult
{
    LoadingStatus              status = LoadingStatus::Invalid;
    double                     objective = -1.0;   // total movement (model value)
    double                     bound = 0.0;
    int                        movedItems = 0;
    bool                       checkOk = false;
    std::vector<Array<int, 4>> vetPos0;            // loading at stop 0
};

// Checks the loading of every stop, vetPos[s][i] = {x, y, z, rot} (rot = -1: not on board), with
// Bin::checkFeasibility: items in the vehicle at that stop, remaining route (customer of that stop
// first), LIFO only for the customer served at that stop (onlyFirstStop). numOnBoard[s]: expected
// number of items at stop s. Returns the movement objective and the number of moved items.
bool checkLoadingAtStops(const std::vector<std::vector<Array<int, 4>>> &vetPos,
                         const std::vector<int>                        &numOnBoard,
                         const VectorI                                 &vetItems,
                         int                                            numItems,
                         Rota                                          &rota,
                         Bin                                           &binStop,
                         long                                          &objective,
                         int                                           &movedItems)
{
    bool              ok = true;
    std::vector<bool> isMoved(numItems, false);
    objective = 0;

    // The checker validates one loading: modelType 0 = only at the loading point.
    const int modelTypeSave = input.modelType;
    input.modelType = 0;

    for(int s = 0; s < (int)vetPos.size(); ++s)
    {
        // Items in the vehicle at stop s, positions of stop s
        binStop.reset();
        for(int i = 0; i < numItems; ++i)
        {
            if(vetPos[s][i][3] < 0)
                continue;
            const int k = binStop.numItens;
            binStop.vetPosItem[k].set(vetPos[s][i][0], vetPos[s][i][1], vetPos[s][i][2]);
            binStop.vetRotacao[k] = (InstanceNS::Rotation)vetPos[s][i][3];
            binStop.vetItemId[k] = vetItems[i];
            binStop.numItens += 1;

            if(s > 0)
            {
                const int dist = std::abs(vetPos[s][i][0] - vetPos[s - 1][i][0]) +
                                 std::abs(vetPos[s][i][1] - vetPos[s - 1][i][1]) +
                                 std::abs(vetPos[s][i][2] - vetPos[s - 1][i][2]);
                objective += dist;
                if(dist > 0)
                    isMoved[i] = true;
            }
        }

        // Remaining route: depot, customers of stops s, ..., last, depot
        Rota rotaStop(rota);
        rotaStop.numPos = rota.numPos - s;
        for(int k = 1; k < rotaStop.numPos - 1; ++k)
            rotaStop.vetRota[k] = rota.vetRota[k + s];
        rotaStop.vetRota[rotaStop.numPos - 1] = rota.vetRota[rota.numPos - 1];

        if(binStop.numItens != numOnBoard[s])
        {
            std::printf("  ERROR: stop %d: %d items in the loading, %d in the vehicle\n", s,
                        binStop.numItens, numOnBoard[s]);
            ok = false;
        }

        // LIFO: only the customer served at stop s must not be blocked
        if(!binStop.checkFeasibility(&rotaStop, true, false, nullptr, nullptr, true))
        {
            std::printf("  ERROR: stop %d: loading not feasible (checkFeasibility)\n", s);
            binStop.checkFeasibility(&rotaStop, true, true, nullptr, nullptr, true); // why
            ok = false;
        }
    }

    input.modelType = modelTypeSave;
    binStop.reset();

    movedItems = (int)std::count(isMoved.begin(), isMoved.end(), true);
    return ok;
}

MultDropResult solveMultDrop(const ContainerLoading::Algorithms::CPSolverParams &params,
                             const Container     &container,
                             std::vector<Cuboid> &cuboids,
                             const VectorI       &vetItems,
                             int                  numItems,
                             Rota                &rota,
                             Bin                 &binStop,       // work bin for the check
                             double               timeLimit)
{
    MultDropResult res;
    ContainerLoading::Algorithms::ContainerLoadingCP_MultDrop cp(params,
                                                               container,
                                                               cuboids,
                                                               rota.numPos - 2,
                                                               LoadingFlag::Complete,
                                                               input.minSupportArea,
                                                               timeLimit,
                                                               input.minLeftSupportArea);
    res.status = cp.Solve();
    res.bound = cp.GetBestBound();
    if(res.status != LoadingStatus::FeasOpt)
        return res;

    res.objective = cp.GetObjectiveValue();

    // Loading at every stop: vetPos[s][i] = {x, y, z, rot} (rot = -1: not on board)
    std::vector<std::vector<Array<int, 4>>> vetPos;
    Vector<double>       fk, fFA, fRA, fTA;
    std::vector<VectorI> vetSumAreasLeft;
    cp.PrintSolution(vetPos, fk, fFA, fRA, fTA, vetSumAreasLeft);
    res.vetPos0 = vetPos[0];

    std::vector<int> numOnBoard(cp.GetNumStops());
    for(int st = 0; st < cp.GetNumStops(); ++st)
        numOnBoard[st] = (int)cp.GetNumOnBoard(st);

    long objective = 0;
    bool ok = checkLoadingAtStops(vetPos, numOnBoard, vetItems, numItems, rota, binStop,
                                  objective, res.movedItems);
    if(std::abs(objective - res.objective) > 0.5)
    {
        std::printf("  ERROR: objective %.1f, recomputed %ld\n", res.objective, objective);
        ok = false;
    }

    res.checkOk = ok;
    return res;
}
} // namespace

void TesteOroloc3D_NS::testeOroloc3D_2()
{
    // setClassical3DPackingProblem();
    setOroloc3DProblem(true);

    std::printf("testeOroloc3D_2\n");
    int numItems = 2;

    Solucao sol, solCp, solCp2, solHeur;
    readSolOroloc3D_3(sol);
    solCp.copiaSolucao(sol);
    solHeur.copiaSolucao(sol);
    solCp2.copiaSolucao(sol);

    auto vetPackingType = {PackingType::Complete};
    // PackingType::Complete}; //, PackingType::NoSupport, PackingType::LoadingOnly};

    std::map<PackingType, std::string> mapPackingTypeToString;
    mapPackingTypeToString[PackingType::Complete] 		= "Complete";
    mapPackingTypeToString[PackingType::NoSupport] 		= "NoSupport";
    mapPackingTypeToString[PackingType::LoadingOnly] 	= "LoadingOnly";

    std::map<StatusOroloc3D, std::string> mapStatusOroloc3D_ToString;
    mapStatusOroloc3D_ToString[INFEASIBLE] 	= "INFEASIBLE";
    mapStatusOroloc3D_ToString[TIME_LIMIT] 	= "TIME_LIMIT";
    mapStatusOroloc3D_ToString[FEASIBLE] 	= "FEASIBLE";

    int numCompleteFeasible = 0;
    notFeasibleG = 0;
    double sumResidualFailed = 0.0;   // sum over failed vehicles of r/(1+r)

    if constexpr(!RunIrace)
        std::cout << "Veic: " << instanciaG.vetDimVeiculo << "\n";

    Solucao solCpSat(instanciaG);

    // --modelType 3: MILP of model 2 (Model2MILP, MathOpt + Gurobi), checked at every stop.
    const bool milpCheck = input.modelType == 3;

    for(int veic = 0; veic < sol.vetBin.size(); ++veic)
    {

        if(input.truck >= 0 && veic != input.truck)
            continue;

        Bin &bin = sol.vetBin[veic];
        Bin &binCp = solCp.vetBin[veic];
        // Bin  &binCp2 = solCp2.vetBin[veic];
        Bin  &bin2 = solHeur.vetBin[veic];
        Rota &rota = solCp.vetRota[veic];
        bin2.reset();
        binCp.reset();

        if(bin.vazio() && sol.vetRota[veic].numPos <= 2)
        {
            continue;
        }

        if constexpr(!RunIrace)
            std::printf("%s\n\n", sol.vetRota[veic].printRota().c_str());

        VectorI vetItemsCp;
        int     numItems = 0;
        if(!bin.vazio())
        {
            vetItemsCp = bin.vetItemId;
            numItems = bin.numItens;
            if constexpr(!RunIrace)
            {
                std::printf("numItems: %d\n", numItems);
                for(int i = 0; i < numItems; ++i)
                   std::printf("%d ", vetItemsCp[i]);
                std::printf("\n:");
            }
            // continue;					// for(int veic = 0)
        }
        else
        {
            numItems = copiaItensCliente(sol.vetRota[veic].vetRota[1], vetItemsCp);
            if constexpr(!RunIrace)
                std::printf("Cliente unico\n");
        }

        const VectorI vetItems = vetItemsCp;

        std::string output =
            std::format("{}; {}; {}; {}; ", input.strInst, RandNs::estado_, veic, numItems);

        // std::reverse(vetItems.begin(), vetItems.begin() + numItems);
        RandNs::startEngine(RandNs::estado_, true);
        // Bin binRandKey;
        VectorI vetSumAreasLeft(numItems, 0);
        VectorI vetSumAreasLeft2(numItems, 0);

        double ompStartGA = omp_get_wtime();
        vetPackinErros.setAll(0);
        vetDeadEndItem.setAll(0);
        vetFinalCheckFail.setAll(0);
        // GA disabled (CSV: NO_RUN)
        bool   resultRandKey = false; // ga(bin2, solCp.vetRota[veic], &vetItems, numItems);
        //                        kRandomKeys(bin2, solCp.vetRota[veic], &vetItems, numItems);

        if constexpr(!RunIrace && PrintBrkgaStat)
        {
            const char *names[] = {"Geometric", "Lifo", "Support", "Axle", "Balance",
                                   "Compact", "Fragility", "Boundary"};
            std::printf("%-10s %14s %10s %10s\n", "Constraint", "CandRejects", "DeadEnd", "FinalFail");
            for(int e = 0; e <= PackingErroSize; ++e)
                std::printf("%-10s %14lld %10lld %10lld\n", names[e],
                            e < PackingErroSize ? (long long)vetPackinErros[e] : 0LL,
                            (long long)vetDeadEndItem[e], (long long)vetFinalCheckFail[e]);
        }

        double timeGA = omp_get_wtime() - ompStartGA;

        if(resultRandKey)
        {
            if(!checkIfPackedAllTheItems(bin2, vetItems, numItems))
            {
                std::printf("Error in the BRKGA!\n");
                PRINT_THROW();
            }
            // std::printf("BRKGA: \n");
            bin2.checkFeasibility(&solCp.vetRota[veic], false, false, nullptr);
            /*
            std::printf("BRKGA: \n%s\n", bin2.printPlot().c_str());
            std::printf("Items: ");
            for(int i=0; i < numItems; ++i)
            {
                std::printf("%d: (cust: %d)\n", vetItems[i],
            instanciaG.vetItens[vetItems[i]].customer);
            }

            std::printf("\n\n");
            */

            // std::printf("Plot:\n %s\n", bin2.printPlot().c_str());
            // PRINT_THROW();
        }
        else
        {
            bin2.reset();
            notFeasibleG += 1;
            const double r = GA_NS::lastBestUnweighted;
            sumResidualFailed += r / (1.0 + r);
            // binCp.numItens = 0;
            // continue;
        }

        /*
        Bin newBin;

        bool newHeuristic = testSequencial(bin, newBin, solCp.vetRota[veic]);

        if(newHeuristic)
        {
            std::printf("NEW HEURISTIC(testSequencial) FOUND A SOLUTION!\n");
        }
        else
            std::printf("NEW HEURISTIC(testSequencial) DIDEN FOUND A SOLUTION!\n");
        */


        if constexpr(!RunIrace)
            std::printf("GA: %d; time: %f\n\n", (int)resultRandKey, timeGA);

        double ompStart = omp_get_wtime();
        RandNs::startEngine(RandNs::estado_, true);
        // TODO remove comment!
        /*
        bool feasibleSolConst = construtivoBinPacking(bin2,
                                                      vetItems,
                                                      numItems,
                                                      input.aphaBin,
                                                      std::numeric_limits<int64_t>::max(),
                                                      &solCp.vetRota[veic]);
        */
        // std::printf("INI packItemsIntoBin\n");
        bool feasibleSolConst = false; // packItemsIntoBin(bin2, solCp.vetRota[veic], vetItems,
                                       //            numItems, true, false);
        // std::printf("END packItemsIntoBin\n");
        // if(!feasibleSolConst)
        //     bin2.reset();

        if(resultRandKey)
        {
            // std::printf("Plot: \n%s\n\n", binRandKey.printPlot().c_str());
            // std::printf("Before \n");

            useValuesFromHeuristic = true;
            posX = VectorI();
            posY = VectorI();
            posZ = VectorI();
            rot = VectorI();

            for(int i = 0; i < bin2.numItens; ++i)
            {
                int itemId = vetItems[i];
                int indexInBin = -1;

                for(int j = 0; j < bin2.numItens; ++j)
                {
                    if(itemId == bin2.vetItemId[j])
                    {
                        indexInBin = j;
                        break;
                    }
                }

                if(indexInBin == -1)
                {
                    std::printf("Error, itemId(%d) not find!\n", itemId);
                    PRINT_THROW();
                }

                int px = (int)bin2.vetPosItem[indexInBin].vetDim[0];
                int py = (int)bin2.vetPosItem[indexInBin].vetDim[1];
                int pz = (int)bin2.vetPosItem[indexInBin].vetDim[2];

                // std::printf("id(%d), %d(%d): %d, %d, %d\n", itemId, i, indexInBin, px, py, pz);

                posX.push_back(px);
                posY.push_back(py);
                posZ.push_back(pz);
                rot.push_back((int)bin2.vetRotacao[indexInBin]);
            }

            // std::printf("\n\nAfter\n");
            useValuesFromHeuristic = false;
        }
        else
        {
            useValuesFromHeuristic = false;
            //notFeasibleG += 1;
            //continue;
        }

        double ompEnd = omp_get_wtime();
        double timeConst = ompEnd - ompStart;

        if constexpr(!RunIrace)
        {
            std::printf("Extreme Point Heuristic: %d; Time: %.4f s\n", feasibleSolConst, timeConst);
            std::printf("Veic %d:\n", veic);
        }

        bool feasible = bin.checkFeasibility(&rota, false, true);

        if constexpr(!RunIrace)
            std::printf("Bin check: %d\n", feasible);
        // std::printf("Plot:\n\n%s\n", bin.printPlot().c_str());

        // continue;

        std::vector<Cuboid>   vetCuboids;
        Collections::IdVector stopIds;

        if(!bin.vazio())
        {
            convertVectorOfItensToVectorOfCuboids(
                bin.vetItemId, vetCuboids, numItems, sol.vetRota[veic]);
        }
        else
        {
            convertVectorOfItensToVectorOfCuboids(
                vetItems, vetCuboids, numItems, sol.vetRota[veic]);
        }

        if constexpr(!RunIrace)
        {
            int dualFeasible = check(vetItems);
            if(!dualFeasible)
                std::printf("Dual Infeasible\n");
            else
               std::printf("Dual feasible\n");
        }

        for(int i = 1; i < sol.vetRota[veic].numPos - 1; ++i)
            stopIds.push_back(sol.vetRota[veic].vetRota[i]);

        InputParameters inputParam;
        inputParam.ContainerLoading.LoadingProblem.Variant =
            LoadingProblemParams::VariantType::AllConstraints;
        inputParam.SetLoadingFlags();
//        inputParam.ContainerLoading.CPSolver.Threads = 4;   // CP models (modelType 0, 1, 2)

        LoadingChecker loadingChecker(inputParam.ContainerLoading);
        Container      container((int)instanciaG.vetDimVeiculo[0],
                                 (int)instanciaG.vetDimVeiculo[1],
                                 (int)instanciaG.vetDimVeiculo[2],
                                 (int)instanciaG.maxPayload);

        //
        PackingType    lastType;
        StatusOroloc3D statusOroc3D;
        double         tempoCpu;

        bool inputAxleWights = input.axleWights;

        double int_fk, int_fFA, int_fRA, int_fTA;

        int n = 0;

        // if(0 == 1)
        {
            for(PackingType type : vetPackingType)
            {
                double ompStart = omp_get_wtime();

                if(n == 0)
                    input.axleWights = true;
                else if(n == 1)
                    input.axleWights = false;

                std::vector<Array<int, 4>> vetArray;
                // input.modelType: 0 / 1 -> ContainerLoadingCP (one loading, checked at the
                // beginning / at every stop); 2 -> ContainerLoadingCP_MultDrop (feasible at every
                // stop, items can move between stops, minimize the movement); 3 -> the same
                // model 2 as a MILP (Model2MILP, MathOpt + Gurobi)
                LoadingStatus  status;
                MultDropResult multDrop;
                Model2MILP_NS::MILPResult milpRes;
                double milpTime = -1.0;   // MILP build + check (wall time), modelType 3
                bool   milpCheckOk = false;
                if(input.modelType == 2)
                {
                    multDrop = solveMultDrop(inputParam.ContainerLoading.CPSolver, container,
                                             vetCuboids, vetItems, numItems, rota, binCp,
                                             input.cpSatTime);
                    status = multDrop.status;
                    vetArray = multDrop.vetPos0;
                }
                else if(milpCheck)
                {
                    // Mode 3: the MILP of model 2 (MathOpt); its loading is checked at every stop.
                    const std::vector<Cuboid> &cuboidsPos1 = vetCuboids;   // pos 1-based
                    {
                        const double milpStart = omp_get_wtime();
                        // Overlap areas linearized (binary expansion, pure MILP) by default;
                        // MILP_LINEAR=0: non-convex quadratic constraints (Gurobi NonConvex)
                        const char *lin = std::getenv("MILP_LINEAR");
                        const bool  linearProducts = !(lin && std::string(lin) == "0");
                        std::printf("Model2MILP: overlap areas %s\n",
                                    linearProducts ? "linear (binary expansion, MILP)"
                                                   : "quadratic (non-convex MIQCP)");
                        Model2MILP_NS::Model2MILP milp(container, cuboidsPos1,
                                                      input.minSupportArea,
                                                      input.minLeftSupportArea,
                                                      linearProducts);
                        // MILP_SOLVER=scip: SCIP instead of Gurobi (e.g. without a license)
                        if(const char *sv = std::getenv("MILP_SOLVER"); sv && std::string(sv) == "scip")
                            milp.SetSolver(operations_research::math_opt::SolverType::kGscip);
                        // Model file (e.g. for another Gurobi version): <output>/MILP_<inst>_<truck>
                        // milp.ExportModel(std::format("{}/MILP_{}_{}.lp", input.strOutputFolder,
                        //                              input.strInst, veic));
                        milpRes = milp.Solve(input.cpSatTime,
                                             inputParam.ContainerLoading.CPSolver.Threads,
                                             true);   // solver log (Gurobi / SCIP)
                        milpTime = omp_get_wtime() - milpStart;

                        int movedItems = 0;
                        if(milpRes.feasible)
                        {
                            std::vector<int> numOnBoard(milp.GetNumStops(), 0);
                            for(const Cuboid &c : cuboidsPos1)
                                for(int st = 0; st < c.pos; ++st)   // pos 1-based
                                    numOnBoard[st] += 1;

                            long objective = 0;
                            bool ok = checkLoadingAtStops(milpRes.vetPos, numOnBoard, vetItems,
                                                          numItems, rota, binCp, objective,
                                                          movedItems);
                            if(std::abs(objective - milpRes.objective) > 0.5)
                            {
                                std::printf("  ERROR: MILP objective %.1f, recomputed %ld\n",
                                            milpRes.objective, objective);
                                ok = false;
                            }
                            if(!ok)
                                milpRes.status += "_CHECK_ERROR";
                            milpCheckOk = ok;
                            vetArray = milpRes.vetPos[0];   // loading at stop 0
                        }

                        std::printf("MILP model 2 (%d stops): %s, objective %.1f, bound %.1f, "
                                    "moved items %d, time %.2f s (solve %.2f s)\n",
                                    milp.GetNumStops(), milpRes.status.c_str(), milpRes.objective,
                                    milpRes.bound, movedItems, milpTime, milpRes.time);
                    }
                    status = milpRes.feasible     ? LoadingStatus::FeasOpt
                             : milpRes.infeasible ? LoadingStatus::Infeasible
                                                  : LoadingStatus::Unknown;
                }
                else
                {
                    status = loadingChecker.ConstraintProgrammingSolver(
                        type, container, stopIds, vetCuboids, input.cpSatTime, vetArray,
                        int_fk, int_fFA, int_fRA, int_fTA, vetSumAreasLeft);
                }

                // std::printf("END CP\n");

                double ompEnd = omp_get_wtime();

                tempoCpu = ompEnd - ompStart;

                if constexpr(!RunIrace)
                    std::printf("\t%2.f S; ", tempoCpu);

                lastType = type;

                bool doBreak = false;

                if(status != LoadingStatus::FeasOpt)
                {
                    // std::printf("Error in ConstraintProgrammingSolver: ");
                    if(status == LoadingStatus::Infeasible)
                    {
                        if constexpr(!RunIrace)
                            std::printf("INFEASIBLE\n");
                        statusOroc3D = INFEASIBLE;
                        output += "INFEASIBLE; ";
                        // break;
                    }
                    else
                    {
                        if constexpr(!RunIrace)
                            std::printf("Time Limit\n");
                        statusOroc3D = TIME_LIMIT;
                        output += "TIME_LIMIT; ";
                    }

                    binCp.reset();
                }
                else
                {
                    if constexpr(!RunIrace)
                        std::printf("Loading was successful!\n");

                    statusOroc3D = FEASIBLE;
                    doBreak = true;
                    if(n == 0)
                    {
                        numCompleteFeasible += 1;
                        int item = 0;
                        binCp.numItens = 0;
                        for(Array<int, 4> &array : vetArray)
                        {
                            binCp.vetPosItem[item].set(array[0], array[1], array[2]);
                            binCp.vetRotacao[item] = (InstanceNS::Rotation)array[3];
                            binCp.vetItemId[item] = vetItems[item];

                            // std::printf("item(%d), %d: %d, %d, %d\n", vetItems[item], item,
                            // array[0], array[1], array[2]);

                            item += 1;
                            binCp.numItens += 1;
                        }

                        // std::printf("Plot:\n\n%s\n", binCp.printPlot().c_str());

                        binCp.computeLoadingBalancing();
                        // std::printf("\n\n");

                        // std::printf("\n\n");
                    }

                    // std::cout<<binCp.printPlot()<<"\n**********\n\n";

                    double fk, fFA, fRA, fTA;
                    semiTrailer.checkAxleWeights(binCp, false, &fk, &fFA, &fRA, &fTA);

                    double tol = 2;

                    bool error = false;

                    /*
                    if(abs(int_fk - fk) >= tol)
                    {
                        std::printf("Error in FK, computed: %.1f, model: %.1f\n", fk, int_fk);
                        error = true;
                    }

                    if(abs(int_fFA - fFA) >= tol)
                    {
                        std::printf("Error in FA, computed: %.1f, model: %.1f\n", fFA, int_fFA);
                        error = true;
                    }

                    if(abs(int_fRA - fRA) >= tol)
                    {
                        std::printf("Error in FRA, computed: %.1f, model: %.1f\n", fRA, int_fRA);
                        error = true;
                    }

                    if(abs(int_fTA - fTA) >= tol)
                    {
                        std::printf("Error in FTA, computed: %.1f, model: %.1f\n", fTA, int_fTA);
                        error = true;
                    }
                    */
                    if(error)
                    {
                        std::printf("\nError in F\n");
                        PRINT_THROW();
                    }

                    // std::printf("axleWights consistency check disable!\n");

                    // binCp.numItens = numItems;
                    // std::printf("CP:\n");

                    // Model 2: every stop was checked in solveMultDrop (binCp = loading at stop 0)
                    const bool cpFeasible =
                        input.modelType == 2 ? multDrop.checkOk
                        : milpCheck          ? milpCheckOk
                                             : binCp.checkFeasibility(&rota, false, true, &vetSumAreasLeft2);
                    if(cpFeasible)
                    {
                        if(useValuesFromHeuristic)
                            std::cout << vetSumAreasLeft << "\n" << vetSumAreasLeft2 << "\n\n";

                        if(useValuesFromHeuristic)
                        {
                            for(int i = 0; i < numItems; ++i)
                            {
                                if(std::abs(vetSumAreasLeft2[i] - vetSumAreasLeft[i]) > 2)
                                {
                                    std::printf("Erro, sumAreasLeft from model and the checker "
                                                "are differents, Model: %d; Checker: %d\n\n",
                                                vetSumAreasLeft[i],
                                                vetSumAreasLeft2[i]);
                                    PRINT_THROW();
                                }
                            }

                            // std::cout<<vetSumAreasLeft<<"\n"<<vetSumAreasLeft2<<"\n\n";
                        }

                        // std::printf("compactness consistency check disable!\n");
                        // semiTrailer.checkAxleWeights(binCp, true);

                        // std::cout<<"Plot:\n"<<binCp.printPlot()<<"\n**********\n\n";
                        // std::cout<<"Plot: \n"<<bin2.printPlot()<<"\n##########\n\n";
                        output += "FEASIBLE; ";

                        if(useValuesFromHeuristic)
                        {
                            std::string strError;
                            if(!binCp.isEqual(bin2, &strError))
                            {
                                std::printf("Error: %s\n", strError.c_str());
                                std::printf("binCp: %s\n",
                                            printVet(binCp.vetItemId, binCp.numItens).c_str());

                                printVet(binCp.vetItemId, binCp.numItens);
                                PRINT_THROW();
                            }
                        }
                    }
                    else
                    {
                        // semiTrailer.checkAxleWeights(binCp, true);
                        if constexpr(!RunIrace)
                            std::printf("CP INFEASIBLE\n");

                        // std::cout << binCp.printPlot()
                        //           << "\n***********************\n***********************\n\n";

                        output += "INFEASIBLE*; ";
                        binCp.reset();
                    }

                    // std::printf("Plot: %s\n", binCp.printPlot().c_str());
                }

                output += std::format("{:.4f}; ", tempoCpu);
                // ModelObjective, ModelLB, ModelUB: movement of the items between stops (model 2
                // only). UB = best solution found (= objective), LB = CP-SAT bound (also without a
                // solution, at the time limit); "-" when not available.
                if(input.modelType == 2 && status == LoadingStatus::FeasOpt)
                    output += std::format("{:.0f}; {:.0f}; {:.0f}; ", multDrop.objective,
                                          multDrop.bound, multDrop.objective);
                else if(input.modelType == 2 && status == LoadingStatus::Unknown)
                    output += std::format("-; {:.0f}; -; ", multDrop.bound);
                else
                    output += "-; -; -; ";
                // MILP_Status; MILP_Objective; MILP_Bound; MILP_Time: MILP check of the model-1
                // loading (modelType 3, time = build + check); "-" when not run
                if(milpTime >= 0.0)
                    output += std::format("{}; {}; {}; {:.4f}; ", milpRes.status,
                                          milpRes.feasible ? std::format("{:.0f}", milpRes.objective) : "-",
                                          milpRes.feasible ? std::format("{:.0f}", milpRes.bound) : "-",
                                          milpTime);
                else
                    output += "-; -; -; -; ";
                if(input.modelType == 2 && !RunIrace)
                    std::printf("Model 2: objective %.0f, bound %.0f, moved items %d\n",
                                multDrop.objective, multDrop.bound, multDrop.movedItems);

                // EXIT_PRINT();

                if(doBreak)
                    break;

                n += 1;
                if(n >= 2)
                    break;
            }
        }

        input.axleWights = inputAxleWights;
        // if(n == 0)
        //     output += "NO_RUN; Inf; ";

        /*
        switch (lastType)
        {
        case PackingType::Complete:
            output += "NO_RUN; Inf; NO_RUN; Inf";
            break;

        case PackingType::NoSupport:
            output += "NO_RUN; Inf";
        default:
            break;
        }
        */

        // output += std::format("{:.1f}; {}; {}", tempoCpu,
        // mapPackingTypeToString[lastType], mapStatusOroloc3D_ToString[statusOroc3D]);

        if(feasibleSolConst)
            output += std::format("FEASIBLE; {:.4f}; ", timeConst);
        else
            output += std::format("TIME_LIMIT; {:.4f}; ", timeConst);

        if(true) // GA disabled
            output += "NO_RUN; 0.0000 ";
        else if(resultRandKey)
            output += std::format("FEASIBLE; {:.4f} ", timeGA);
        else
            output += std::format("TIME_LIMIT; {:.4f} ", timeGA);

        if constexpr(!RunIrace)
        {
            std::cout << output << "\n";
            appendToFile(input.strOutputFolder+"/oroloc3D.csv", output);

            std::printf("\n\n*************************************\n\n");
        }
        // PRINT_DEBUGG("", "");

        // break;
        // PRINT_THROW();
    }

    if constexpr(!RunIrace)
    {
        writeSoltionOroloc2(solCp, "model");
        writeSoltionOroloc2(solHeur, "brkga");

               //std::cout<<solHeur.printSol()<<"\n\n";
        std::string strSolHeur = solHeur.printSol();
        std::string strModel = solCp.printSol();

        writeToFile(strSolHeur, input.strOutputFolder+"/Plot/Heuristic/"+input.strInst+".txt");
        writeToFile(strModel,   input.strOutputFolder+"/Plot/Model/"+input.strInst+".txt");
        //writeToFile(std::to_string(notFeasibleG)+"\n", input.outputIrace);
    }
    else
    {
        // Integer part: infeasible vehicles. Fraction in [0,1): how close the failed ones got.
        const double cost = notFeasibleG +
                            (notFeasibleG > 0 ? sumResidualFailed / notFeasibleG : 0.0);
        char buf[64];
        std::snprintf(buf, sizeof(buf), "%.6f\n", cost);
        writeToFile(buf, input.outputIrace);
    }

}

void TesteOroloc3D_NS::readSolOroloc3D_2(SolucaoNS::Solucao &sol)
{

    std::printf("FILE: %s\n", input.strSolOroloc3D_2.c_str());

    std::ifstream file(input.strSolOroloc3D_2);
    assertm(!file.is_open(), "Cant open the file: : " << input.instOroloc3D_2);

    // std::printf("Before reset\n");
    sol.reset();
    // std::printf("After reset\n");

    std::string str;
    int         numItems, numCust, numVeic, veicId;

    std::map<int, InstanceNS::Rotation> mapRotation_axisToRot;
    mapRotation_axisToRot[0] = InstanceNS::Rot0;
    mapRotation_axisToRot[3] = InstanceNS::Rot2;
    mapRotation_axisToRot[1] = InstanceNS::Rot1;

    std::getline(file, str); // Name:                   	S10_240T
    std::getline(file, str); // Problem:                	3L-CVRP

    file >> str >> numVeic;
    file >> str >> sol.distTotal;

    std::printf("numVeic: %d; distTotal: %f\n", numVeic, sol.distTotal);

    for(int i = 0; i < 6; ++i)
    {
        std::getline(file, str);
        // std::printf("LINE: %s\n", str.c_str());
    }

    instanciaG.numVeiculos = numVeic;

    for(int veic = 0; veic < numVeic; ++veic)
    {

        std::getline(file, str); // Tour_Id:
        file >> str >> numCust;
        file >> str >> numItems;
        file >> str; // Customer_Sequence:

        sol.vetRota[veic].vetRota[0] = 0;

        for(int i = 0; i < numCust; ++i)
            file >> sol.vetRota[veic].vetRota[i + 1];

        sol.vetRota[veic].vetRota[numCust + 1] = 0;
        sol.vetRota[veic].numPos = numCust + 2;
        sol.vetRota[veic].computeDistance();

        // std::printf("Rota: %s\n", sol.vetRota[veic].printRota().c_str());

        std::getline(file, str);
        std::getline(file, str);
        std::getline(file, str); // CustId	Id	TypeId	Rotated	x	y	z
                                 // Length	Width	Height	mass	Fragilit

        // std::printf("LINE: %s\n", str.c_str());

        if(str[0] == '-')
            continue;

        int           custId, id, typeId, rot;
        Array<int, 3> pos;
        Bin          &bin = sol.vetBin[veic];
        bin.numItens = numItems;

        for(int i = 0; i < numItems; ++i)
        {
            file >> custId >> id >> typeId >> rot >> pos[0] >> pos[1] >> pos[2];
            bin.vetPosItem[i].set(pos[0], pos[1], pos[2]);
            bin.vetRotacao[i] = mapRotation_axisToRot[rot];
            bin.vetItemId[i] = instanciaG.mapItem_IdItem[typeId];

            // std::printf("Rot: %d; x(%d), y(%d), z(%d)\n", (int)bin.vetRotacao[i],
            // pos[0], pos[1], pos[2]);

            std::getline(file, str);
        }

        std::getline(file, str); // new line
        std::getline(file, str); // new line
        std::getline(file, str); //-----------------------------

        // std::printf("LINE: %s\n", str.c_str());
    }

    file.close();
}

void TesteOroloc3D_NS::readSolOroloc3D_3(SolucaoNS::Solucao &sol)
{

    std::printf("FILE: %s\n", input.strSolOroloc3D_2.c_str());

    std::ifstream file(input.strSolOroloc3D_2);
    assertm(!file.is_open(), "Cant open the file: : " << input.instOroloc3D_2);
    std::string trash, line;

    std::map<int, InstanceNS::Rotation> mapRotation_axisToRot;
    mapRotation_axisToRot[0] = InstanceNS::Rot0;
    mapRotation_axisToRot[3] = InstanceNS::Rot2;
    mapRotation_axisToRot[1] = InstanceNS::Rot1;

    getline(file, trash);

    // std::printf("trash: %s\n", trash.c_str());

    int lineNum = 0;
    int item_id, order_id, truck_id, unload, x, y, z, rot;

    std::set<int>         setItems;
    Vector<std::set<int>> vetVeicSet(instanciaG.numVeiculos);

    for(Rota &route : sol.vetRota)
    {
        route.numPos = 1;
    }

    while(getline(file, line))
    {
        if(line.empty())
            break;

        // std::printf("Line %d: %s\n", lineNum, line.c_str());

        std::stringstream ss(line);
        ss >> item_id >> order_id >> truck_id >> unload >> x >> y >> z >> rot;

        if(setItems.contains(instanciaG.mapItem_IdItem[item_id]))
        {
            std::printf("Error, multiples item(%d), item_id(%d)\n",
                        instanciaG.mapItem_IdItem[item_id],
                        item_id);
            PRINT_THROW();
        }

        setItems.insert(instanciaG.mapItem_IdItem[item_id]);

        const Item &item = instanciaG.vetItens[instanciaG.mapItem_IdItem[item_id]];
        Rota       &route = sol.vetRota[truck_id - 1];
        Bin        &bin = sol.vetBin[truck_id - 1];

        // if(item.customer != route.vetRota[route.numPos-1])
        if(!vetVeicSet[truck_id - 1].contains(item.customer))
        {
            route.vetRota[route.numPos] = item.customer;
            route.numPos += 1;
            vetVeicSet[truck_id - 1].insert(item.customer);
        }

        double mult = 1.0;
        if(input.useCm)
            mult = 0.1;

        bin.vetItemId[bin.numItens] = instanciaG.mapItem_IdItem[item_id];
        bin.vetPosItem[bin.numItens].set((double)x * mult, (double)y * mult, (double)z * mult);
        bin.vetRotacao[bin.numItens] = mapRotation_axisToRot[rot];
        bin.vetItens[item.itemId] = 1;
        bin.numItens += 1;

        // std::printf("item_id(%d), truck_id(%d), unload(%d), ", item_id, truck_id, unload);
        // std::printf("x(%d), y(%d), z(%d), rot(%d); id(%d); cust(%d)\n", x, y, z, rot,
        //             instanciaG.mapItem_IdItem[item_id], item.customer);

        lineNum += 1;
    }

    sol.distTotal = 0.0;

    for(Rota &route : sol.vetRota)
    {
        if(route.numPos == 1)
            route.numPos = 2;
        else
        {
            // route.numPos += 1;
            route.vetRota[route.numPos] = 0;
            route.numPos += 1;
            std::reverse(route.vetRota.begin(), route.vetRota.begin() + route.numPos);

            std::printf("%s\n", route.printRota(false).c_str());
            route.computeDistance();
            sol.distTotal += route.distTotal;
        }
    }

    file.close();

    // PRINT_THROW();
}

void TesteOroloc3D_NS::printSol(SolucaoNS::Solucao &sol)
{

    std::ofstream file(input.strSolOroloc3D_output);
    assertm(!file.is_open(), "Its not possible to open the file: " << input.strSolOroloc3D_output);

    auto writeNewSeparation = [&]()
    {
        file << "\n----------------------------------------------------------------------"
                "----"
                "-----------------------------------------\n";
    };

    file << "Name: \t\t\t\t " << input.strInst << "\n";
    file << "Problem: \t\t\t 3L-CVRP\nNumber_of_used_Vehicles: \t " << instanciaG.numVeiculos
         << "\n";
    file << "Total_Travel_Distance: \t\t " << std::format("{}", sol.distTotal) << "\n";
    file << "Calculation_Time: \t\t -1\nTotal_Iterations: \t\t -1\nConstraintSet: \t\t\t "
            "UNKNOWN\n";
    writeNewSeparation();

    std::map<InstanceNS::Rotation, int> mapRotToRotation_axis;
    mapRotToRotation_axis[InstanceNS::Rot0] = 0;
    mapRotToRotation_axis[InstanceNS::Rot2] = 3;
    mapRotToRotation_axis[InstanceNS::Rot1] = 1;

    for(int i = 0; i < instanciaG.numVeiculos; ++i)
    {
        Rota &rota = sol.vetRota[i];
        Bin  &bin = sol.vetBin[i];

        file << "Tour_Id:\t" << i + 1 << "\n";
        file << "No_of_Customers:\t" << (rota.numPos - 2) * !bin.vazio() << "\n";
        file << "No_of_Items:\t" << bin.numItens << "\n";
        file << "Customer_Sequence:\t";
        for(int k = 1; k < (rota.numPos - 1); ++k)
            file << rota.vetRota[k] << "\t";

        if(!bin.vazio())
        {

            file << "\n\n";
            file << "CustId	Id	TypeId	Rotated	x	y	z	Length	Width	"
                    "Height	mass	Fragility	LoadBearingStrength\n";

            for(int k = 0; k < bin.numItens; ++k)
            {
                Item &item = instanciaG.vetItens[bin.vetItemId[k]];
                file << item.customer << " \t " << item.oroloc3D_item_id - 1 << " \t "
                     << item.oroloc3D_item_id;
                file << " \t " << mapRotToRotation_axis[bin.vetRotacao[k]] << " \t "
                     << (int)bin.vetPosItem[k].vetDim[0];
                file << " \t " << (int)bin.vetPosItem[k].vetDim[1] << " \t "
                     << (int)bin.vetPosItem[k].vetDim[2];
                file << " \t " << item.vetDim[0] << " \t " << item.vetDim[1] << " \t "
                     << item.vetDim[2] << " \t " << item.weight;
                file << " \t 0 \t -1\n";
            }
        }

        file << "\n";
        writeNewSeparation();
    }

    file.close();
}

void TesteOroloc3D_NS::writeSoltionOroloc2(const SolucaoNS::Solucao &solution,
                                           const std::string        &out)
{

    std::ofstream file(input.strOutputFolder+"/CSV/" + input.strInst + "_" + out + ".csv");
    file << "item_id; truck_id; unload; px; py; pz; dx; dy; dz\n";

    for(int i = 0; i < solution.vetRota.size(); ++i)
    {
        const Rota &route = solution.vetRota[i];
        const Bin  &bin = solution.vetBin[i];

        if(bin.vazio() || route.numPos <= 2)
            continue;
        // VectorI vetItems;
        // Vector<Array<double, 8>> vetPos;
        // VectorI vetUnload;

        // vetItems.reserve(10);
        // vetPos.reserve(10);

        for(int j = (route.numPos - 1); j >= 0; --j)
        {
            // Get all the items from customer in position j
            int customer = route.vetRota[j];

            for(int t = 0; t < bin.numItens; ++t)
            {
                int          itemId = bin.vetItemId[t];
                std::string &orolocId = instanciaG.vetItens[itemId].oroloc3D_item_id_str;
                if(instanciaG.vetItens[itemId].customer == customer)
                {
                    double px = bin.vetPosItem[t].vetDim[0];
                    double py = bin.vetPosItem[t].vetDim[1];
                    double pz = bin.vetPosItem[t].vetDim[2];

                    double dx = instanciaG.vetItens[itemId].getDimRotacionada(0, bin.vetRotacao[t]);
                    double dy = instanciaG.vetItens[itemId].getDimRotacionada(1, bin.vetRotacao[t]);
                    double dz = instanciaG.vetItens[itemId].getDimRotacionada(2, bin.vetRotacao[t]);

                    file << std::format(
                        "{}; {}; {}; {:.2f}; {:.2f}; {:.2f}; {:.2f}; {:.2f}; {:.2f}\n",
                        orolocId,
                        (i + 1),
                        j,
                        px,
                        py,
                        pz,
                        dx,
                        dy,
                        dz);

                    /*
                    vetPos.push_back({px, py, pz, dx, dy, dz});
                    vetItems.push_back(itemId);
                    vetUnload.push_back(t);
                    */
                }
            }
        }
    }

    file.close();
}

void TesteOroloc3D_NS::writeToFile(const std::string &str, const std::string &strFile)
{
    std::ofstream file(strFile);
    if(!file.is_open())
    {
        std::printf("Cant open file: %s\n", strFile.c_str());
        PRINT_THROW();
    }

    file << str;
    file.close();
}

void TesteOroloc3D_NS::writePlot(SolucaoNS::Solucao &sol, std::string &file)
{

    for(int k = 0; k < instanciaG.numVeiculos; ++k)
    {
        Bin        &bin = sol.vetBin[k];
        std::string binPlot = bin.printPlot();
        writeToFile(binPlot, file + "_veic_" + std::to_string(k) + ".txt");
    }
}

bool TesteOroloc3D_NS::testSequencial(SolucaoNS::Bin 		&binRef,
                                      SolucaoNS::Bin 		&bin,
                                      SolucaoNS::Rota		&rota)
{
    RandNs::startEngine(RandNs::estado_, true);


    // Extract vector of items
    static VectorI vetItems(instanciaG.numItens);
    static VectorI vetItems2(instanciaG.numItens);
    static VectorI vetNumItems(instanciaG.numClientes);
    static VectorI vetCust(instanciaG.numClientes);

    int sizeVetItems = 0;
    int nextCust = 0;

    for(int i=(rota.numPos-2); i > 0; --i)
    {
        int cust = rota.vetRota[i];
        VectorI vetTempItems;

        vetCust[nextCust] = cust;

               // Extract all the items of cust
        for(int t=0; t < binRef.numItens; ++t)
        {
            int itemId = binRef.vetItemId[t];

            if(instanciaG.vetItens[itemId].customer == cust)
            {
                vetTempItems.push_back(itemId);
            }
        }
        vetNumItems[nextCust] = vetTempItems.size();
        nextCust += 1;

        for(int item:vetTempItems)
        {
            vetItems[sizeVetItems] = item;
            sizeVetItems += 1;
        }

    }

           //std::printf("vetItems: %s\n\n", vetItems.printN(sizeVetItems).c_str());

    for(int it=0; it < 10; ++it)
    {
        bin.reset();
        Vector<Bin> vet(1);
        bin.addEp(PontoZero);
        vet[0].addEp(PontoZero);

               //if(packItemsIntoBin(bin, rota, vetItems, sizeVetItems, false))
               //    return true;

        int size = 0;
        Rota rota2;
        rota2.reset();

        auto funcAddCust = [](Rota& rota, int cust)
        {
            // Shift elements to the right
            for (int i = (rota.numPos-1); i > 0; --i)
                rota.vetRota[i+1] = rota.vetRota[i];

                   // Insert the new customer at index 1 and update the position count
            rota.vetRota[1] = cust;
            rota.numPos += 1;
        };

        bool inviavel = false;
        for(int cust=0; cust < nextCust; ++cust)
        {
            int ini = size;
            size += vetNumItems[cust];
            int end = size-1;
            funcAddCust(rota2, vetCust[cust]);

            //std::printf("Route: %s\n", rota2.printRota(false).c_str());

            int sizeVetItems2 = 0;
            for(int i=ini; i <= end; ++i)
            {
                vetItems2[sizeVetItems2] = vetItems[i];
                //std::printf("%d ", vetItems2[sizeVetItems2]);
                sizeVetItems2 += 1;
            }
            //std::printf("\n\n");
            if(!ga(bin, rota2, &vetItems2, sizeVetItems2, &vet))
            {
                inviavel = true;
                break;
            }
            else
            {
                //std::printf("\tFEASIBLE\n");
                copiaBin(vet[0], bin);
            }

        }

        if(!inviavel)
        {
            if(!checkIfPackedAllTheItems(vet[0], vetItems, sizeVetItems))
            {
                std::printf("ERRO IN SEQUENCE BRKGA!\n BIN DONT HAVE ALL THE ITEMS!\n\n");
                PRINT_THROW();
            }
            // std::printf("BRKGA: \n");
            if(!vet[0].checkFeasibility(&rota, false, false, nullptr))
            {
                std::printf("ERRO IN SEQUENCE BRKGA!\n");
                PRINT_THROW();
            }

            std::printf("FEASIBLE!!!\n");
            copiaBin(vet[0], bin);
            return true;
        }


        //printVetPackingErros();

    }

    //PRINT_THROW();


    return false;

}
