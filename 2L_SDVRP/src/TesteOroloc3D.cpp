#include "OPP_CP_3D.h" // must precede c_api.h (global using ParseInputNS clashes with or-tools File)
#include "OPP_CP_3D2.h"
#include "TesteOroloc3D.h"
#include "AxleWeights.h"
#include "ConstrutivoBin.h"
#include "ConstrutivoBin2.h"
#include "DualFeasibleFunctions.h"
#include "GA.h"
#include "GA2.h"
//#include "IBM_CpOptimizer.h"
#include "InputOutput.h"
//#include "MILP.h"
#include "RandomKey.h"
#include "SCIP.h"
#include "Solucao.h"
#include "c_api.h"
#include "Model2MILP.h"
#include <ctime>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <omp.h>
#include <sstream>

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

constexpr bool RunIrace 		= false;   // true: only the BRKGA (model BrkgaModel), cost to --outputIrace
constexpr bool PrintBrkgaStat 	= false;
// BRKGA used by irace and by testeOroloc3D_2 (model 4):
//   1 = BRKGA of model 1 (GA.cpp): feasible at every stop, the items do not move;
//   2 = BRKGA of model 2 (GA2.cpp): feasible at every stop, the items can move.
constexpr int  BrkgaModel 		= 2;
// testeOroloc3D_2 (RunIrace = false): which models run on every truck
constexpr bool RunCpModels 		= true;    // the CP models listed in CpModels
constexpr int  CpModels[]		= {2};     // subset of {0, 1, 2}, in this order
constexpr bool RunMilp 			= false;   // MILP of model 2 (model 3), with RunCpModels and --modelType 3
constexpr bool RunBrkga 		= false;   // the BRKGA of BrkgaModel, as model 4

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
    // loading at every stop: vetPos[s][i] = {x, y, z, rot} (rot = -1: not on board)
    std::vector<std::vector<Array<int, 4>>> vetPos;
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

// vetPos[s][i] = {x, y, z, rot} of item vetItems[i] at stop s (rot = -1: not on board)
TesteOroloc3D_NS::StopLoading toStopLoading(const std::vector<std::vector<Array<int, 4>>> &vetPos,
                                            const VectorI &vetItems, int numItems)
{
    TesteOroloc3D_NS::StopLoading stops(vetPos.size());
    for(int s = 0; s < (int)vetPos.size(); ++s)
        for(int i = 0; i < numItems; ++i)
            if(vetPos[s][i][3] >= 0)
                stops[s].push_back({vetItems[i], vetPos[s][i][0], vetPos[s][i][1],
                                    vetPos[s][i][2], vetPos[s][i][3]});
    return stops;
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
    res.vetPos  = vetPos;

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

// Runs the CP models 0, 1 and 2 on every truck of the solution read by readSolOroloc3D_3
// (--modelType 3 also runs the MILP of model 2, MathOpt + Gurobi, as a fourth model):
//   0: ContainerLoadingCP, the loading is checked only at the loading point;
//   1: ContainerLoadingCP, one loading checked at every stop;
//   2: ContainerLoadingCP_MultDrop, feasible at every stop, the items can move between stops
//      (minimize the movement);
//   3: Model2MILP (model 2 as a MILP).
// input.modelType is set to the model before each run (it is read by the CP model, OPP_CP_3D,
// and by the checker, Bin::checkFeasibility) and restored at the end.
// Output:
//   <out>/oroloc3D.csv              one line per truck with the results of every model
//                                   (header written when the file is new)
// and one set of files per model m:
//   <out>/CSV/<inst>_model<m>.csv   item positions (writeSoltionOroloc2)
//   <out>/Plot/Model<m>/<inst>.txt  solution in the Oroloc3D format (printSol)
void TesteOroloc3D_NS::testeOroloc3D_2()
{
    // setClassical3DPackingProblem();
    setOroloc3DProblem(true);

    std::printf("testeOroloc3D_2\n");

    Solucao sol;
    readSolOroloc3D_3(sol);

    // 0, 1, 2: CP models; 3: MILP of model 2; 4: BRKGA of model BrkgaModel
    std::vector<int> vetModels;
    if constexpr(RunCpModels)
    {
        vetModels.assign(std::begin(CpModels), std::end(CpModels));
        if(RunMilp && input.modelType == 3)
            vetModels.push_back(3);
    }
    if constexpr(RunBrkga)
        vetModels.push_back(4);
    // Name in the summary header and in the CSV / Plot file names
    auto modelLabel = [](int model) {
        return model == 4 ? std::format("BRKGA{}", BrkgaModel) : std::format("M{}", model);
    };
    // The items move between stops: objective columns and one CSV block per stop
    auto modelMoves = [](int model) { return model == 2 || model == 3 || (model == 4 && BrkgaModel == 2); };

    const int numModels = (int)vetModels.size();
    std::vector<Solucao> vetSolModel(numModels);   // loading found by each model
    for(Solucao &solM : vetSolModel)
        solM.copiaSolucao(sol);

    // Per model: trucks with a feasible (checked) loading, trucks run
    std::vector<int> vetNumFeasible(numModels, 0);
    // Loading at every stop (models where the items move): vetStopLoad[m][truck]
    std::vector<std::vector<StopLoading>> vetStopLoad(numModels,
                                                      std::vector<StopLoading>(sol.vetBin.size()));
    int              numTrucks = 0;
    notFeasibleG = 0;                 // irace: trucks without a feasible BRKGA loading
    double sumResidualFailed = 0.0;   // irace: sum over failed trucks of r/(1+r)
    int    numFeasibleG = 0;          // irace: trucks with a feasible BRKGA loading
    double sumMoveFeasible = 0.0;     // irace (model 2): sum over feasible trucks of the
                                      // normalized movement move/(moveNorm+1), in [0,1)
    double totalMovement = 0.0;       // irace (model 2): movement of the feasible trucks (cm)

    // oroloc3D.csv: models 0 and 1 -> Status; Time; models 2 and 3 (movement of the items between
    // stops) also Objective; LB; UB; MovedItems
    const std::string summaryFile = input.strOutputFolder + "/oroloc3D.csv";

    // orolocInfeasible.csv: for every model proven INFEASIBLE (models 0, 1, 2), the constraints
    // whose removal makes it feasible. Each active constraint is removed alone; only if none of
    // them works, every pair is removed. FeasibleWithout: the single constraints (or the pairs,
    // "A+B") separated by " | ", NONE if no single constraint or pair works. Time: total time
    // of the relaxed solves (each with the time limit of the model; TIME_LIMIT = not feasible).
    const std::string infeasibleFile = input.strOutputFolder + "/orolocInfeasible.csv";
    struct Constraint
    {
        const char *name;
        bool       *flag;   // input flag read by the models and by the checker
    };
    const std::vector<Constraint> vetConstraints = {
        {"Lifo", &input.lifo},
        {"AxleWeights", &input.axleWights},
        {"BalancedLoading", &input.balancedLoading},
        {"Compactness", &input.compactness},
        {"Support", &input.support}};   // Fragility is never removed
    std::string       strHeader = "Inst; Seed; TruckId; NumberOfItems";
    for(int model : vetModels)
    {
        const std::string lb = modelLabel(model);
        strHeader += std::format("; {0}_Status; {0}_Time", lb);
        if(modelMoves(model))
            strHeader += std::format("; {0}_Objective; {0}_LB; {0}_UB; {0}_MovedItems", lb);
    }

    if constexpr(!RunIrace)
    {
        std::cout << "Veic: " << instanciaG.vetDimVeiculo << "\n";
        // New file: the date of the run = the name of the output folder (e.g. Testes/13_12_2026
        // -> 13_12_2026; a trailing '/' is ignored), then the header
        std::filesystem::path outPath(input.strOutputFolder);
        if(outPath.filename().empty())
            outPath = outPath.parent_path();
        std::ostringstream strDate;
        strDate << "Date: " << outPath.filename().string();
        if(!std::filesystem::exists(summaryFile))
        {
            appendToFile(summaryFile, strDate.str());
            appendToFile(summaryFile, strHeader);
        }
        // only the CP models 0, 1, 2 are relaxed when infeasible
        if(RunCpModels && !std::filesystem::exists(infeasibleFile))
        {
            appendToFile(infeasibleFile, strDate.str());
            appendToFile(infeasibleFile,
                         "Inst; Seed; TruckId; NumberOfItems; Model; FeasibleWithout; NumTried; Time");
        }
    }

    const int  modelTypeSave = input.modelType;
    const bool inputAxleWights = input.axleWights;

    for(int veic = 0; veic < sol.vetBin.size(); ++veic)
    {
        if(input.truck >= 0 && veic != input.truck)
            continue;

        Bin  &bin = sol.vetBin[veic];
        Rota &rotaSol = sol.vetRota[veic];

        if(bin.vazio() && rotaSol.numPos <= 2)
            continue;

        if constexpr(!RunIrace)
            std::printf("%s\n\n", rotaSol.printRota().c_str());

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
                std::printf("\n");
            }
        }
        else
        {
            numItems = copiaItensCliente(rotaSol.vetRota[1], vetItemsCp);
            if constexpr(!RunIrace)
                std::printf("Cliente unico\n");
        }

        const VectorI vetItems = vetItemsCp;
        numTrucks += 1;

        const std::string truckPrefix =
            std::format("{}; {}; {}; {}", input.strInst, RandNs::estado_, veic, numItems);
        std::string output = truckPrefix;

        // irace: only the BRKGA, model BrkgaModel (1: GA.cpp, 2: GA2.cpp)
        if constexpr(RunIrace)
        {
            const double startGa = omp_get_wtime();
            bool         feasibleGa = false;
            double       residual = 0.0;
            double       moveNorm = 0.0;   // model 2: normalized movement, in [0,1)
            double       movement = 0.0;   // model 2: movement (cm)
            std::string  extra;

            if constexpr(BrkgaModel == 2)
            {
                static Vector<Bin> vetBinStop(10);
                if((int)vetBinStop.size() < rotaSol.numPos)
                    vetBinStop = Vector<Bin>(rotaSol.numPos);
                GA2_NS::Ga2Result  res;
                feasibleGa = GA2_NS::ga2(bin, rotaSol, vetItems, numItems, vetBinStop, &res);
                if(feasibleGa && !res.checkOk)
                {
                    std::printf("Error in the BRKGA (model 2), the loading failed the check!\n");
                    PRINT_THROW();
                }
                residual = res.residual;
                if(feasibleGa)
                {
                    moveNorm = res.objective;   // feasible: move / (moveNorm + 1)
                    movement = res.movement;
                }
                if(feasibleGa)
                    extra = std::format("; movement: {:.0f} cm; moved items: {}; optimal: {}",
                                        res.movement, res.movedItems, (int)res.optimal);
                extra += std::format("; generations: {}", res.generations);
            }
            else
            {
                input.modelType = 1;
                RandNs::startEngine(RandNs::estado_, true);
                Bin binGa;
                copiaBin(bin, binGa);
                feasibleGa = ga(binGa, rotaSol, &vetItems, numItems);
                if(feasibleGa && !checkIfPackedAllTheItems(binGa, vetItems, numItems))
                {
                    std::printf("Error in the BRKGA, the bin dont have all the items!\n");
                    PRINT_THROW();
                }
                residual = GA_NS::lastBestUnweighted;
            }
            const double timeGa = omp_get_wtime() - startGa;

            if(!feasibleGa)
            {
                notFeasibleG += 1;
                sumResidualFailed += residual / (1.0 + residual);
            }
            else
            {
                numFeasibleG += 1;
                sumMoveFeasible += moveNorm;
                totalMovement += movement;
            }
            if(feasibleGa)
                std::printf("Truck %d (%d items): BRKGA FEASIBLE; time: %.2f s%s\n", veic, numItems,
                            timeGa, extra.c_str());
            else
                std::printf("Truck %d (%d items): BRKGA NOT FEASIBLE; residual: %.4f; time: %.2f s%s\n",
                            veic, numItems, residual, timeGa, extra.c_str());
            input.modelType = modelTypeSave;
            continue;
        }

        RandNs::startEngine(RandNs::estado_, true);
        VectorI vetSumAreasLeft(numItems, 0);
        VectorI vetSumAreasLeft2(numItems, 0);

        // Loading of the input solution (checked with the model type given in the command line)
        const bool feasibleInput = bin.checkFeasibility(&rotaSol, false, true);
        if constexpr(!RunIrace)
        {
            std::printf("Veic %d:\n", veic);
            std::printf("Bin check (input solution): %d\n", feasibleInput);
        }

        std::vector<Cuboid>   vetCuboids;
        Collections::IdVector stopIds;

        if(!bin.vazio())
            convertVectorOfItensToVectorOfCuboids(bin.vetItemId, vetCuboids, numItems, rotaSol);
        else
            convertVectorOfItensToVectorOfCuboids(vetItems, vetCuboids, numItems, rotaSol);

        if constexpr(!RunIrace)
        {
            int dualFeasible = check(vetItems);
            if(!dualFeasible)
                std::printf("Dual Infeasible\n");
            else
                std::printf("Dual feasible\n");
        }

        for(int i = 1; i < rotaSol.numPos - 1; ++i)
            stopIds.push_back(rotaSol.vetRota[i]);

        InputParameters inputParam;
        inputParam.ContainerLoading.LoadingProblem.Variant =
            LoadingProblemParams::VariantType::AllConstraints;
        inputParam.SetLoadingFlags();
        //        inputParam.ContainerLoading.CPSolver.Threads = 4;   // CP models (0, 1, 2)

        LoadingChecker loadingChecker(inputParam.ContainerLoading);
        Container      container((int)instanciaG.vetDimVeiculo[0],
                                 (int)instanciaG.vetDimVeiculo[1],
                                 (int)instanciaG.vetDimVeiculo[2],
                                 (int)instanciaG.maxPayload);

        double int_fk, int_fFA, int_fRA, int_fTA;
        input.axleWights = true;

        // Solves model 0, 1 or 2 with the current input flags (some constraints removed) and
        // checks the loading with the same flags. Returns FEASIBLE, INFEASIBLE, TIME_LIMIT or
        // INFEASIBLE* (the loading failed the checker).
        auto solveRelaxed = [&](int model, const Bin &binModel) -> std::string
        {
            std::vector<Cuboid> cuboidsR = vetCuboids;   // the models change the cuboids
            Rota                rotaR(rotaSol);
            Bin                 binR;   // Bin cannot be copied: copiaBin
            copiaBin(binModel, binR);
            binR.reset();

            if(model == 2)
            {
                MultDropResult res = solveMultDrop(inputParam.ContainerLoading.CPSolver,
                                                   container, cuboidsR, vetItems, numItems,
                                                   rotaR, binR, input.cpSatTime);
                if(res.status != LoadingStatus::FeasOpt)
                    return res.status == LoadingStatus::Infeasible ? "INFEASIBLE" : "TIME_LIMIT";
                return res.checkOk ? "FEASIBLE" : "INFEASIBLE*";
            }

            std::vector<Array<int, 4>> arr;
            VectorI                    sumAreas(numItems, 0), sumAreas2(numItems, 0);
            double                     fk, fFA, fRA, fTA;
            const LoadingStatus        st = loadingChecker.ConstraintProgrammingSolver(
                PackingType::Complete, container, stopIds, cuboidsR, input.cpSatTime, arr, fk,
                fFA, fRA, fTA, sumAreas);
            if(st != LoadingStatus::FeasOpt)
                return st == LoadingStatus::Infeasible ? "INFEASIBLE" : "TIME_LIMIT";

            for(int item = 0; item < (int)arr.size(); ++item)
            {
                binR.vetPosItem[item].set(arr[item][0], arr[item][1], arr[item][2]);
                binR.vetRotacao[item] = (InstanceNS::Rotation)arr[item][3];
                binR.vetItemId[item] = vetItems[item];
                binR.numItens += 1;
            }
            binR.computeLoadingBalancing();
            return binR.checkFeasibility(&rotaR, false, true, &sumAreas2) ? "FEASIBLE"
                                                                         : "INFEASIBLE*";
        };

        std::string statusModel1;   // OROLOC_DIAG: model 1 vs model 2 with no moves
        for(int m = 0; m < numModels; ++m)
        {
            const int model = vetModels[m];
            // read by the CP model, by the BRKGA and by the checker
            input.modelType = model == 4 ? BrkgaModel : model;

            Bin  &binCp = vetSolModel[m].vetBin[veic];
            Rota &rota = vetSolModel[m].vetRota[veic];
            binCp.reset();
            std::fill(vetSumAreasLeft.begin(), vetSumAreasLeft.end(), 0);
            std::fill(vetSumAreasLeft2.begin(), vetSumAreasLeft2.end(), 0);

            if constexpr(!RunIrace)
                std::printf("\nModel %d, truck %d:\n", model, veic);

            // Own copy of the cuboids: the CP models change them (BuildModel: pos -= 1)
            std::vector<Cuboid> cuboidsM = vetCuboids;

            std::vector<Array<int, 4>> vetArray;
            LoadingStatus              status;
            MultDropResult             multDrop;
            Model2MILP_NS::MILPResult  milpRes;
            bool                       milpCheckOk = false;
            int                        milpMovedItems = 0;
            // BRKGA (model 4)
            bool                       brkgaFeasible = false;
            GA2_NS::Ga2Result          ga2Res;

            const double ompStart = omp_get_wtime();

            if(model == 2)
            {
                multDrop = solveMultDrop(inputParam.ContainerLoading.CPSolver, container,
                                         cuboidsM, vetItems, numItems, rota, binCp,
                                         input.cpSatTime);
                status = multDrop.status;
                vetArray = multDrop.vetPos0;
            }
            else if(model == 3)
            {
                // MILP of model 2 (MathOpt); its loading is checked at every stop.
                const std::vector<Cuboid> &cuboidsPos1 = cuboidsM;   // pos 1-based
                // Overlap areas linearized (binary expansion, pure MILP) by default;
                // MILP_LINEAR=0: non-convex quadratic constraints (Gurobi NonConvex)
                const char *lin = std::getenv("MILP_LINEAR");
                const bool  linearProducts = !(lin && std::string(lin) == "0");
                std::printf("Model2MILP: overlap areas %s\n",
                            linearProducts ? "linear (binary expansion, MILP)"
                                           : "quadratic (non-convex MIQCP)");
                Model2MILP_NS::Model2MILP milp(container, cuboidsPos1, input.minSupportArea,
                                              input.minLeftSupportArea, linearProducts);
                // MILP_SOLVER=scip: SCIP instead of Gurobi (e.g. without a license)
                if(const char *sv = std::getenv("MILP_SOLVER"); sv && std::string(sv) == "scip")
                    milp.SetSolver(operations_research::math_opt::SolverType::kGscip);
                milpRes = milp.Solve(input.cpSatTime,
                                     inputParam.ContainerLoading.CPSolver.Threads,
                                     true);   // solver log (Gurobi / SCIP)

                if(milpRes.feasible)
                {
                    std::vector<int> numOnBoard(milp.GetNumStops(), 0);
                    for(const Cuboid &c : cuboidsPos1)
                        for(int st = 0; st < c.pos; ++st)   // pos 1-based
                            numOnBoard[st] += 1;

                    long objective = 0;
                    bool ok = checkLoadingAtStops(milpRes.vetPos, numOnBoard, vetItems, numItems,
                                                  rota, binCp, objective, milpMovedItems);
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
                            "moved items %d, solve %.2f s\n",
                            milp.GetNumStops(), milpRes.status.c_str(), milpRes.objective,
                            milpRes.bound, milpMovedItems, milpRes.time);

                status = milpRes.feasible     ? LoadingStatus::FeasOpt
                         : milpRes.infeasible ? LoadingStatus::Infeasible
                                              : LoadingStatus::Unknown;
                if(milpCheckOk)
                    vetStopLoad[m][veic] = toStopLoading(milpRes.vetPos, vetItems, numItems);
            }
            else if(model == 4)
            {
                // BRKGA: a heuristic, so no solution is not a proof (status Unknown)
                RandNs::startEngine(RandNs::estado_, true);
                if constexpr(BrkgaModel == 2)
                {
                    static Vector<Bin> vetBinStop(10);
                    if((int)vetBinStop.size() < rota.numPos)
                        vetBinStop = Vector<Bin>(rota.numPos);
                    brkgaFeasible = GA2_NS::ga2(bin, rota, vetItems, numItems, vetBinStop, &ga2Res) &&
                                    ga2Res.checkOk;
                    if(brkgaFeasible)
                    {
                        // loading of every stop; binCp = loading at stop 0
                        StopLoading &stops = vetStopLoad[m][veic];
                        stops.assign(rota.numPos - 2, {});
                        for(int st = 0; st < rota.numPos - 2; ++st)
                        {
                            const Bin &b = vetBinStop[st];
                            for(int k = 0; k < b.numItens; ++k)
                                stops[st].push_back({b.vetItemId[k], (int)b.vetPosItem[k].vetDim[0],
                                                     (int)b.vetPosItem[k].vetDim[1],
                                                     (int)b.vetPosItem[k].vetDim[2],
                                                     (int)b.vetRotacao[k]});
                        }
                        copiaBin(vetBinStop[0], binCp);
                    }
                }
                else
                {
                    Bin binGa;
                    copiaBin(bin, binGa);
                    brkgaFeasible = ga(binGa, rota, &vetItems, numItems) &&
                                    checkIfPackedAllTheItems(binGa, vetItems, numItems);
                    if(brkgaFeasible)
                        copiaBin(binGa, binCp);
                }
                status = brkgaFeasible ? LoadingStatus::FeasOpt : LoadingStatus::Unknown;
            }
            else
            {
                status = loadingChecker.ConstraintProgrammingSolver(
                    PackingType::Complete, container, stopIds, cuboidsM, input.cpSatTime,
                    vetArray, int_fk, int_fFA, int_fRA, int_fTA, vetSumAreasLeft);
            }

            const double tempoCpu = omp_get_wtime() - ompStart;

            std::string strStatus;
            if(status != LoadingStatus::FeasOpt)
            {
                strStatus = status == LoadingStatus::Infeasible ? "INFEASIBLE"
                            : model == 4                        ? "NOT_FOUND"
                                                                : "TIME_LIMIT";
                binCp.reset();
            }
            else if(model == 4)
            {
                // BRKGA: binCp already holds its loading (stop 0 for BrkgaModel 2, checked
                // at every stop by ga2); model 1: checked at every stop here.
                const bool feasible = BrkgaModel == 2
                                          ? brkgaFeasible
                                          : binCp.checkFeasibility(&rota, false, true,
                                                                   &vetSumAreasLeft2);
                if(feasible)
                {
                    strStatus = "FEASIBLE";
                    vetNumFeasible[m] += 1;
                }
                else
                {
                    strStatus = "INFEASIBLE*";   // the BRKGA's loading failed the checker
                    binCp.reset();
                    vetStopLoad[m][veic].clear();
                }
            }
            else
            {
                binCp.numItens = 0;
                for(int item = 0; item < (int)vetArray.size(); ++item)
                {
                    const Array<int, 4> &array = vetArray[item];
                    binCp.vetPosItem[item].set(array[0], array[1], array[2]);
                    binCp.vetRotacao[item] = (InstanceNS::Rotation)array[3];
                    binCp.vetItemId[item] = vetItems[item];
                    binCp.numItens += 1;
                }
                binCp.computeLoadingBalancing();

                // Models 2 and 3: every stop was already checked (binCp = loading at stop 0)
                const bool feasible =
                    model == 2   ? multDrop.checkOk
                    : model == 3 ? milpCheckOk
                                 : binCp.checkFeasibility(&rota, false, true, &vetSumAreasLeft2);
                if(feasible)
                {
                    strStatus = "FEASIBLE";
                    vetNumFeasible[m] += 1;
                    if(model == 2)
                        vetStopLoad[m][veic] = toStopLoading(multDrop.vetPos, vetItems, numItems);
                }
                else
                {
                    strStatus = "INFEASIBLE*";   // the model's loading failed the checker
                    binCp.reset();
                }
            }


            // Proven infeasible: remove one constraint at a time, then (if none works) pairs.
            if(!RunIrace && strStatus == "INFEASIBLE" && model <= 2)
            {
                std::vector<int> vetOn;   // active constraints
                for(int k = 0; k < (int)vetConstraints.size(); ++k)
                    if(*vetConstraints[k].flag)
                        vetOn.push_back(k);

                const double relaxStart = omp_get_wtime();
                int          numTried = 0;
                auto         tryWithout = [&](const std::vector<int> &vetRemove) -> bool
                {
                    std::string name;
                    for(int k : vetRemove)
                    {
                        *vetConstraints[k].flag = false;
                        name += (name.empty() ? "" : "+") + std::string(vetConstraints[k].name);
                    }
                    const double      t0 = omp_get_wtime();
                    const std::string st = solveRelaxed(model, binCp);
                    for(int k : vetRemove)
                        *vetConstraints[k].flag = true;
                    numTried += 1;
                    std::printf("Model %d without %s: %s, %.2f s\n", model, name.c_str(),
                                st.c_str(), omp_get_wtime() - t0);
                    return st == "FEASIBLE";
                };

                std::vector<std::string> vetFeasibleWithout;
                for(int k : vetOn)
                    if(tryWithout({k}))
                        vetFeasibleWithout.push_back(vetConstraints[k].name);

                if(vetFeasibleWithout.empty())
                {
                    for(int a = 0; a < (int)vetOn.size(); ++a)
                        for(int b = a + 1; b < (int)vetOn.size(); ++b)
                            if(tryWithout({vetOn[a], vetOn[b]}))
                                vetFeasibleWithout.push_back(
                                    std::string(vetConstraints[vetOn[a]].name) + "+" +
                                    vetConstraints[vetOn[b]].name);
                }

                std::string strWithout;
                for(const std::string &str : vetFeasibleWithout)
                    strWithout += (strWithout.empty() ? "" : " | ") + str;
                if(strWithout.empty())
                    strWithout = "NONE";

                appendToFile(infeasibleFile,
                             std::format("{}; {}; {}; {}; {:.4f}", truckPrefix, model, strWithout,
                                         numTried, omp_get_wtime() - relaxStart));
            }

            // Objective; LB; UB; MovedItems: movement of the items between stops (models 2 and
            // 3). UB = best solution found (= objective), LB = solver bound (also without a
            // solution, at the time limit); "-" when not available.
            std::string strObj = "-; -; -; -";   // models 0 and 1: not written
            if(model == 2 && status == LoadingStatus::FeasOpt)
                strObj = std::format("{:.0f}; {:.0f}; {:.0f}; {}", multDrop.objective,
                                     multDrop.bound, multDrop.objective, multDrop.movedItems);
            else if(model == 2 && status == LoadingStatus::Unknown)
                strObj = std::format("-; {:.0f}; -; -", multDrop.bound);
            else if(model == 3 && milpRes.feasible)
                strObj = std::format("{:.0f}; {:.0f}; {:.0f}; {}", milpRes.objective,
                                     milpRes.bound, milpRes.objective, milpMovedItems);
            else if(model == 4 && BrkgaModel == 2 && strStatus == "FEASIBLE")
                strObj = std::format("{:.0f}; -; {:.0f}; {}", ga2Res.movement, ga2Res.movement,
                                     ga2Res.movedItems);   // heuristic: no lower bound

            if(model == 1)
                statusModel1 = strStatus;

            // OROLOC_DIAG=1: model 1 infeasible but model 2 found a loading with no moves, which
            // is a model 1 solution (it passed the checker at every stop). Model 1 is solved
            // with that loading fixed: with every constraint, then with one group at a time
            // (geometry and fragility always on). A group that rejects it is wrong in model 1.
            if(std::getenv("OROLOC_DIAG") && model == 2 && statusModel1 == "INFEASIBLE" &&
               strStatus == "FEASIBLE" && multDrop.movedItems == 0)
            {
                const std::vector<Array<int, 4>> fixed = multDrop.vetPos0;
                ContainerLoading::Algorithms::cpFixedLoadingG = &fixed;
                input.modelType = 1;
                std::printf("DIAG truck %d: model 1 with the loading of model 2 (no moves)\n", veic);
                std::printf("DIAG   all constraints: %s\n", solveRelaxed(1, binCp).c_str());

                std::vector<bool> saved;
                for(const auto &c : vetConstraints)
                    saved.push_back(*c.flag);
                for(const auto &c : vetConstraints)
                    *c.flag = false;
                std::printf("DIAG   geometry only: %s\n", solveRelaxed(1, binCp).c_str());
                for(size_t k = 0; k < vetConstraints.size(); ++k)
                {
                    if(!saved[k])
                        continue;
                    *vetConstraints[k].flag = true;
                    std::printf("DIAG   only %s: %s\n", vetConstraints[k].name,
                                solveRelaxed(1, binCp).c_str());
                    *vetConstraints[k].flag = false;
                }
                for(size_t k = 0; k < vetConstraints.size(); ++k)
                    *vetConstraints[k].flag = saved[k];

                ContainerLoading::Algorithms::cpFixedLoadingG = nullptr;
                input.modelType = model;
            }

            output += std::format("; {}; {:.4f}", strStatus, tempoCpu);
            if(modelMoves(model))
                output += "; " + strObj;

            if constexpr(!RunIrace)
                std::printf("%s: %s, %.2f s\n", modelLabel(model).c_str(), strStatus.c_str(),
                            tempoCpu);
        }

        if constexpr(!RunIrace)
        {
            std::cout << output << "\n";
            appendToFile(summaryFile, output);
        }

        input.modelType = modelTypeSave;
        input.axleWights = inputAxleWights;

        if constexpr(!RunIrace)
            std::printf("\n\n*************************************\n\n");
    }

    if constexpr(!RunIrace)
    {
        std::filesystem::create_directories(input.strOutputFolder + "/CSV");
        for(int m = 0; m < numModels; ++m)
        {
            const int         model = vetModels[m];
            const std::string name = model == 4 ? std::format("brkga{}", BrkgaModel)
                                                : std::format("model{}", model);
            // Models where the items move: every stop in the CSV
            writeSoltionOroloc2(vetSolModel[m], name, &vetStopLoad[m]);

            // Plot: loading at stop 0
            const std::string dir = model == 4
                ? std::format("{}/Plot/Brkga{}", input.strOutputFolder, BrkgaModel)
                : std::format("{}/Plot/Model{}", input.strOutputFolder, model);
            std::filesystem::create_directories(dir);
            writeToFile(vetSolModel[m].printSol(), dir + "/" + input.strInst + ".txt");

            std::printf("%s: %d of %d trucks feasible\n", modelLabel(model).c_str(),
                        vetNumFeasible[m], numTrucks);
        }
    }
    else
    {
        // irace (BRKGA). Integer part: trucks without a feasible loading.
        // Fraction in [0,1): (residual + movement) / 2, where
        //   residual = mean over the failed trucks of r/(1+r) (how close they got) and
        //   movement = mean over the feasible trucks of move/(moveNorm+1) (model 2; 0 for model 1).
        // So fewer infeasible trucks always win; then smaller residual and less movement.
        const double meanResidual = notFeasibleG > 0 ? sumResidualFailed / notFeasibleG : 0.0;
        const double meanMove = numFeasibleG > 0 ? sumMoveFeasible / numFeasibleG : 0.0;
        const double cost = notFeasibleG + 0.5 * (meanResidual + meanMove);
        std::printf("irace: not feasible: %d; feasible: %d; mean residual: %.4f; "
                    "mean normalized movement: %.4f; total movement: %.0f cm; cost: %.6f\n",
                    notFeasibleG, numFeasibleG, meanResidual, meanMove, totalMovement, cost);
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
    int numUnassigned = 0;   // V2 files: items not loaded in any truck (truck_id = -1)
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

        // V2 (TrasnforSolutionV2): an item that is not loaded has truck_id = -1 and every
        // other field -1. Skip it; V1 files (TrasnforSolution) have no such line.
        if(truck_id == -1)
        {
            numUnassigned += 1;
            continue;
        }

        if(truck_id < 1 || truck_id > (int)sol.vetRota.size())
        {
            std::printf("Error, truck_id(%d) out of range [1, %d], item_id(%d)\n",
                        truck_id, (int)sol.vetRota.size(), item_id);
            PRINT_THROW();
        }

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

    if(numUnassigned > 0)
        std::printf("%d items not loaded (truck_id = -1), skipped; %d items read\n",
                    numUnassigned, lineNum);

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

void TesteOroloc3D_NS::writeSoltionOroloc2(const SolucaoNS::Solucao     &solution,
                                           const std::string            &out,
                                           const std::vector<StopLoading> *vetStops)
{

    std::ofstream file(input.strOutputFolder+"/CSV/" + input.strInst + "_" + out + ".csv");
    // rot: rotation of the item (0 = none, 1 = around the vertical axis); changed: 1 if the
    // position or the rotation differs from the previous stop (models where the items move)
    file << "item_id; truck_id; unload; px; py; pz; dx; dy; dz; stop; rot; changed\n";

    // One row: item, truck, route position of its customer, position, rotated size, stop
    auto writeRow = [&](int itemId, int truck, int j, double px, double py, double pz, int rot,
                        int stop, int changed) {
        const InstanceNS::Rotation r = (InstanceNS::Rotation)rot;
        file << std::format("{}; {}; {}; {:.2f}; {:.2f}; {:.2f}; {:.2f}; {:.2f}; {:.2f}; {}; {}; {}\n",
                            instanciaG.vetItens[itemId].oroloc3D_item_id_str, truck, j, px, py,
                            pz, instanciaG.vetItens[itemId].getDimRotacionada(0, r),
                            instanciaG.vetItens[itemId].getDimRotacionada(1, r),
                            instanciaG.vetItens[itemId].getDimRotacionada(2, r), stop, rot,
                            changed);
    };

    for(int i = 0; i < solution.vetRota.size(); ++i)
    {
        const Rota &route = solution.vetRota[i];
        const Bin  &bin = solution.vetBin[i];

        // The positions change between stops: one block of rows per stop
        if(vetStops && i < (int)vetStops->size() && !(*vetStops)[i].empty())
        {
            const StopLoading &stops = (*vetStops)[i];
            for(int s = 0; s < (int)stops.size(); ++s)
                for(int j = (route.numPos - 1); j >= 0; --j)
                    for(const std::array<int, 5> &it : stops[s])
                        if(instanciaG.vetItens[it[0]].customer == route.vetRota[j])
                        {
                            // same item at the previous stop: moved or rotated?
                            int changed = 0;
                            if(s > 0)
                                for(const std::array<int, 5> &prev : stops[s - 1])
                                    if(prev[0] == it[0])
                                    {
                                        changed = (prev[1] != it[1] || prev[2] != it[2] ||
                                                   prev[3] != it[3] || prev[4] != it[4]);
                                        break;
                                    }
                            writeRow(it[0], i + 1, j, it[1], it[2], it[3], it[4], s, changed);
                        }
            continue;
        }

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
                if(instanciaG.vetItens[itemId].customer == customer)
                {
                    // one loading for the whole route: stop 0
                    writeRow(itemId, i + 1, j, bin.vetPosItem[t].vetDim[0],
                             bin.vetPosItem[t].vetDim[1], bin.vetPosItem[t].vetDim[2],
                             (int)bin.vetRotacao[t], 0, 0);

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
