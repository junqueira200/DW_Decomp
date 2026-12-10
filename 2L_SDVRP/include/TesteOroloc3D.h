#ifndef TESTEOROLOC3D_H
#define TESTEOROLOC3D_H

#include "Instancia.h"
#include "Solucao.h"

#include "BCRoutingParams.h"
#include "LoadingChecker.h"
#include "ProblemParameters.h"
#include <array>
#include <vector>

namespace TesteOroloc3D_NS
{
enum StatusOroloc3D
{
    INFEASIBLE = 0,
    TIME_LIMIT = 1,
    FEASIBLE = 2
};

inline int notFeasibleG = 0;

// void testeOroloc3D();
void testeOroloc3D_2();

void convertVectorOfItensToVectorOfCuboids(const VectorI                         &vetItens,
                                           std::vector<ContainerLoading::Cuboid> &vetCuboids,
                                           int                                    numItems,
                                           SolucaoNS::Rota                       &rota);

bool testSequencial(SolucaoNS::Bin			&binRef,
                    SolucaoNS::Bin			&bin,
                    SolucaoNS::Rota			&rota);

void appendToFile(const std::string &fileName, const std::string &content);
void readSolOroloc3D_2(SolucaoNS::Solucao &sol);
void readSolOroloc3D_3(SolucaoNS::Solucao &sol);
void printSol(SolucaoNS::Solucao &sol);
void writeToFile(const std::string &str, const std::string &strFile);

// Loading of one truck at every stop (models where the items move between stops):
// stops[s] = items in the vehicle at stop s, {itemId, x, y, z, rotation}. Stop s: the vehicle
// arrives at the s-th customer of the route (s = 0: leaves the depot, all items on board).
using StopLoading = std::vector<std::vector<std::array<int, 5>>>;

// <out>/CSV/<inst>_<out>.csv: "item_id; truck_id; unload; px; py; pz; dx; dy; dz; stop".
// vetStops[truck] not empty: one block of rows per stop (the positions change); else the
// loading of solution.vetBin[truck], written as stop 0 (the same at every stop).
void writeSoltionOroloc2(const SolucaoNS::Solucao &solution, const std::string &out,
                         const std::vector<StopLoading> *vetStops = nullptr);
void writePlot(SolucaoNS::Solucao &sol, std::string &file);

} // namespace TesteOroloc3D_NS

#endif // TESTEOROLOC3D_H
