#ifndef MODEL2MILP_H
#define MODEL2MILP_H

// Model 2 as a MILP (MathOpt + Gurobi): multi-drop loading, feasible at every stop, the items
// can be moved between stops, minimizing the movement. Same constraints as
// ContainerLoadingCP_MultDrop (OPP_CP_3D2); the "if b then c" constraints of the CP model are
// Gurobi indicator constraints; the overlap areas (products) are non-convex quadratic
// constraints, or linear with a binary expansion (linearProducts = true: pure MILP).
//
// Gurobi must be loaded before (operations_research::LoadGurobiDynamicLibrary, main.cpp).

#include "Container.h"
#include "sefe_array.h"

#include "ortools/math_opt/cpp/math_opt.h"

#include <optional>
#include <string>
#include <vector>

namespace Model2MILP_NS
{
using ContainerLoading::Model::Container;
using ContainerLoading::Model::Cuboid;
namespace math_opt = operations_research::math_opt;

// Set in main after a Gurobi environment was started (license OK). MathOpt crashes if Gurobi
// has no license, so Model2MILP does not call Gurobi otherwise.
inline bool GurobiAvailable = false;

struct MILPResult
{
    std::string status;            // termination reason (OPTIMAL, INFEASIBLE, TIME_LIMIT, ...)
    bool        feasible = false;  // a primal solution is available
    bool        infeasible = false;// proven infeasible
    double      objective = -1.0;
    double      bound = 0.0;
    double      time = 0.0;
    // vetPos[s][i] = {x, y, z, rot} of item i at stop s (rot = -1: not on board)
    std::vector<std::vector<Array<int, 4>>> vetPos;
};

class Model2MILP
{
  public:
    // items: pos = stop of the item, 1-based (as given to the CP models; not changed).
    // linearProducts: the overlap areas u <= a * b are linear (binary expansion of the
    // integer overlap length b, pure MILP) instead of non-convex quadratic constraints.
    Model2MILP(const Container           &container,
               const std::vector<Cuboid> &items,
               double                     supportArea,
               double                     supportAreaLeft,
               bool                       linearProducts = false);

    // Solves model 2.
    MILPResult Solve(double timeLimit, int threads, bool log);

    // Fixes the loading vetPos[i] = {x, y, z, rot} (one loading, e.g. model 1) at every stop
    // and solves: checks if it is feasible for model 2 (objective 0). If infeasible, computes
    // and prints an irreducible infeasible subsystem (Gurobi IIS).
    MILPResult CheckLoading(const std::vector<Array<int, 4>> &vetPos,
                            double                            timeLimit,
                            int                               threads,
                            bool                              log);

    [[nodiscard]] int GetNumStops() const { return numStops; }

    // Writes the model to fileName (".lp", Gurobi LP format: indicator constraints
    // "b = 1 -> ...", quadratic constraints "[ x * y ]"). Returns false (and prints why) on error.
    bool ExportModel(const std::string &fileName) const;

    // Default Gurobi; kGscip (SCIP) also supports indicator and non-convex quadratic constraints.
    void SetSolver(math_opt::SolverType solver) { mSolver = solver; }

  private:
    struct ItemVars
    {
        math_opt::Variable              x, y, z;
        std::vector<math_opt::Variable> o;   // o[NoRotation], o[RotationZ]
        math_opt::LinearExpression      L, W, H;
    };

    const Container    &mContainer;
    std::vector<Cuboid> mItems;   // pos 0-based
    const double        mSupportArea;
    const double        mSupportAreaLeft;
    const bool          mLinearProducts;

    int                           numStops = 0;
    size_t                        n = 0;
    std::vector<std::vector<int>> vetOfStops;   // items in the vehicle at stop s

    math_opt::Model mModel{"Model2MILP"};
    math_opt::SolverType mSolver = math_opt::SolverType::kGurobi;

    // [s][i]
    std::vector<std::vector<std::optional<ItemVars>>> mVars;
    // [s][(i * n + j) * 3 + d]: 1 <=> end_j(d) <= start_i(d)  (i before j: i "after" j in d)
    std::vector<std::vector<std::optional<math_opt::Variable>>> mBefore;
    // [s][i * n + j]: item i is supported by item j (i on top of j)
    std::vector<std::vector<std::optional<math_opt::Variable>>> mSupport;

    [[nodiscard]] bool OnBoard(int s, int i) const { return mItems[i].pos >= s; }

    // Relative direction (ContainerLoading::Model::RelativeDirection) of the pair (i, j).
    [[nodiscard]] math_opt::Variable Rel(int s, int i, int j, int dir) const;
    [[nodiscard]] math_opt::LinearExpression SupportOr0(int s, int i, int j) const;
    // u <= a * b for overlap lengths a, b (quadratic, or linear if mLinearProducts).
    void AddAreaUpper(math_opt::Variable u, math_opt::Variable a, math_opt::Variable b,
                      const std::string &name);

    void BuildModel();
    void CreateVariables();
    void CreateNoOverlap();
    void CreateSupport();
    void CreateLifo();
    void CreateAxleWeights();
    void CreateBalancedLoading();
    void CreateCompactness();
    void AddObjective();

    MILPResult Run(double timeLimit, int threads, bool log);
};

} // namespace Model2MILP_NS

#endif // MODEL2MILP_H
