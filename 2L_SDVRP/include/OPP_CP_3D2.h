#pragma once

#include "CPServices.h"
#include "OPP_CP_3D.h" // posX, posY, posZ, rot, useValuesFromHeuristic

#include "Container.h"

#include "CPSolverParameters.h"
#include "LoadingStatus.h"
#include "PlacementPoints.h"
#include "safe_vector.h"
#include "sefe_array.h"

#include <array>
#include <set>
#include <tuple>

namespace ContainerLoading
{
using namespace Model;
namespace Algorithms
{
class ContainerLoadingCP_MultDrop
{
  public:
    // Start and end positions of dimension at stop s.
    [[nodiscard]] std::tuple<const ORIntVars1D &, const ORIntVars1D &>
    GetIntVars(DimensionType dimension, int s) const;

    void WriteProtoModel(const operations_research::sat::CpModelProto &protoModel) const;
    // Loading at every stop: vetPos[s][i] = {x, y, z, rotation} of item i at stop s
    // (rotation = -1: item i is not in the vehicle at stop s). fk, fFA, fRA, fTA[s]: axle
    // forces at stop s (if input.axleWights); vetSumAreasLeft[s][i]: compactness area.
    // Checks the model values (end = start + size, axle weights, balanced loading) at
    // every stop.
    void PrintSolution(std::vector<std::vector<Array<int, 4>>> &vetPos,
                       Vector<double>                          &fk,
                       Vector<double>                          &fFA,
                       Vector<double>                          &fRA,
                       Vector<double>                          &fTA,
                       std::vector<VectorI>                    &vetSumAreasLeft);

    void                           ExtractPacking(std::vector<Cuboid> &items) const; // stop 0
    void                           ExtractPackingAtStop(std::vector<Cuboid> &items, int s) const;
    [[nodiscard]] std::vector<int> ExtractSequence() const;

    [[nodiscard]] LoadingStatus Solve();
    [[nodiscard]] double        GetRuntime() const { return mResponse.wall_time(); };
    [[nodiscard]] double        GetObjectiveValue() const { return mResponse.objective_value(); };
    [[nodiscard]] double        GetBestBound() const { return mResponse.best_objective_bound(); };
    [[nodiscard]] int           GetNumStops() const { return numStops; };
    [[nodiscard]] size_t        GetNumOnBoard(int s) const { return vetOfStops[s].size(); };
    // Placed item i at stop s: {x, y, z, x + length, y + width, z + height}.
    [[nodiscard]] std::array<int, 6> GetBox(int s, size_t i) const;
    // Item i is in the vehicle at stop s (it is delivered at stop pos >= s).
    [[nodiscard]] bool OnBoard(int s, size_t i) const { return mItems[i].pos >= s; }

    ContainerLoadingCP_MultDrop
                      (const CPSolverParams      &params,
                       const Container           &container,
                       std::vector<Cuboid> 		 &items,
                       const size_t               numberCustomers,
                       const LoadingFlag          loadingMask,
                       const double               supportArea,
                       const double               maxRuntime,
                       const double               supportAreaLeft)
        : mParams(params), mContainer(container), mItems(items), mNumberCustomers(numberCustomers),
          mEnableFragility(IsSet(loadingMask, LoadingFlag::Fragility)),
          mEnableLifo(IsSet(loadingMask, LoadingFlag::Lifo)),
          mFixedSequence(IsSet(loadingMask, LoadingFlag::Sequence)),
          mEnableSupport(IsSet(loadingMask, LoadingFlag::Support)), mSupportArea(supportArea),
          mMaxRuntime(maxRuntime), msupportAreaLeft(supportAreaLeft)
    {
        auto [placementPatternTypeX, placementPatternTypeY, placementPatternTypeZ] =
            PlacementPointGenerator::SelectMinimalFeasiblePatternType(loadingMask);
        mPlacementPatternTypeX = placementPatternTypeX;
        mPlacementPatternTypeY = placementPatternTypeY;
        mPlacementPatternTypeZ = placementPatternTypeZ;
    }

  private:
    const CPSolverParams      &mParams;
    const Container           &mContainer;
    std::vector<Cuboid> &mItems;
    size_t                     mNumberCustomers;

    int numStops = -1;

    const bool mEnableFragility;
    const bool mEnableLifo;
    const bool mFixedSequence;
    const bool mEnableSupport;

    const double mSupportArea;
    const double msupportAreaLeft;

    const int mMaxReachability = 30;

    const double mMaxRuntime;

    const int64_t scale = 1000;
    const int64_t scaleBalancedLoading = 10;
    const int64_t scaleBalancedLoading2 = 10;

    PlacementPattern mPlacementPatternTypeX = PlacementPattern::None;
    PlacementPattern mPlacementPatternTypeY = PlacementPattern::None;
    PlacementPattern mPlacementPatternTypeZ = PlacementPattern::None;

    operations_research::sat::CpSolverResponse mResponse;

    std::vector<Dimension>   mDimensions = {{AxisY, RightY, LeftY},
                                            {AxisX, InFrontX, BehindX},
                                            {AxisZ, AboveZ, BelowZ}};
    std::vector<Orientation> mItemOrientations =
        std::vector{NoRotation, RotationZ}; //, RotationZ, RotationX};
    operations_research::sat::CpModelBuilder mModelCP;

    Vector<ORIntVars1D>                              mStartPositionsX;
    Vector<ORIntVars1D>                              mEndPositionsX;
    Vector<ORIntVars1D>                              mStartPositionsY;
    Vector<ORIntVars1D>                              mEndPositionsY;
    Vector<ORIntVars1D>                              mStartPositionsZ;
    Vector<ORIntVars1D>                              mEndPositionsZ;

    ORIntVars1D propagateVars;

    ORIntervalVars mIntervalsX;
    ORIntervalVars mIntervalsY;
    ORIntervalVars mIntervalsZ;

    Vector<ORBoolVars3D> mRelativeDirections; // mRelativeDirections[i][j][direction], bool, 1 if
                                      // item i is placed relatively to item j in direction

    Vector<ORIntVars1D>  mTopSum;  // mTopSum[s][i] = sum(t \in Items) mSupportXY[s][t][i]
    Vector<ORBoolVars1D> mTopBool; // mTopBool[s][i] = 1 if mTopSum[s][i] > 0

    Vector<ORBoolVars2D> mItemsOverlapsXY; // mItemsOverlapsXY[i][j], bool, items i and j
                                   // intersect in xy-plane
    Vector<ORBoolVars2D> mSupportXY;       // mSupportXY[i][j], bool, 1, if item i is supported by item j
                             // xy-plane ? -> items intersect AND item j is directly below item i
    Vector<ORIntVars2D>  mOverlapAreasXY; // mOverlapAreasXY[i][j], integer, size of intersection
                                  // area in xy-plane of items i and j

    Vector<ORBoolVars2D> mItemsOverlapsYZ; // mItemsOverlapsYZ[i][j], bool, items i and j
                                   // intersect in yz-plane
    Vector<ORBoolVars2D> mLeftYZ;          // mLeftYZ[i][j], bool, 1, if item i is Left supported by item j
                                   // yz-plane  -> items intersect AND item j is directly at left
                                   // of item i
    Vector<ORIntVars2D>  mOverlapAreasYZ;  // mOverlapAreasYZ[i][j], integer, size of intersection
                                   // area in yz-plane of items i and j

    // Dy, Dx, Dz
    Vector<ORIntVars1D> mWidths;
    Vector<ORIntVars1D> mLengths;
    Vector<ORIntVars1D> mHeights;

    Vector<ORIntVars1D> mR; // mR[s][i]: distance of item i to the trailer axle at stop s
    // ORIntVars1D mItemsForce;

    Vector<operations_research::sat::IntVar> forceK, forceRA, forceTA, forceFA;
    Vector<operations_research::sat::IntVar> sumRightBalancedLoading;
    Vector<operations_research::sat::IntVar> sumLeftBalancedLoading;

    Vector<ORBoolVars1D> mPlacedOnFloor;
    Vector<ORBoolVars1D> mPlacedOnLeft;
    Vector<ORBoolVars2D> mOrientation;

    ORBoolVars2D mSuccessionMatrix; // suceeds[i][j], bool, 1, if customer i succeeds
                                    // customer j in route

    Vector<ORIntVars1D> sumAreaCompactness;

    operations_research::sat::IntVar mMaxLength;
    operations_research::sat::IntVar mMinX;

    Vector<std::set<int>> vetOfStops; // vetOfStops[s]: items in the vehicle at stop s

    // Objective terms |p[s][i][d] - p[s-1][i][d]| of the items that stay in the vehicle.
    ORIntVars1D mMoveDist;

    void BuildModel();
    void AddConstraints();
    void CreateNoOverlap();
    void CreateItemOrientations();
    void CreateFragility();
    void CreateSupportItem();
    void CreateSupportArea();
    void CreateXYIntersectionBool();
    void CreateXYIntersectionArea();
    void CreateLifoSequence();
    void CreateLifoNoSequence();
    void CreatePositioningConstraints();
    void CreateOnFloorConstraints();
    void CreateAxleWeights();
    void CreateBalancedLoading();
    void AddObjective();
    void CreateVariables();
    void addVarsToPropagateVars();

    void CreateTopItem();
    void CreateCompactnessItem();
    void CreateOnLeftConstraints();
    void CreateCompactnessArea();
    void CreateYZIntersectionBool();
    void CreateYZIntersectionArea();


    void SetParameters(operations_research::sat::SatParameters &parameters) const;
};

// posX, posY, posZ, rot, useValuesFromHeuristic: shared with ContainerLoadingCP
// (OPP_CP_3D.h).

} // namespace Algorithms
} // namespace ContainerLoading
