#pragma once

#include "CPServices.h"

#include "Container.h"

#include "CPSolverParameters.h"
#include "LoadingStatus.h"
#include "PlacementPoints.h"
#include "safe_vector.h"
#include "sefe_array.h"

namespace ContainerLoading
{
using namespace Model;
namespace Algorithms
{
// Diagnostic (TesteOroloc3D, OROLOC_DIAG=1): when set, ContainerLoadingCP::BuildModel fixes
// every item to this loading, {x, y, z, rot} per item in mItems order, so Solve answers
// "is this loading feasible for the model?". nullptr = normal model.
inline const std::vector<Array<int, 4>> *cpFixedLoadingG = nullptr;

class ContainerLoadingCP
{
  public:
    [[nodiscard]] std::tuple<ORIntVars1D, ORIntVars1D> GetIntVars(DimensionType dimension) const;

    void WriteProtoModel(const operations_research::sat::CpModelProto &protoModel) const;
    void PrintSolution(std::vector<Array<int, 4>> &vetPos,
                       double                     &fk,
                       double                     &fFA,
                       double                     &fRA,
                       double                     &fTA,
                       VectorI                    &vetSumAreasLeft);

    void                           ExtractPacking(std::vector<Cuboid> &items) const;
    [[nodiscard]] std::vector<int> ExtractSequence() const;

    [[nodiscard]] LoadingStatus Solve();
    [[nodiscard]] double        GetRuntime() const { return mResponse.wall_time(); };

    ContainerLoadingCP(const CPSolverParams      &params,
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
    ORIntVars1D                              mStartPositionsX;
    ORIntVars1D                              mEndPositionsX;
    ORIntVars1D                              mStartPositionsY;
    ORIntVars1D                              mEndPositionsY;
    ORIntVars1D                              mStartPositionsZ;
    ORIntVars1D                              mEndPositionsZ;

    ORIntVars1D propagateVars;

    ORIntervalVars mIntervalsX;
    ORIntervalVars mIntervalsY;
    ORIntervalVars mIntervalsZ;

    ORBoolVars3D mRelativeDirections; // mRelativeDirections[i][j][direction], bool, 1 if
                                      // item i is placed relatively to item j in direction

    ORIntVars1D  mTopSum;  // mTopInt[i] = sum(t \in Items) mSupportXY[t][i]
    ORBoolVars1D mTopBool; // mTopBool[i] = 1 if mTopInt[i] > 0

    ORBoolVars2D mItemsOverlapsXY; // mItemsOverlapsXY[i][j], bool, items i and j
                                   // intersect in xy-plane
    ORBoolVars2D mSupportXY;       // mSupportXY[i][j], bool, 1, if item i is supported by item j
                             // xy-plane ? -> items intersect AND item j is directly below item i
    ORIntVars2D  mOverlapAreasXY; // mOverlapAreasXY[i][j], integer, size of intersection
                                  // area in xy-plane of items i and j

    ORBoolVars2D mItemsOverlapsYZ; // mItemsOverlapsYZ[i][j], bool, items i and j
                                   // intersect in yz-plane
    ORBoolVars2D mLeftYZ;          // mLeftYZ[i][j], bool, 1, if item i is Left supported by item j
                                   // yz-plane  -> items intersect AND item j is directly at left
                                   // of item i
    ORIntVars2D  mOverlapAreasYZ;  // mOverlapAreasYZ[i][j], integer, size of intersection
                                   // area in yz-plane of items i and j

    // Dy, Dx, Dz
    ORIntVars1D mWidths;
    ORIntVars1D mLengths;
    ORIntVars1D mHeights;

    ORIntVars1D mR; // Distance between to the trailer axle
    // ORIntVars1D mItemsForce;

    Vector<operations_research::sat::IntVar> forceK, forceRA, forceTA, forceFA;
    Vector<operations_research::sat::IntVar> sumRightBalancedLoading;
    Vector<operations_research::sat::IntVar> sumLeftBalancedLoading;

    ORBoolVars1D mPlacedOnFloor;
    ORBoolVars1D mPlacedOnLeft;
    ORBoolVars2D mOrientation;

    ORIntVars1D  mCustomerPosition; // mCustomerPosition[i], integer, position of customer
                                    // i in route, smaller values visited earlier
    ORBoolVars2D mSuccessionMatrix; // suceeds[i][j], bool, 1, if customer i succeeds
                                    // customer j in route

    ORIntVars1D sumAreaCompactness;

    operations_research::sat::IntVar mMaxLength;
    operations_research::sat::IntVar mMinX;

    Vector<std::set<int>> vetOfStops;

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

inline VectorI posX, posY, posZ, rot;
inline bool    useValuesFromHeuristic = false;

} // namespace Algorithms
} // namespace ContainerLoading
