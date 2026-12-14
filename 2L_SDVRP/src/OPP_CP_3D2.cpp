// Multi-drop loading model (Model 2): the loading must be feasible at every stop and the
// items can be moved between stops.
//
// Stops s = 0, ..., numStops - 1 (s = 0: first customer, same configuration as the loading
// at the depot). Item i is delivered at stop mItems[i].pos (0-based, set in BuildModel), so
// it is in the vehicle at the stops s <= pos: vetOfStops[s] = {i : pos_i >= s}.
//
// Every variable has a stop index, [s][i] (or [s][i][j]); the variables of an item that is
// not in the vehicle at stop s are constants (0 / false) and get no constraint. Every
// constraint is written per stop over the items in the vehicle:
//  - geometry (no overlap, orientation, container) at every stop;
//  - support, fragility, axle weights, balanced loading, compactness at every stop;
//  - LIFO only at the stop where an item is unloaded: at stop s = pos_i, item i cannot be
//    blocked by items of later stops. Between two stops the items can be rearranged.
//
// Objective: minimize the movement of the items between consecutive stops,
//     min sum_{s >= 1} sum_{i : pos_i >= s} sum_{d in {x, y, z}} |p[s][i][d] - p[s-1][i][d]|
// where p is the start position.

#include "OPP_CP_3D2.h"

#include "AxleWeights.h"
#include "InputOutput.h"
#include "Solucao.h"
#include <algorithm>
#include <fstream>
#include <iostream>
#include <ostream>
#include <ranges>
#include <stdexcept>
#include <string>

namespace ContainerLoading
{
using namespace Model;
using namespace ParseInputNS;
using namespace AxleWeightsNS;

using operations_research::sat::BoolVar;
using operations_research::sat::IntVar;
using operations_research::sat::SolutionIntegerValue;

namespace Algorithms
{
void ContainerLoadingCP_MultDrop::BuildModel()
{
    for(auto &item : mItems)
    {
        item.pos = item.pos - 1;
        numStops = std::max(item.pos + 1, numStops);
    }

    vetOfStops = Vector<std::set<int>>(numStops);

    for(size_t id = 0; id < mItems.size(); ++id)
    {
        for(int s = 0; s <= mItems[id].pos; ++s)
            vetOfStops[s].insert((int)id);
    }

    CreateVariables();
    AddConstraints();
    AddObjective();
}

LoadingStatus ContainerLoadingCP_MultDrop::Solve()
{
    BuildModel();

    operations_research::sat::SatParameters parameters;
    SetParameters(parameters);
    parameters.set_linearization_level(2);
    parameters.set_lb_relax_num_workers_threshold(2);

    operations_research::sat::Model model = operations_research::sat::Model();
    model.Add(operations_research::sat::NewSatParameters(parameters));
    operations_research::sat::CpModelProto protoModel = mModelCP.Build();

    mResponse = operations_research::sat::SolveCpModel(protoModel, &model);

    switch(mResponse.status())
    {
    case operations_research::sat::OPTIMAL:
        [[fallthrough]];
    case operations_research::sat::FEASIBLE:
        return LoadingStatus::FeasOpt;
    case operations_research::sat::INFEASIBLE:
        return LoadingStatus::Infeasible;
    case operations_research::sat::UNKNOWN:
        return LoadingStatus::Unknown;
    default:
        return LoadingStatus::Invalid;
    }
}

void ContainerLoadingCP_MultDrop::WriteProtoModel(
    const operations_research::sat::CpModelProto &protoModel) const
{
    std::string   protoModelString = protoModel.DebugString();
    std::ofstream file("protoModel_basicDomain.txt");
    file << protoModelString;
    file.close();
}

void ContainerLoadingCP_MultDrop::SetParameters(
    operations_research::sat::SatParameters &parameters) const
{
    parameters.set_num_search_workers(mParams.Threads);
    parameters.set_log_search_progress(mParams.LogFlag);
    parameters.set_max_time_in_seconds(mMaxRuntime);
    // Setting seed value is without effect for parallel mode
    // https://github.com/google/or-tools/issues/2793
    parameters.set_random_seed(mParams.Seed);
}

// Loading at every stop (see the header). Checks the model values at every stop.
void ContainerLoadingCP_MultDrop::PrintSolution(std::vector<std::vector<Array<int, 4>>> &vetPos,
                                                Vector<double>                          &fk,
                                                Vector<double>                          &fFA,
                                                Vector<double>                          &fRA,
                                                Vector<double>                          &fTA,
                                                std::vector<VectorI> &vetSumAreasLeft)
{
    static std::map<Orientation, int> mapOritentationRotation = {
        {NoRotation, 0}, {RotationZ, 1}, {RotationX, 2}};

    const size_t numberOfItems = mItems.size();

    vetPos = std::vector<std::vector<Array<int, 4>>>(numStops);
    vetSumAreasLeft = std::vector<VectorI>(numStops, VectorI(numberOfItems, 0));
    fk = Vector<double>(numStops, 0.0);
    fFA = Vector<double>(numStops, 0.0);
    fRA = Vector<double>(numStops, 0.0);
    fTA = Vector<double>(numStops, 0.0);

    for(int s = 0; s < numStops; ++s)
    {
        vetPos[s].reserve(numberOfItems);
        for(size_t i = 0; i < numberOfItems; ++i)
        {
            Array<int, 4> array;
            if(!OnBoard(s, i))
            {
                array[0] = array[1] = array[2] = 0;
                array[3] = -1;
                vetPos[s].push_back(array);
                continue;
            }

            const std::array<int, 6> box = GetBox(s, i);
            const int dx = SolutionIntegerValue(mResponse, mLengths[s][i]);
            const int dy = SolutionIntegerValue(mResponse, mWidths[s][i]);
            const int dz = SolutionIntegerValue(mResponse, mHeights[s][i]);

            if(box[0] + dx != box[3] || box[1] + dy != box[4] || box[2] + dz != box[5])
            {
                std::printf("Error: stop %d, item %d: start + size != end\n", s, (int)i);
                PRINT_THROW();
            }

            array[0] = box[0];
            array[1] = box[1];
            array[2] = box[2];
            array[3] = -1;
            for(size_t o = 0; o < mItemOrientations.size(); ++o)
            {
                if(operations_research::sat::SolutionBooleanValue(mResponse, mOrientation[s][i][o]))
                {
                    array[3] = (int)mapOritentationRotation[mItemOrientations[o]];
                    break;
                }
            }
            if(array[3] < 0 || array[3] >= 2)
            {
                std::printf("Error: stop %d, item %d: rotation %d\n", s, (int)i, array[3]);
                PRINT_THROW();
            }

            vetPos[s].push_back(array);
            vetSumAreasLeft[s][i] = SolutionIntegerValue(mResponse, sumAreaCompactness[s][i]);
        }
    }

    if(input.balancedLoading)
    {
        const int tolBalance = 5;

        for(int s = 0; s < numStops; ++s)
        {
            double left = 0.0, right = 0.0;
            for(int i : vetOfStops[s])
            {
                const int y = SolutionIntegerValue(mResponse, mStartPositionsY[s][i]);
                const int dy = SolutionIntegerValue(mResponse, mWidths[s][i]);
                const double l = SolucaoNS::computeLeftBalancedLoading(y, dy, mItems[i].Weight);
                left += l;
                right += mItems[i].Weight - l;
            }

            const double rightModel = SolutionIntegerValue(mResponse, sumRightBalancedLoading[s]) /
                                      (double)scaleBalancedLoading2;
            const double leftModel = SolutionIntegerValue(mResponse, sumLeftBalancedLoading[s]) /
                                     (double)scaleBalancedLoading2;

            if(std::abs(rightModel - right) >= tolBalance || std::abs(leftModel - left) >= tolBalance)
            {
                std::printf("Error in the balanced loading, stop %d\n\tright: %.2f / %.2f\n"
                            "\tleft: %.2f / %.2f\n", s, right, rightModel, left, leftModel);
                PRINT_THROW();
            }
        }
    }

    if(!input.axleWights)
        return;

    for(int s = 0; s < numStops; ++s)
    {
        double sumF = 0.0, sumM = 0.0;
        for(int i : vetOfStops[s])
        {
            const double r = SolutionIntegerValue(mResponse, mR[s][i]) / (double)scale;
            const double f = mItems[i].Weight * GravityCmConst;
            sumF += f;
            sumM += f * r;
        }

        fk[s] = SolutionIntegerValue(mResponse, forceK[s]) / (double)scale;
        fFA[s] = SolutionIntegerValue(mResponse, forceFA[s]) / (double)scale;
        fRA[s] = SolutionIntegerValue(mResponse, forceRA[s]) / (double)scale;
        fTA[s] = SolutionIntegerValue(mResponse, forceTA[s]) / (double)scale;

        const double fK_ = (1.0 / (double)semiTrailer.distanceKingpinTrailerAxle) *
                           (sumM + (double)semiTrailer.massTrailer * GravityCm *
                                       semiTrailer.distanceMassTrailerTrailerAxle);
        const double fFA_ = (1.0 / (double)semiTrailer.wheelBase) *
                            (fK_ * (double)semiTrailer.distanceKingpinRearAxle +
                             (double)semiTrailer.massTractor * GravityCm *
                                 semiTrailer.distanceMassTractorRearAxle);
        const double fRA_ = fK_ + (double)semiTrailer.massTractor * GravityCm - fFA_;
        const double fTA_ = sumF + (double)semiTrailer.massTrailer * GravityCm - fK_;

        const int tolF = 5;
        if(std::abs(fk[s] - fK_) >= tolF || std::abs(fFA[s] - fFA_) >= tolF ||
           std::abs(fRA[s] - fRA_) >= tolF || std::abs(fTA[s] - fTA_) >= tolF)
        {
            std::printf("Error in the axle weights, stop %d:\n\tfK: %.2f / %.2f\n\tfFA: %.2f / %.2f"
                        "\n\tfRA: %.2f / %.2f\n\tfTA: %.2f / %.2f\n",
                        s, fk[s], fK_, fFA[s], fFA_, fRA[s], fRA_, fTA[s], fTA_);
            PRINT_THROW();
        }
    }
}

std::array<int, 6> ContainerLoadingCP_MultDrop::GetBox(int s, size_t i) const
{
    return {(int)SolutionIntegerValue(mResponse, mStartPositionsX[s][i]),
            (int)SolutionIntegerValue(mResponse, mStartPositionsY[s][i]),
            (int)SolutionIntegerValue(mResponse, mStartPositionsZ[s][i]),
            (int)SolutionIntegerValue(mResponse, mEndPositionsX[s][i]),
            (int)SolutionIntegerValue(mResponse, mEndPositionsY[s][i]),
            (int)SolutionIntegerValue(mResponse, mEndPositionsZ[s][i])};
}

void ContainerLoadingCP_MultDrop::ExtractPacking(std::vector<Cuboid> &items) const
{
    ExtractPackingAtStop(items, 0);
}

void ContainerLoadingCP_MultDrop::ExtractPackingAtStop(std::vector<Cuboid> &items, int s) const
{
    for(size_t i = 0; i < items.size(); ++i)
    {
        if(!OnBoard(s, i))
            continue;

        auto &item = items[i];
        item.Rotated = (Rotation)operations_research::sat::SolutionBooleanValue(
            mResponse, mOrientation[s][i][RotationZ]);
        item.X = SolutionIntegerValue(mResponse, mStartPositionsX[s][i]);
        item.Y = SolutionIntegerValue(mResponse, mStartPositionsY[s][i]);
        item.Z = SolutionIntegerValue(mResponse, mStartPositionsZ[s][i]);
    }
}

void ContainerLoadingCP_MultDrop::addVarsToPropagateVars()
{
    propagateVars = ORIntVars1D();

    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            propagateVars.push_back(mStartPositionsX[s][i]);
            propagateVars.push_back(mStartPositionsY[s][i]);
            propagateVars.push_back(mStartPositionsZ[s][i]);
        }
    }
}

void ContainerLoadingCP_MultDrop::CreateVariables()
{
    const size_t numberOfItems = mItems.size();
    const IntVar  zero = mModelCP.NewConstant(0);
    const BoolVar falseVar = mModelCP.FalseVar();

    if(input.axleWights)
    {
        int maxK = semiTrailer.maxMassRearAxle + semiTrailer.maxMassFrontAxle;

        forceK = Vector<IntVar>(numStops);
        forceRA = Vector<IntVar>(numStops);
        forceFA = Vector<IntVar>(numStops);
        forceTA = Vector<IntVar>(numStops);

        for(int s = 0; s < numStops; ++s)
        {
            forceK[s] = mModelCP.NewIntVar({0, scale * (int64_t)(GravityCmConst * maxK)});
            forceRA[s] = mModelCP.NewIntVar(
                {0, scale * (int64_t)(GravityCmConst * semiTrailer.maxMassRearAxle)});
            forceFA[s] = mModelCP.NewIntVar(
                {0, scale * (int64_t)(GravityCmConst * semiTrailer.maxMassFrontAxle)});
            forceTA[s] = mModelCP.NewIntVar(
                {0, scale * (int64_t)(GravityCmConst * semiTrailer.maxMassTrailerAxle)});
        }
    }

    if(input.balancedLoading)
    {
        sumRightBalancedLoading = Vector<IntVar>(numStops);
        sumLeftBalancedLoading = Vector<IntVar>(numStops);

        for(int s = 0; s < numStops; ++s)
        {
            int totalMass = 0;
            for(int i : vetOfStops[s])
                totalMass += mItems[i].Weight;

            int limitWight = std::ceil(totalMass * input.balancedLoadingD) * scaleBalancedLoading2;
            sumRightBalancedLoading[s] = mModelCP.NewIntVar({0, limitWight});
            sumLeftBalancedLoading[s] = mModelCP.NewIntVar({0, limitWight});
        }
    }

    // ---- positions, sizes and orientation of every item at every stop ----
    mStartPositionsX = Vector<ORIntVars1D>(numStops);
    mEndPositionsX = Vector<ORIntVars1D>(numStops);
    mStartPositionsY = Vector<ORIntVars1D>(numStops);
    mEndPositionsY = Vector<ORIntVars1D>(numStops);
    mStartPositionsZ = Vector<ORIntVars1D>(numStops);
    mEndPositionsZ = Vector<ORIntVars1D>(numStops);
    mLengths = Vector<ORIntVars1D>(numStops);
    mWidths = Vector<ORIntVars1D>(numStops);
    mHeights = Vector<ORIntVars1D>(numStops);
    mOrientation = Vector<ORBoolVars2D>(numStops);
    mPlacedOnFloor = Vector<ORBoolVars1D>(numStops);
    mPlacedOnLeft = Vector<ORBoolVars1D>(numStops);
    sumAreaCompactness = Vector<ORIntVars1D>(numStops);
    mR = Vector<ORIntVars1D>(numStops);

    for(int s = 0; s < numStops; ++s)
    {
        for(size_t i = 0; i < numberOfItems; i++)
        {
            const Cuboid &item = mItems[i];

            if(!OnBoard(s, i))
            {
                mStartPositionsX[s].push_back(zero);
                mEndPositionsX[s].push_back(zero);
                mStartPositionsY[s].push_back(zero);
                mEndPositionsY[s].push_back(zero);
                mStartPositionsZ[s].push_back(zero);
                mEndPositionsZ[s].push_back(zero);
                mLengths[s].push_back(zero);
                mWidths[s].push_back(zero);
                mHeights[s].push_back(zero);
                mOrientation[s].emplace_back(mItemOrientations.size(), falseVar);
                mPlacedOnFloor[s].push_back(falseVar);
                if(input.compactness)
                    mPlacedOnLeft[s].push_back(falseVar);
                sumAreaCompactness[s].push_back(zero);
                if(input.axleWights)
                    mR[s].push_back(zero);
                continue;
            }

            const int minLength = item.EnableHorizontalRotation ? std::min(item.Dx, item.Dy) : item.Dx;
            const int minWidth = item.EnableHorizontalRotation ? std::min(item.Dx, item.Dy) : item.Dy;
            const int maxLength = item.EnableHorizontalRotation ? std::max(item.Dx, item.Dy) : item.Dx;
            const int maxWidth = item.EnableHorizontalRotation ? std::max(item.Dx, item.Dy) : item.Dy;

            mStartPositionsX[s].push_back(mModelCP.NewIntVar({0, mContainer.Dx}));
            mEndPositionsX[s].push_back(mModelCP.NewIntVar({minLength, mContainer.Dx}));
            mStartPositionsY[s].push_back(mModelCP.NewIntVar({0, mContainer.Dy}));
            mEndPositionsY[s].push_back(mModelCP.NewIntVar({minWidth, mContainer.Dy}));
            mStartPositionsZ[s].push_back(mModelCP.NewIntVar({0, mContainer.Dz}));
            mEndPositionsZ[s].push_back(mModelCP.NewIntVar({item.Dz, mContainer.Dz}));

            mLengths[s].push_back(mModelCP.NewIntVar(operations_research::Domain::FromIntervals(
                {{minLength, minLength}, {maxLength, maxLength}})));
            mWidths[s].push_back(mModelCP.NewIntVar(operations_research::Domain::FromIntervals(
                {{minWidth, minWidth}, {maxWidth, maxWidth}})));
            mHeights[s].push_back(mModelCP.NewIntVar({item.Dz, item.Dz}));

            // end = start + size
            mIntervalsX.push_back(mModelCP.NewIntervalVar(
                mStartPositionsX[s][i], mLengths[s][i], mEndPositionsX[s][i]));
            mIntervalsY.push_back(mModelCP.NewIntervalVar(
                mStartPositionsY[s][i], mWidths[s][i], mEndPositionsY[s][i]));
            mIntervalsZ.push_back(mModelCP.NewIntervalVar(
                mStartPositionsZ[s][i], mHeights[s][i], mEndPositionsZ[s][i]));

            mOrientation[s].emplace_back();
            for(size_t o = 0; o < mItemOrientations.size(); ++o)
                mOrientation[s][i].push_back(mModelCP.NewBoolVar());
            if(!item.EnableHorizontalRotation)
                mModelCP.FixVariable(mOrientation[s][i][RotationZ], false);

            mPlacedOnFloor[s].push_back(mModelCP.NewBoolVar());
            if(input.compactness)
                mPlacedOnLeft[s].push_back(mModelCP.NewBoolVar());

            const int maxArea = std::max(item.Dx * item.Dz, item.Dy * item.Dz);
            sumAreaCompactness[s].push_back(mModelCP.NewIntVar({0, maxArea}));

            if(input.axleWights)
                mR[s].push_back(mModelCP.NewIntVar({-scale * mContainer.Dx, scale * mContainer.Dx}));
        }
    }

    // ---- relations between pairs of items at every stop ----
    mRelativeDirections = Vector<ORBoolVars3D>(numStops);
    mSupportXY = Vector<ORBoolVars2D>(numStops);
    mLeftYZ = Vector<ORBoolVars2D>(numStops);

    for(int s = 0; s < numStops; ++s)
    {
        for(size_t i = 0; i < numberOfItems; i++)
        {
            mRelativeDirections[s].emplace_back();
            if(mEnableFragility || mEnableSupport)
                mSupportXY[s].emplace_back();
            if(input.compactness)
                mLeftYZ[s].emplace_back();

            for(size_t j = 0; j < numberOfItems; ++j)
            {
                const bool both = i != j && OnBoard(s, i) && OnBoard(s, j);

                mRelativeDirections[s][i].emplace_back();
                for(size_t d = 0; d < 2 * mDimensions.size(); ++d)
                    mRelativeDirections[s][i][j].push_back(both ? mModelCP.NewBoolVar() : falseVar);

                if(mEnableFragility || mEnableSupport)
                    mSupportXY[s][i].push_back(both ? mModelCP.NewBoolVar() : falseVar);

                if(input.compactness)
                    mLeftYZ[s][i].push_back(both ? mModelCP.NewBoolVar() : falseVar);
            }
        }
    }

    // Upper triangular: [s][i][j - i - 1], i < j
    mItemsOverlapsXY = Vector<ORBoolVars2D>(numStops);
    mOverlapAreasXY = Vector<ORIntVars2D>(numStops);
    mItemsOverlapsYZ = Vector<ORBoolVars2D>(numStops);
    mOverlapAreasYZ = Vector<ORIntVars2D>(numStops);
    mTopSum = Vector<ORIntVars1D>(numStops);
    mTopBool = Vector<ORBoolVars1D>(numStops);

    for(int s = 0; s < numStops; ++s)
    {
        if(input.compactness)
        {
            for(size_t i = 0; i < numberOfItems; ++i)
            {
                mTopSum[s].push_back(OnBoard(s, i) ? mModelCP.NewIntVar({0, (int)numberOfItems})
                                                   : zero);
                mTopBool[s].push_back(OnBoard(s, i) ? mModelCP.NewBoolVar() : falseVar);
            }
        }

        for(size_t i = 0; i + 1 < numberOfItems; i++)
        {
            const Cuboid &itemI = mItems[i];
            mItemsOverlapsXY[s].emplace_back();
            if(mEnableSupport)
                mOverlapAreasXY[s].emplace_back();
            if(input.compactness)
            {
                mItemsOverlapsYZ[s].emplace_back();
                mOverlapAreasYZ[s].emplace_back();
            }

            for(size_t j = i + 1; j < numberOfItems; j++)
            {
                const Cuboid &itemJ = mItems[j];
                const bool    both = OnBoard(s, i) && OnBoard(s, j);
                const int maxIntersection = std::max(itemI.Dx * itemI.Dy, itemJ.Dx * itemJ.Dy);
                const int maxIntersection2 =
                    std::max(std::max(itemI.Dz * itemI.Dx, itemI.Dz * itemI.Dy),
                             std::max(itemJ.Dz * itemJ.Dx, itemJ.Dz * itemJ.Dy));

                mItemsOverlapsXY[s][i].push_back(both ? mModelCP.NewBoolVar() : falseVar);
                if(mEnableSupport)
                    mOverlapAreasXY[s][i].push_back(
                        both ? mModelCP.NewIntVar({0, maxIntersection}) : zero);
                if(input.compactness)
                {
                    mItemsOverlapsYZ[s][i].push_back(both ? mModelCP.NewBoolVar() : falseVar);
                    mOverlapAreasYZ[s][i].push_back(
                        both ? mModelCP.NewIntVar({0, maxIntersection2}) : zero);
                }
            }
        }
    }

    if(mEnableLifo && !mFixedSequence)
    {
        mSuccessionMatrix.reserve(mNumberCustomers);
        for(size_t i = 0; i < mNumberCustomers - 1; i++)
        {
            mSuccessionMatrix.emplace_back();
            for(size_t j = i + 1; j < mNumberCustomers; j++)
                mSuccessionMatrix[i].emplace_back(mModelCP.NewBoolVar());
        }
    }

    mMaxLength = mModelCP.NewIntVar({0, mContainer.Dx});

    if(input.compactness)
    {
        mMinX = mModelCP.NewIntVar({0, 0});
        mModelCP.AddEquality(mMinX, 0);
    }

    // Debug: the heuristic packing (fixed positions) at every stop.
    if(useValuesFromHeuristic)
    {
        for(int s = 0; s < numStops; ++s)
        {
            for(int i : vetOfStops[s])
            {
                mModelCP.AddEquality(mStartPositionsX[s][i], posX[i]);
                mModelCP.AddEquality(mStartPositionsY[s][i], posY[i]);
                mModelCP.AddEquality(mStartPositionsZ[s][i], posZ[i]);
                mModelCP.FixVariable(mOrientation[s][i][rot[i]], true);
            }
        }
    }
}

void ContainerLoadingCP_MultDrop::CreateTopItem()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            operations_research::sat::LinearExpr linExpr;
            for(int t : vetOfStops[s])
            {
                if(i != t)
                    linExpr += mSupportXY[s][t][i];
            }
            // s_i^{sum}
            mModelCP.AddEquality(mTopSum[s][i], linExpr);
            // t_i
            mModelCP.AddGreaterOrEqual(mTopSum[s][i], 1).OnlyEnforceIf(mTopBool[s][i].Not());
            mModelCP.AddLessOrEqual(mTopSum[s][i], 0).OnlyEnforceIf(mTopBool[s][i]);
        }
    }
}

std::tuple<const ORIntVars1D &, const ORIntVars1D &>
ContainerLoadingCP_MultDrop::GetIntVars(DimensionType dimension, int s) const
{
    switch(dimension)
    {
    case AxisX:
        return {mStartPositionsX[s], mEndPositionsX[s]};
    case AxisY:
        return {mStartPositionsY[s], mEndPositionsY[s]};
    case AxisZ:
        return {mStartPositionsZ[s], mEndPositionsZ[s]};
    default:
        throw std::runtime_error("DimensionType not implemented.");
    }
}

void ContainerLoadingCP_MultDrop::AddConstraints()
{
    // Geometry: always
    CreateNoOverlap();
    CreateItemOrientations();

    if(input.fragility || input.support)
    {
        CreateXYIntersectionBool();
        CreateSupportItem();
    }

    if(input.fragility)
        CreateFragility();

    if(input.support)
    {
        CreateOnFloorConstraints();
        CreateXYIntersectionArea();
        CreateSupportArea();
    }

    if(input.lifo)
        CreateLifoSequence();

    if(input.axleWights)
        CreateAxleWeights();

    if(input.balancedLoading)
        CreateBalancedLoading();

    if(input.compactness)
    {
        if(input.useTopItem)
            CreateTopItem();

        CreateCompactnessItem();
        CreateOnLeftConstraints();
        CreateCompactnessArea();
        CreateYZIntersectionBool();
        CreateYZIntersectionArea();
    }
}

void ContainerLoadingCP_MultDrop::CreateAxleWeights()
{
    for(int s = 0; s < numStops; ++s)
    {
        operations_research::sat::LinearExpr sumMoments;
        int64_t                              sumForces = 0;

        for(int i : vetOfStops[s])
        {
            mModelCP
                .AddEquality(mR[s][i],
                             semiTrailer.distanceCargoSpaceTrailerAxle * scale -
                                 mStartPositionsX[s][i] * scale - mLengths[s][i] * (scale / 2))
                .WithName("R0");

            int64_t itemF = mItems[i].Weight * (int64_t)GravityCmConst;
            sumMoments += itemF * mR[s][i];
            sumForces += itemF;
        }

        // EQ 10: fK = (sumM + massTrailer * g * distanceMassTrailerTrailerAxle) /
        //             distanceKingpinTrailerAxle
        const int64_t trailerMoment = (int64_t)scale * (int64_t)semiTrailer.massTrailer *
                                      (int64_t)GravityCmConst *
                                      (int64_t)semiTrailer.distanceMassTrailerTrailerAxle;
        mModelCP
            .AddGreaterOrEqual(semiTrailer.distanceKingpinTrailerAxle * forceK[s],
                               sumMoments + trailerMoment - scale)
            .WithName("EQ10_0");
        mModelCP
            .AddLessOrEqual(semiTrailer.distanceKingpinTrailerAxle * forceK[s],
                            sumMoments + trailerMoment + scale)
            .WithName("EQ10_1");

        // EQ 12: fFA = (fK * distanceKingpinRearAxle + massTractor * g *
        //               distanceMassTractorRearAxle) / wheelBase
        const int64_t tractorMoment = (int64_t)scale * (int64_t)semiTrailer.massTractor *
                                      (int64_t)GravityCmConst *
                                      (int64_t)semiTrailer.distanceMassTractorRearAxle;
        mModelCP
            .AddGreaterOrEqual(semiTrailer.wheelBase * forceFA[s],
                               semiTrailer.distanceKingpinRearAxle * forceK[s] + tractorMoment -
                                   scale)
            .WithName("EQ12_0");
        mModelCP
            .AddLessOrEqual(semiTrailer.wheelBase * forceFA[s],
                            semiTrailer.distanceKingpinRearAxle * forceK[s] + tractorMoment + scale)
            .WithName("EQ12_1");

        // fRA = fK + massTractor * g - fFA
        const int64_t tractorForce =
            (int64_t)scale * (int64_t)semiTrailer.massTractor * (int64_t)GravityCmConst;
        mModelCP.AddGreaterOrEqual(forceRA[s], forceK[s] + tractorForce - forceFA[s] - scale);
        mModelCP.AddLessOrEqual(forceRA[s], forceK[s] + tractorForce - forceFA[s] + scale);

        // fTA = sumF + massTrailer * g - fK
        const int64_t trailerForce =
            (int64_t)scale * (int64_t)semiTrailer.massTrailer * (int64_t)GravityCmConst;
        mModelCP.AddGreaterOrEqual(forceTA[s],
                                   (int64_t)scale * sumForces + trailerForce - forceK[s] - scale);
        mModelCP.AddLessOrEqual(forceTA[s],
                                (int64_t)scale * sumForces + trailerForce - forceK[s] + scale);
    }
}

void ContainerLoadingCP_MultDrop::CreateBalancedLoading()
{
    const int64_t w = (InstanceNS::instanciaG.vetDimVeiculo[1]) * scaleBalancedLoading;
    const int64_t wDiv2 = (InstanceNS::instanciaG.vetDimVeiculo[1] / 2.0) * scaleBalancedLoading;

    for(int s = 0; s < numStops; ++s)
    {
        operations_research::sat::LinearExpr exp0;
        int64_t                              totalMass = 0;

        for(int i : vetOfStops[s])
        {
            totalMass += mItems[i].Weight;

            auto tempLeftf0 = mModelCP.NewIntVar({0, 100 * w});
            mModelCP.AddMaxEquality(
                tempLeftf0, {wDiv2 - mStartPositionsY[s][i] * scaleBalancedLoading, 0});

            auto tempLeftf1 = mModelCP.NewIntVar({0, 100 * w});
            mModelCP.AddMaxEquality(tempLeftf1,
                                    {wDiv2 - (mStartPositionsY[s][i] * scaleBalancedLoading +
                                              mWidths[s][i] * scaleBalancedLoading),
                                     0});

            const int m = mItems[i].Weight * scaleBalancedLoading2;
            int       ub = 2 * m * scaleBalancedLoading;

            auto resLeft = mModelCP.NewIntVar({-ub, ub});
            // CP-SAT needs affine division arguments (a * x + b): newer or-tools versions reject
            // m * (tempLeftf0 - tempLeftf1) with MODEL_INVALID "expression must be affine".
            // tempLeftf0 >= tempLeftf1, so leftDiff is in [0, 100 * w].
            auto leftDiff = mModelCP.NewIntVar({0, 100 * w});
            mModelCP.AddEquality(leftDiff, tempLeftf0 - tempLeftf1);
            mModelCP.AddDivisionEquality(
                resLeft, m * leftDiff, mWidths[s][i] * scaleBalancedLoading);
            exp0 += resLeft;
        }

        // Limit rounded down: the checker (Bin::computeLoadingBalancing) uses the exact
        // balancedLoadingD * totalMass; ceil let loadings over the limit pass (S20_288T truck 5).
        int64_t limit = (int64_t)std::floor(input.balancedLoadingD * (double)totalMass *
                                            (double)scaleBalancedLoading2);

        // Each resLeft is rounded down (AddDivisionEquality), less than 1 unit per item: the
        // exact left sum is < exp0 + |items|. Without the margin the exact left can exceed the
        // limit by a fraction of a unit (S96_456T vehicles 8 and 14: 0.03 and 0.37 kg). The
        // right sum (total - exp0) is already an upper bound of the exact one.
        mModelCP.AddLessOrEqual(exp0 + (int64_t)vetOfStops[s].size(), limit);
        mModelCP.AddEquality(sumLeftBalancedLoading[s], exp0);
        mModelCP.AddEquality(sumRightBalancedLoading[s],
                             totalMass * scaleBalancedLoading2 - sumLeftBalancedLoading[s]);
        mModelCP.AddLessOrEqual(sumRightBalancedLoading[s], limit);
    }
}

/// Relative directions of items at every stop. Necessary for non overlapping items.
void ContainerLoadingCP_MultDrop::CreateNoOverlap()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(i == j)
                    continue;

                for(size_t d = 0; d < mDimensions.size(); ++d)
                {
                    const Dimension &dimension = mDimensions[d];
                    const auto [startPosition, endPosition] = GetIntVars(dimension.Type, s);
                    const ORBoolVars1D &dir = mRelativeDirections[s][i][j];

                    mModelCP.AddLessOrEqual(endPosition[j], startPosition[i])
                        .OnlyEnforceIf(dir[dimension.FirstDirection]);
                    mModelCP.AddLessThan(startPosition[i], endPosition[j])
                        .OnlyEnforceIf(dir[dimension.FirstDirection].Not());

                    mModelCP.AddLessOrEqual(endPosition[i], startPosition[j])
                        .OnlyEnforceIf(dir[dimension.SecondDirection]);
                    mModelCP.AddLessThan(startPosition[j], endPosition[i])
                        .OnlyEnforceIf(dir[dimension.SecondDirection].Not());

                    mModelCP.AddEquality(dir[dimension.FirstDirection],
                                         mRelativeDirections[s][j][i][dimension.SecondDirection]);
                }

                // No overlap
                mModelCP.AddAtLeastOne(mRelativeDirections[s][i][j]);
            }
        }
    }
}

/// Set dimensions of items based on orientation, at every stop
void ContainerLoadingCP_MultDrop::CreateItemOrientations()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            const Cuboid &item = mItems[i];
            for(size_t o = 0; o < mItemOrientations.size(); ++o)
            {
                auto [itemLength, itemWidth, itemHeight] =
                    item.DetermineDimensions(mItemOrientations[o]);

                mModelCP.AddEquality(mLengths[s][i], itemLength).OnlyEnforceIf(mOrientation[s][i][o]);
                mModelCP.AddEquality(mWidths[s][i], itemWidth).OnlyEnforceIf(mOrientation[s][i][o]);
                mModelCP.AddEquality(mHeights[s][i], itemHeight).OnlyEnforceIf(mOrientation[s][i][o]);
            }

            mModelCP.AddExactlyOne(mOrientation[s][i]);
        }
    }

    // input.model2OnlyOneRot: each item keeps the orientation of stop 0 at every stop it is in
    // the vehicle (it may still change position). Item i is on board at s = 0..pos_i, so
    // linking consecutive stops is enough.
    if(input.model2OnlyOneRot)
    {
        for(int s = 1; s < numStops; ++s)
        {
            for(int i : vetOfStops[s])
            {
                for(size_t o = 0; o < mItemOrientations.size(); ++o)
                    mModelCP.AddEquality(mOrientation[s][i][o], mOrientation[s - 1][i][o]);
            }
        }
    }
}

/// Fragility of items
void ContainerLoadingCP_MultDrop::CreateFragility()
{
    // Variant 2 - fragile items can be stacked on fragile items.
    // Fragile items can be stacked onto other fragile or non-fragile items, whereas
    // non-fragile items must not touch fragile items from above.
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(i != j && mItems[j].Fragility == Fragility::Fragile &&
                   mItems[i].Fragility == Fragility::None)
                {
                    // Item j cannot support item i, if j is fragile and i non fragile.
                    mModelCP.FixVariable(mSupportXY[s][i][j], false);
                }
            }
        }
    }
}

/// Determines supported area of items
void ContainerLoadingCP_MultDrop::CreateSupportArea()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            ORLinExpr supportedAreaExpr;
            int       areaI = mItems[i].Dy * mItems[i].Dx;
            for(int j : vetOfStops[s])
            {
                if(i == j)
                    continue;

                if(!mEnableFragility || mItems[j].Fragility == Fragility::None ||
                   (mItems[j].Fragility == Fragility::Fragile &&
                    mItems[i].Fragility == Fragility::Fragile))
                {
                    int    areaJ = mItems[j].Dy * mItems[j].Dx;
                    int    minArea = std::min(areaI, areaJ);
                    IntVar usableArea = mModelCP.NewIntVar({0, minArea});
                    const IntVar &overlap = i < j ? mOverlapAreasXY[s][i][j - i - 1]
                                                  : mOverlapAreasXY[s][j][i - j - 1];

                    mModelCP.AddMultiplicationEquality(usableArea, {overlap, mSupportXY[s][i][j]});
                    mModelCP.AddEquality(usableArea, 0).OnlyEnforceIf(mSupportXY[s][i][j].Not());
                    supportedAreaExpr += usableArea;
                }
            }

            IntVar supportedArea = mModelCP.NewIntVar({0, areaI});
            mModelCP.AddEquality(supportedArea, supportedAreaExpr)
                .OnlyEnforceIf(mPlacedOnFloor[s][i].Not());

            mModelCP
                .AddGreaterOrEqual(supportedArea,
                                   (int)(std::ceil(mSupportArea * mItems[i].Dx * mItems[i].Dy)))
                .OnlyEnforceIf(mPlacedOnFloor[s][i].Not());
        }
    }
}

/// Set bool variable, if items i and j intersect in XY
void ContainerLoadingCP_MultDrop::CreateXYIntersectionBool()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(j <= i)
                    continue;

                const BoolVar      &overlap = mItemsOverlapsXY[s][i][j - i - 1];
                const ORBoolVars1D &dir = mRelativeDirections[s][i][j];

                mModelCP.AddAtLeastOne(
                    {overlap, dir[LeftY], dir[RightY], dir[BehindX], dir[InFrontX]});

                mModelCP.AddImplication(dir[LeftY], overlap.Not());
                mModelCP.AddImplication(dir[RightY], overlap.Not());
                mModelCP.AddImplication(dir[BehindX], overlap.Not());
                mModelCP.AddImplication(dir[InFrontX], overlap.Not());
            }
        }
    }
}

/// Determine intersection area of all items
void ContainerLoadingCP_MultDrop::CreateXYIntersectionArea()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(j <= i || mItems[i].Dz + mItems[j].Dz > mContainer.Dz)
                    continue;

                const int      positionJ = j - i - 1;
                const BoolVar &overlap = mItemsOverlapsXY[s][i][positionJ];

                // Overlap in x
                IntVar diffXij = mModelCP.NewIntVar({0, mContainer.Dx});
                mModelCP.AddEquality(diffXij, mEndPositionsX[s][i] - mStartPositionsX[s][j])
                    .OnlyEnforceIf(overlap);
                IntVar diffXji = mModelCP.NewIntVar({0, mContainer.Dx});
                mModelCP.AddEquality(diffXji, mEndPositionsX[s][j] - mStartPositionsX[s][i])
                    .OnlyEnforceIf(overlap);
                IntVar xOverlap = mModelCP.NewIntVar({0, mContainer.Dx});
                mModelCP.AddMinEquality(xOverlap,
                                        {diffXij, diffXji, mLengths[s][i], mLengths[s][j]});
                mModelCP.AddEquality(xOverlap, 0).OnlyEnforceIf(overlap.Not());

                // Overlap in y
                IntVar diffYij = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP.AddEquality(diffYij, mEndPositionsY[s][i] - mStartPositionsY[s][j])
                    .OnlyEnforceIf(overlap);
                IntVar diffYji = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP.AddEquality(diffYji, mEndPositionsY[s][j] - mStartPositionsY[s][i])
                    .OnlyEnforceIf(overlap);
                IntVar yOverlap = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP.AddMinEquality(yOverlap, {diffYij, diffYji, mWidths[s][i], mWidths[s][j]});
                mModelCP.AddEquality(yOverlap, 0).OnlyEnforceIf(overlap.Not());

                // Area
                mModelCP.AddMultiplicationEquality(mOverlapAreasXY[s][i][positionJ],
                                                   {xOverlap, yOverlap});
            }
        }
    }
}

/// Set bool variable, if item j supports item i -> adjacent in Z AND items intersect in XY
void ContainerLoadingCP_MultDrop::CreateSupportItem()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(i == j)
                    continue;

                BoolVar isVerticallyAdjacent = mModelCP.NewBoolVar();
                mModelCP.AddEquality(mEndPositionsZ[s][j], mStartPositionsZ[s][i])
                    .OnlyEnforceIf(isVerticallyAdjacent);
                mModelCP.AddNotEqual(mEndPositionsZ[s][j], mStartPositionsZ[s][i])
                    .OnlyEnforceIf(isVerticallyAdjacent.Not());

                mModelCP.AddImplication(isVerticallyAdjacent.Not(), mSupportXY[s][i][j].Not());

                const BoolVar &overlap =
                    i < j ? mItemsOverlapsXY[s][i][j - i - 1] : mItemsOverlapsXY[s][j][i - j - 1];

                mModelCP.AddAtLeastOne(
                    {mSupportXY[s][i][j], isVerticallyAdjacent.Not(), overlap.Not()});
                mModelCP.AddImplication(overlap.Not(), mSupportXY[s][i][j].Not());
            }
        }
    }
}

/// LIFO at the unloading stop: at stop s = pos_i, item i cannot be blocked by an item j of a
/// later stop (pos_j > s). Both items are in the vehicle at stop s; the positions of stop s
/// are used.
void ContainerLoadingCP_MultDrop::CreateLifoSequence()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            if(mItems[i].pos != s)
                continue;           // i is not unloaded at stop s

            for(int j : vetOfStops[s])
            {
                if(mItems[j].pos <= s)
                    continue;       // j is unloaded at stop s too (or i == j)

                const ORBoolVars1D &dir = mRelativeDirections[s][i][j];

                if(input.mlifo && !input.removeFromShortSide)
                {
                    BoolVar belowAndNotSupport = mModelCP.NewBoolVar();
                    mModelCP.AddEquality(belowAndNotSupport, dir[BelowZ])
                        .OnlyEnforceIf(mSupportXY[s][j][i].Not());
                    mModelCP.AddEquality(belowAndNotSupport, 0).OnlyEnforceIf(mSupportXY[s][j][i]);

                    mModelCP.AddAtLeastOne({dir[RightY], dir[AboveZ], belowAndNotSupport})
                        .OnlyEnforceIf({dir[InFrontX].Not(), dir[BehindX].Not()});
                }
                else if(!input.mlifo && input.removeFromShortSide)
                {
                    mModelCP.AddAtLeastOne({dir[InFrontX], dir[AboveZ]})
                        .OnlyEnforceIf({dir[LeftY].Not(), dir[RightY].Not()});
                }
                else if(!input.mlifo && !input.removeFromShortSide)
                {
                    mModelCP.AddAtLeastOne({dir[RightY], dir[AboveZ]})
                        .OnlyEnforceIf({dir[InFrontX].Not(), dir[BehindX].Not()});
                }
                else if(input.mlifo && input.removeFromShortSide)
                {
                    mModelCP.AddAtLeastOne({dir[BehindX], dir[AboveZ], mSupportXY[s][j][i].Not()})
                        .OnlyEnforceIf({dir[LeftY].Not(), dir[RightY].Not()});
                }
                else
                {
                    std::printf("ERROR in LIFO or removeFromShortSide parameters!\n");
                    PRINT_THROW();
                }
            }
        }
    }
}

/// LIFO unloading without given customer sequence (not used by the multi-drop model: the
/// sequence is fixed). Kept on the loading at stop 0.
void ContainerLoadingCP_MultDrop::CreateLifoNoSequence()
{
    const int s = 0;
    for(size_t i = 0; i < mItems.size(); ++i)
    {
        auto customerI = mItems[i].GroupId;
        for(size_t j = 0; j < mItems.size(); ++j)
        {
            auto customerJ = mItems[j].GroupId;

            if(i != j && customerI != customerJ)
            {
                const ORBoolVars1D &dir = mRelativeDirections[s][i][j];
                if(customerI < customerJ)
                {
                    auto position = customerJ - customerI - 1;
                    mModelCP.AddAtLeastOne({dir[BehindX], dir[BelowZ]})
                        .OnlyEnforceIf({dir[LeftY].Not(), dir[RightY].Not(),
                                        mSuccessionMatrix[customerI][position]});
                }
                else
                {
                    auto position = customerI - customerJ - 1;
                    mModelCP.AddAtLeastOne({dir[BehindX], dir[BelowZ]})
                        .OnlyEnforceIf({dir[LeftY].Not(), dir[RightY].Not(),
                                        mSuccessionMatrix[customerJ][position].Not()});
                }
            }
        }
    }
}

/// Determine which items are placed on the floor
void ContainerLoadingCP_MultDrop::CreateOnFloorConstraints()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            mModelCP.AddEquality(mStartPositionsZ[s][i], 0).OnlyEnforceIf(mPlacedOnFloor[s][i]);
            mModelCP.AddGreaterThan(mStartPositionsZ[s][i], 0)
                .OnlyEnforceIf(mPlacedOnFloor[s][i].Not());
        }
    }
}

/// Minimize the movement (L1 distance of the start position) of the items that stay in the
/// vehicle from one stop to the next.
void ContainerLoadingCP_MultDrop::AddObjective()
{
    operations_research::sat::LinearExpr objective;
    mMoveDist = ORIntVars1D();

    for(int s = 1; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])            // pos_i >= s: in the vehicle at s - 1 and s
        {
            for(size_t d = 0; d < mDimensions.size(); ++d)
            {
                const DimensionType type = mDimensions[d].Type;
                const auto [startNow, endNow] = GetIntVars(type, s);
                const auto [startPrev, endPrev] = GetIntVars(type, s - 1);
                const int dimMax = type == AxisX ? mContainer.Dx
                                 : type == AxisY ? mContainer.Dy
                                                 : mContainer.Dz;

                IntVar dist = mModelCP.NewIntVar({0, dimMax});
                mModelCP.AddAbsEquality(dist, startNow[i] - startPrev[i]);
                mMoveDist.push_back(dist);
                objective += dist;
            }
        }
    }

    mModelCP.Minimize(objective);
}

void ContainerLoadingCP_MultDrop::CreateCompactnessItem()
{
    for(int s = 0; s < numStops; ++s)
    {
        ORIntVars1D startsX;
        for(int i : vetOfStops[s])
            startsX.push_back(mStartPositionsX[s][i]);
        mModelCP.AddMinEquality(mMinX, startsX);

        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(i == j)
                    continue;

                BoolVar dNonNeg = mModelCP.NewBoolVar();
                BoolVar dWithinTol = mModelCP.NewBoolVar();
                BoolVar isAdjacent = mModelCP.NewBoolVar();
                const auto gap = mStartPositionsX[s][i] - mEndPositionsX[s][j];

                // dNonNeg <=> StartX[i] - EndX[j] >= 0
                mModelCP.AddGreaterOrEqual(gap, 0).OnlyEnforceIf(dNonNeg);
                mModelCP.AddLessThan(gap, 0).OnlyEnforceIf(dNonNeg.Not());

                // dWithinTol <=> StartX[i] - EndX[j] <= DifDistColision
                mModelCP.AddLessOrEqual(gap, DifDistColision).OnlyEnforceIf(dWithinTol);
                mModelCP.AddGreaterThan(gap, DifDistColision).OnlyEnforceIf(dWithinTol.Not());

                // isAdjacent <=> (dNonNeg AND dWithinTol)
                mModelCP.AddEquality(isAdjacent, 1).OnlyEnforceIf({dNonNeg, dWithinTol});
                mModelCP.AddImplication(isAdjacent, dNonNeg);
                mModelCP.AddImplication(isAdjacent, dWithinTol);

                const BoolVar &overlapsYZ =
                    i < j ? mItemsOverlapsYZ[s][i][j - i - 1] : mItemsOverlapsYZ[s][j][i - j - 1];

                // mLeftYZ[s][i][j] <=> adjacent in X AND overlap in YZ
                mModelCP.AddImplication(mLeftYZ[s][i][j], isAdjacent);
                mModelCP.AddImplication(mLeftYZ[s][i][j], overlapsYZ);
                mModelCP.AddEquality(mLeftYZ[s][i][j], 1).OnlyEnforceIf({isAdjacent, overlapsYZ});
                mModelCP.AddImplication(isAdjacent.Not(), mLeftYZ[s][i][j].Not());
                mModelCP.AddImplication(overlapsYZ.Not(), mLeftYZ[s][i][j].Not());
            }
        }
    }
}

void ContainerLoadingCP_MultDrop::CreateCompactnessArea()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            ORLinExpr supportedAreaExpr;
            int       maxAreaI = mItems[i].Dz * std::max(mItems[i].Dx, mItems[i].Dy);

            for(int j : vetOfStops[s])
            {
                if(i == j)
                    continue;

                int    maxAreaJ = mItems[j].Dz * std::max(mItems[j].Dx, mItems[j].Dy);
                IntVar usableArea = mModelCP.NewIntVar({0, std::max(maxAreaI, maxAreaJ)});
                const IntVar &overlap =
                    i < j ? mOverlapAreasYZ[s][i][j - i - 1] : mOverlapAreasYZ[s][j][i - j - 1];

                mModelCP.AddEquality(usableArea, overlap).OnlyEnforceIf(mLeftYZ[s][i][j]);
                mModelCP.AddEquality(usableArea, 0).OnlyEnforceIf(mLeftYZ[s][i][j].Not());
                supportedAreaExpr += usableArea;
            }

            const int64_t areaNoRot =
                static_cast<int64_t>(std::ceil(msupportAreaLeft * mItems[i].Dy * mItems[i].Dz));
            const int64_t areaRotZ =
                static_cast<int64_t>(std::ceil(msupportAreaLeft * mItems[i].Dx * mItems[i].Dz));

            if(!input.useTopItem)
            {
                mModelCP.AddGreaterOrEqual(supportedAreaExpr, areaNoRot)
                    .OnlyEnforceIf({mPlacedOnLeft[s][i].Not(), mOrientation[s][i][NoRotation]});
                mModelCP.AddGreaterOrEqual(supportedAreaExpr, areaRotZ)
                    .OnlyEnforceIf({mPlacedOnLeft[s][i].Not(), mOrientation[s][i][RotationZ]});
            }
            else
            {
                mModelCP.AddGreaterOrEqual(supportedAreaExpr, areaNoRot)
                    .OnlyEnforceIf({mPlacedOnLeft[s][i].Not(), mOrientation[s][i][NoRotation],
                                    mTopBool[s][i].Not()});
                mModelCP.AddGreaterOrEqual(supportedAreaExpr, areaRotZ)
                    .OnlyEnforceIf({mPlacedOnLeft[s][i].Not(), mOrientation[s][i][RotationZ],
                                    mTopBool[s][i].Not()});
            }
        }
    }
}

void ContainerLoadingCP_MultDrop::CreateYZIntersectionBool()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(j <= i)
                    continue;

                const BoolVar      &overlap = mItemsOverlapsYZ[s][i][j - i - 1];
                const ORBoolVars1D &dir = mRelativeDirections[s][i][j];

                mModelCP.AddAtLeastOne({overlap, dir[LeftY], dir[RightY], dir[BelowZ], dir[AboveZ]});

                mModelCP.AddImplication(dir[LeftY], overlap.Not());
                mModelCP.AddImplication(dir[RightY], overlap.Not());
                mModelCP.AddImplication(dir[BelowZ], overlap.Not());
                mModelCP.AddImplication(dir[AboveZ], overlap.Not());
            }
        }
    }
}

void ContainerLoadingCP_MultDrop::CreateYZIntersectionArea()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            for(int j : vetOfStops[s])
            {
                if(j <= i)
                    continue;

                const int      positionJ = j - i - 1;
                const BoolVar &overlap = mItemsOverlapsYZ[s][i][positionJ];

                // Overlap in z
                IntVar diffZij = mModelCP.NewIntVar({0, mContainer.Dz});
                mModelCP.AddEquality(diffZij, mEndPositionsZ[s][i] - mStartPositionsZ[s][j])
                    .OnlyEnforceIf(overlap);
                IntVar diffZji = mModelCP.NewIntVar({0, mContainer.Dz});
                mModelCP.AddEquality(diffZji, mEndPositionsZ[s][j] - mStartPositionsZ[s][i])
                    .OnlyEnforceIf(overlap);
                IntVar zOverlap = mModelCP.NewIntVar({0, mContainer.Dz});
                mModelCP.AddMinEquality(zOverlap,
                                        {diffZij, diffZji, mHeights[s][i], mHeights[s][j]});
                mModelCP.AddEquality(zOverlap, 0).OnlyEnforceIf(overlap.Not());

                // Overlap in y
                IntVar diffYij = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP.AddEquality(diffYij, mEndPositionsY[s][i] - mStartPositionsY[s][j])
                    .OnlyEnforceIf(overlap);
                IntVar diffYji = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP.AddEquality(diffYji, mEndPositionsY[s][j] - mStartPositionsY[s][i])
                    .OnlyEnforceIf(overlap);
                IntVar yOverlap = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP.AddMinEquality(yOverlap, {diffYij, diffYji, mWidths[s][i], mWidths[s][j]});
                mModelCP.AddEquality(yOverlap, 0).OnlyEnforceIf(overlap.Not());

                // Area
                mModelCP.AddMultiplicationEquality(mOverlapAreasYZ[s][i][positionJ],
                                                   {zOverlap, yOverlap});

                mModelCP.AddEquality(diffZij, 0).OnlyEnforceIf(overlap.Not());
                mModelCP.AddEquality(diffZji, 0).OnlyEnforceIf(overlap.Not());
                mModelCP.AddEquality(diffYij, 0).OnlyEnforceIf(overlap.Not());
                mModelCP.AddEquality(diffYji, 0).OnlyEnforceIf(overlap.Not());
            }
        }
    }
}

void ContainerLoadingCP_MultDrop::CreateOnLeftConstraints()
{
    for(int s = 0; s < numStops; ++s)
    {
        for(int i : vetOfStops[s])
        {
            mModelCP.AddEquality(mStartPositionsX[s][i], 0).OnlyEnforceIf(mPlacedOnLeft[s][i]);
            mModelCP.AddGreaterThan(mStartPositionsX[s][i], 0)
                .OnlyEnforceIf(mPlacedOnLeft[s][i].Not());
        }
    }
}

} // namespace Algorithms
} // namespace ContainerLoading
