#include "OPP_CP_3D.h"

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
void ContainerLoadingCP::BuildModel()
{
    // GravityCm = 2.2;

    for(auto& item:mItems)
    {
        item.pos = item.pos - 1;
        numStops = std::max(item.pos+1, numStops);

    }

    //std::printf("\nnumStops: %d\n\n", numStops);

    vetOfStops = Vector<std::set<int>>(numStops);

    int id = 0;
    for(auto& item:mItems)
    {
        vetOfStops[item.pos].insert(id);
        //std::printf("Id: %d => %d; %d; %f\n", (int)id, (int)item.ExternId, item.pos, item.Weight);

        id += 1;
    }

    for(int p=0; p < numStops; ++p)
    {
        for(int t=p+1; t < numStops; ++t)
        {
            vetOfStops[p].insert(vetOfStops[t].begin(), vetOfStops[t].end());
        }
    }


    CreateVariables();
    AddConstraints();

    // Diagnostic: a given loading (cpFixedLoadingG) instead of free positions
    if(cpFixedLoadingG)
    {
        static const std::map<Orientation, int> mapOrientationRotation = {
            {NoRotation, 0}, {RotationZ, 1}, {RotationX, 2}};
        const std::vector<Array<int, 4>> &fixed = *cpFixedLoadingG;
        for(size_t i = 0; i < mItems.size() && i < fixed.size(); ++i)
        {
            mModelCP.AddEquality(mStartPositionsX[i], fixed[i][0]);
            mModelCP.AddEquality(mStartPositionsY[i], fixed[i][1]);
            mModelCP.AddEquality(mStartPositionsZ[i], fixed[i][2]);
            for(size_t o = 0; o < mItemOrientations.size(); ++o)
                if(mapOrientationRotation.at(mItemOrientations[o]) == fixed[i][3])
                    mModelCP.AddEquality(mOrientation[i][o], 1);
        }
    }
    // std::printf("End BuildModel\n");

    ////AddObjective();
}

LoadingStatus ContainerLoadingCP::Solve()
{
    BuildModel();

    operations_research::sat::SatParameters parameters;
    SetParameters(parameters);
    // parameters.set_search_branching(operations_research::sat::SatParameters_SearchBranching_FIXED_SEARCH);

    operations_research::sat::Model model = operations_research::sat::Model();
    model.Add(operations_research::sat::NewSatParameters(parameters));
    // mModelCP.AddDecisionStrategy(propagateVars,
    //     operations_research::sat::DecisionStrategyProto::CHOOSE_FIRST,
    //     operations_research::sat::DecisionStrategyProto::SELECT_MIN_VALUE);
    operations_research::sat::CpModelProto protoModel = mModelCP.Build();
    // protoModel(propagateVars,
    //                                operations_research::sat::DecisionStrategyProto::CHOOSE_FIRST,
    //                                operations_research::sat::DecisionStrategyProto::SELECT_MIN_VALUE);
    ////auto validationResponse = operations_research::sat::ValidateCpModel(protoModel);
    ////LOG(INFO) << validationResponse;

    // std::printf("Ini SolveCpModel\n");
    mResponse = operations_research::sat::SolveCpModel(protoModel, &model);
    // std::printf("END SolveCpModel\n");
    ////LOG(INFO) << operations_research::sat::CpSolverResponseStats(mResponse);

    // GravityMM = GravityMM_const;

    ////PrintSolution(Items, mResponse);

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

void ContainerLoadingCP::WriteProtoModel(
    const operations_research::sat::CpModelProto &protoModel) const
{
    std::string   protoModelString = protoModel.DebugString();
    std::ofstream file("protoModel_basicDomain.txt");
    file << protoModelString;
    file.close();
}

void ContainerLoadingCP::SetParameters(operations_research::sat::SatParameters &parameters) const
{
    parameters.set_num_search_workers(mParams.Threads);
    parameters.set_log_search_progress(mParams.LogFlag);
    ////parameters.set_search_branching(parameters.PORTFOLIO_SEARCH);
    parameters.set_max_time_in_seconds(mMaxRuntime);
    parameters.set_stop_after_first_solution(true);
    // Setting seed value is without effect for parallel mode
    // https://github.com/google/or-tools/issues/2793
    parameters.set_random_seed(mParams.Seed);

    ////parameters.set_cp_model_presolve(false);

    // Example how to set decision strategies, but not helpful here.
    /*
    cp_model.AddDecisionStrategy(mStartPositionsY,
        operations_research::sat::DecisionStrategyProto::VariableSelectionStrategy::DecisionStrategyProto_VariableSelectionStrategy_CHOOSE_LOWEST_MIN,
        operations_research::sat::DecisionStrategyProto::DomainReductionStrategy::DecisionStrategyProto_DomainReductionStrategy_SELECT_MIN_VALUE);
    mModelCP.AddDecisionStrategy(mStartPositionsX,
        operations_research::sat::DecisionStrategyProto::VariableSelectionStrategy::DecisionStrategyProto_VariableSelectionStrategy_CHOOSE_LOWEST_MIN,
        operations_research::sat::DecisionStrategyProto::DomainReductionStrategy::DecisionStrategyProto_DomainReductionStrategy_SELECT_MIN_VALUE);
    cp_model.AddDecisionStrategy(mStartPositionsZ,
        operations_research::sat::DecisionStrategyProto::VariableSelectionStrategy::DecisionStrategyProto_VariableSelectionStrategy_CHOOSE_LOWEST_MIN,
        operations_research::sat::DecisionStrategyProto::DomainReductionStrategy::DecisionStrategyProto_DomainReductionStrategy_SELECT_MIN_VALUE);
        */

    // Example how to set solution observer
    /*
    auto observer = operations_research::sat::NewFeasibleSolutionObserver([&](const
    operations_research::sat::CpSolverResponse mResponse) { LOG(INFO) << "Length " <<
    operations_research::sat::SolutionIntegerValue(mResponse, mMaxLength); LOG(INFO) <<
    "LB " << mResponse.best_objective_bound();
        });
    model.Add(observer);
    */
}

/*
void ContainerLoadingCP::PrintSolution()
{
    for (size_t i = 0; i < mItems.size(); ++i)
    {
        LOG(INFO) << "Item " << std::to_string(i) << ": ("
                  << operations_research::sat::SolutionIntegerValue(mResponse,
mStartPositionsX[i]) << ","
                  << operations_research::sat::SolutionIntegerValue(mResponse,
mStartPositionsY[i]) << ","
                  << operations_research::sat::SolutionIntegerValue(mResponse,
mStartPositionsZ[i]) << ") | ("
                  << operations_research::sat::SolutionIntegerValue(mResponse,
mLengths[i]) << ","
                  << operations_research::sat::SolutionIntegerValue(mResponse, mWidths[i])
<< ","
                  << operations_research::sat::SolutionIntegerValue(mResponse,
mHeights[i]) << ") | ("
                  << operations_research::sat::SolutionIntegerValue(mResponse,
mEndPositionsX[i]) << ","
                  << operations_research::sat::SolutionIntegerValue(mResponse,
mEndPositionsY[i]) << ","
                  << operations_research::sat::SolutionIntegerValue(mResponse,
mEndPositionsZ[i]) << ")";
    }

    for (size_t i = 0; i < mItems.size(); ++i)
    {
        mRelativeDirections.emplace_back();
        for (size_t j = 0; j < mItems.size(); ++j)
        {
            mRelativeDirections[i].emplace_back();
            std::stringstream vars;
            vars << std::to_string(i) << "_" << std::to_string(j) << ": ";
            for (const auto& dimension: mDimensions)
            {
                vars << operations_research::sat::SolutionBooleanValue(
                    mResponse, mRelativeDirections[i][j][dimension.FirstDirection])
                     << " ";
                vars << operations_research::sat::SolutionBooleanValue(
                    mResponse, mRelativeDirections[i][j][dimension.SecondDirection])
                     << " ";
            }

            vars << " | ";
            vars << operations_research::sat::SolutionIntegerValue(mResponse,
mOverlapAreasXY[i][j]); LOG(INFO) << vars.str();
        }
    }
}
*/

void ContainerLoadingCP::PrintSolution(std::vector<Array<int, 4>> &vetPos,
                                       double                     &fk,
                                       double                     &fFA,
                                       double                     &fRA,
                                       double                     &fTA,
                                       VectorI                    &vetSumAreasLeft)
{
    // std::printf("Model\n");

    vetPos = std::vector<Array<int, 4>>();
    vetPos.reserve(mItems.size());

    Array<int, 4> array;

    int64_t fk_int;
    //if(input.axleWights)
    //    fk_int = operations_research::sat::SolutionIntegerValue(mResponse, forceK);

    // int sumLeft =
    //     operations_research::sat::SolutionIntegerValue(mResponse, sumLeftBalancedLoading);
    // std::printf("sumLeft: %f\n", sumLeft / (double)scaleBalancedLoading);

    // int sumRight = operations_research::sat::SolutionIntegerValue(
    //     mResponse, sumRightBalancedLoading);
    // std::printf("sumRight: %f\n", sumRight / (double)scaleBalancedLoading);

    static std::map<Orientation, int> mapOritentationRotation = {
        {NoRotation, 0}, {RotationZ, 1}, {RotationX, 2}};

    if(input.axleWights)
    {
        /*
        fk = operations_research::sat::SolutionIntegerValue(mResponse, forceK) / (double)scale;
        fFA = operations_research::sat::SolutionIntegerValue(mResponse, forceFA) / (double)scale;
        ;
        fRA = operations_research::sat::SolutionIntegerValue(mResponse, forceRA) / (double)scale;
        ;
        fTA = operations_research::sat::SolutionIntegerValue(mResponse, forceTA) / (double)scale;
        ;
        */
        // std::printf("FROM CP: fK: %.f; fFA: %.f; fRA: %.f; fTA: %.f\n", fk, fFA, fRA, fTA);
    }

    Vector<double> fK_(numStops);
    Vector<double> fFA_(numStops);
    Vector<double> fRA_(numStops);
    Vector<double> fTA_(numStops);

    fK_.setAll(0.0);
    fFA_.setAll(0.0);
    fRA_.setAll(0.0);
    fTA_.setAll(0.0);

    Vector<double>  sumF(numStops);
    Vector<double>  sumM(numStops);
    Vector<int64_t> sumM_int(numStops);

    sumF.setAll(0.0);
    sumM.setAll(0.0);
    sumM_int.setAll(0);

    // std::printf("\nR: ");

    Vector<double> leftBalancedLoading(numStops);
    Vector<double> rightBalancedLoading(numStops);

    leftBalancedLoading.setAll(0.0);
    rightBalancedLoading.setAll(0.0);

    // std::printf("placedOnLeft: \n\n");

    for(size_t i = 0; i < mItems.size(); ++i)
    {
        // mPlacedOnLeft exists only with compactness (the value is not used here)
        // bool placedOnLeft = input.compactness &&
        //     operations_research::sat::SolutionIntegerValue(mResponse, mPlacedOnLeft[i]);
        //std::printf("%d: %d\n", mItems[i].InternId, placedOnLeft);

        if(input.axleWights)
        {
            int64_t r_int = operations_research::sat::SolutionIntegerValue(mResponse, mR[i]);
            double  r =
                operations_research::sat::SolutionIntegerValue(mResponse, mR[i]) / (double)scale;
            // std::printf("%ld: %.1f; ", mItems[i].ExternId, r);

            double f = mItems[i].Weight * GravityCmConst;

            for(int s=0; s < numStops; ++s)
            {
                if(vetOfStops[s].contains(i))
                {
                    sumF[s] += f;
                    sumM[s] += f * r;

                    sumM_int[s] += r_int * ((int64_t)mItems[i].Weight * GravityCmConst);
                }

                if(input.modelType == 0)
                    break;
            }
        }
        // bool top = operations_research::sat::SolutionBooleanValue(mResponse, mTopBool[i]);
        // if(top)
        //     std::printf("Item(%d) is topItem\n", (int)mItems[i].ExternId);

        // if (input.axleWights) {
        //     std::cout<<"item: "<<i<<"\n";
        //     std::cout<<"mStartPositionsX:
        //     "<<operations_research::sat::SolutionIntegerValue(mResponse,
        //     mStartPositionsX[i])<<std::endl; std::cout<<"mR:
        //     "<<operations_research::sat::SolutionIntegerValue(mResponse,
        //     mR[i])<<std::endl; std::cout<<"MR
        //     CHECK"<<2*operations_research::sat::SolutionIntegerValue(mResponse, mR[i])
        //     << " " << 2*semiTrailer.distanceCargoSpaceTrailerAxle
        //     -2*operations_research::sat::SolutionIntegerValue(mResponse,
        //     mStartPositionsX[i]) -
        //     operations_research::sat::SolutionIntegerValue(mResponse,
        //     mLengths[i])<<std::endl;
        // }
        array[0] = operations_research::sat::SolutionIntegerValue(mResponse, mStartPositionsX[i]);
        array[1] = operations_research::sat::SolutionIntegerValue(mResponse, mStartPositionsY[i]);
        array[2] = operations_research::sat::SolutionIntegerValue(mResponse, mStartPositionsZ[i]);

        Array<int, 3> arrayEnd;
        arrayEnd[0] = operations_research::sat::SolutionIntegerValue(mResponse, mEndPositionsX[i]);
        arrayEnd[1] = operations_research::sat::SolutionIntegerValue(mResponse, mEndPositionsY[i]);
        arrayEnd[2] = operations_research::sat::SolutionIntegerValue(mResponse, mEndPositionsZ[i]);

        int dx, dy, dz;
        dx = operations_research::sat::SolutionIntegerValue(mResponse, mLengths[i]);
        dy = operations_research::sat::SolutionIntegerValue(mResponse, mWidths[i]);
        dz = operations_research::sat::SolutionIntegerValue(mResponse, mHeights[i]);

        if((array[0] + dx) != arrayEnd[0])
        {
            std::cout << "Erro: start0(" << array[0] << ") + dx(" << dx << "): " << array[0] + dx
                      << " != " << arrayEnd[0] << "\n";
        }

        if((array[1] + dy) != arrayEnd[1])
        {
            std::cout << "Erro: start0(" << array[1] << ") + dy(" << dy << "): " << array[1] + dy
                      << " != " << arrayEnd[1] << "\n";
        }

        if((array[2] + dz) != arrayEnd[2])
        {
            std::cout << "Erro: start0(" << array[2] << ") + dz(" << dz << "): " << array[2] + dz
                      << " != " << arrayEnd[2] << "\n";
        }

        for(size_t o = 0; o < mItemOrientations.size(); ++o)
        {
            bool util =
                operations_research::sat::SolutionBooleanValue(mResponse, mOrientation[i][o]);
            if(util)
            {
                array[3] = (int)mapOritentationRotation[mItemOrientations[o]];
                if(array[3] >= 2)
                {
                    std::printf("Error");
                    PRINT_THROW();
                }
                break;
            }
        }

        vetPos.push_back(array);

        if(input.balancedLoading)
        {
            double left = SolucaoNS::computeLeftBalancedLoading(array[1], dy, mItems[i].Weight);
            double right = mItems[i].Weight - left;

            for(int s=0; s < numStops; ++s)
            {
                if(vetOfStops[s].contains(i))
                {
                    leftBalancedLoading[s]  += left;
                    rightBalancedLoading[s] += right;
                }

                if(input.modelType == 0)
                    break;
            }
        }

        int sumArea =
            operations_research::sat::SolutionIntegerValue(mResponse, sumAreaCompactness[i]);
        vetSumAreasLeft[i] = sumArea;

        // std::printf("Sum Area item(%d): %d\n", (int)mItems[i].ExternId, sumArea);

        // std::printf("%d: ", (int)mItems[i].ExternId);
        /*
        for(int j=0; j < mItems.size(); ++j)
        {
            if(i == j)
                std::cout<<"0 ";

            bool sup = operations_research::sat::SolutionBooleanValue(mResponse,
        mSupportXY[i][j]);

            std::printf("%d(%d) ", (int)mItems[j].ExternId, (int)sup);
        }

        std::cout<<"\n";
        */
    }
    // std::printf("\n\n");


    if(input.balancedLoading)
    {

        int tolBalance = 5;

        for(int s=0; s < numStops; ++s)
        {
            double rightBalancedLoading_ =
                SolutionIntegerValue(mResponse, sumRightBalancedLoading[s]) /
                                           (double)scaleBalancedLoading2;

            double leftBalancedLoading_ =
                SolutionIntegerValue(mResponse, sumLeftBalancedLoading[s]) /
                                            (double)scaleBalancedLoading2;

            if(std::abs(rightBalancedLoading_ - rightBalancedLoading[s]) >= tolBalance)
            {
                std::printf("Error in rightBalancedLoading\nComputed: \t %.2f\nModel: \t %.2f\n\n",
                            rightBalancedLoading[s],
                            rightBalancedLoading_);
                PRINT_THROW();
            }

            if(std::abs(leftBalancedLoading_ - leftBalancedLoading[s]) >= tolBalance)
            {
                std::printf("Error in leftBalancedLoading\nComputed: \t %.2f\nModel: \t %.2f\n\n",
                            leftBalancedLoading[s],
                            leftBalancedLoading_);
                PRINT_THROW();
            }

            //std::printf("\trightBalancedLoading: %.1f\n", rightBalancedLoading_);
            //std::printf("\tleftBalancedLoading: %.1f\n", leftBalancedLoading_);

            if(input.modelType == 0)
                break;
        }


        // std::printf("rightBalancedLoading\nComputed: \t %.2f\nModel: \t %.2f\n\n",
        //             rightBalancedLoading, rightBalancedLoading_);

        // std::printf("balancedLoading consistency test skiped!\n");
    }


    // std::printf("axleWights not check!");
    if(!input.axleWights)
        return;

    //std::printf("axleWights NOT CHECKET\n\n");
    //return;

    //     mModelCP
    //.AddGreaterOrEqual(semiTrailer.distanceKingpinTrailerAxle * forceK,
    //                   sumMoments +  scale * semiTrailer.massTrailer * GravityCmConst *
    //                                    semiTrailer.distanceMassTrailerTrailerAxle - scale)

    //int64_t lhs = semiTrailer.distanceKingpinTrailerAxle * fk_int;
    //int64_t rhs = sumM_int + scale * semiTrailer.massTrailer * GravityCmConst *
    //                             semiTrailer.distanceMassTrailerTrailerAxle;

    /*
    std::printf("\n\nlhs: \t %lld\nrhs: \t %lld\n\n", lhs, rhs);

    printf("************\n\nforceK CP = %lld\n", fk_int);
    printf("forceK physical = %.6f\n", fk_int / (double)scale);

    printf("distanceKingpinTrailerAxle = %d\n",
           semiTrailer.distanceKingpinTrailerAxle);

    printf("sumM_int = %lld\n", sumM_int);

    printf("trailerMoment = %lld\n\n************\n\n",
           (int64_t)scale *
               (int64_t)semiTrailer.massTrailer *
               (int64_t)GravityCmConst *
               (int64_t)semiTrailer.distanceMassTrailerTrailerAxle);
    */

    int64_t trailerMoment = (int64_t)scale * (int64_t)semiTrailer.massTrailer *
                            (int64_t)GravityCmConst *
                            (int64_t)semiTrailer.distanceMassTrailerTrailerAxle;
    //lhs = (int64_t)semiTrailer.distanceKingpinTrailerAxle * fk_int;

    //rhs = sumM_int + trailerMoment;

    /*
    printf("############\n\nlhs          = %lld\n", lhs);
    printf("sumM_int     = %lld\n", sumM_int);
    printf("trailer      = %lld\n", trailerMoment);
    printf("rhs          = %lld\n", rhs);
    printf("difference   = %lld\n\n#############\n", lhs-rhs);
    */
    for(int s=0; s < numStops; ++s)
    {

        double fk = operations_research::sat::SolutionIntegerValue(mResponse, forceK[s]) /
                    (double)scale;

        double fFA = operations_research::sat::SolutionIntegerValue(mResponse, forceFA[s]) /
                     (double)scale;

        double fRA = operations_research::sat::SolutionIntegerValue(mResponse, forceRA[s]) /
                     (double)scale;

        double fTA = operations_research::sat::SolutionIntegerValue(mResponse, forceTA[s]) /
                     (double)scale;


        fK_[s] = (1.0 / (double)semiTrailer.distanceKingpinTrailerAxle) *
                 (sumM[s] + (double)semiTrailer.massTrailer * GravityCm *
                                semiTrailer.distanceMassTrailerTrailerAxle);

        fFA_[s] = (1.0 / (double)semiTrailer.wheelBase) *
                  (fK_[s] * (double)semiTrailer.distanceKingpinRearAxle +
                   (double)semiTrailer.massTractor * GravityCm *
                       semiTrailer.distanceMassTractorRearAxle);

        fRA_[s] = fK_[s] + (double)semiTrailer.massTractor * GravityCm - fFA_[s];

        fTA_[s] = sumF[s] + (double)semiTrailer.massTrailer * GravityCm - fK_[s];

               // std::printf("\n\n");

               // std::printf(
               //     "Computed with r from model: \n\nfk_: \t %.1f\nfFA_ \t %.1f\nfRA_: \t %.1f\nfTA_: \t
               //     %.1f\n\n",
               //             fK_, fFA_, fRA_, fTA_);

        const int tolF = 5;

        if(std::abs(fk - fK_[s]) >= tolF)
        {
            std::printf("Error, \n\tFK_int: \t%.2f\n\tFK: \t%.2f", fk, fK_[s]);
            PRINT_THROW();
        }

        if(std::abs(fFA - fFA_[s]) >= tolF)
        {
            std::printf("Error, \n\tfFA_int: \t%.2f\n\tfFA: \t%.2f", fFA, fFA_[s]);
            PRINT_THROW();
        }

        if(std::abs(fRA - fRA_[s]) >= tolF)
        {
            std::printf("Error, \n\tfRA_int: \t%.2f\n\tfRA: \t%.2f", fRA, fRA_[s]);
            PRINT_THROW();
        }

        if(std::abs(fTA - fTA_[s]) >= tolF)
        {
            std::printf("Error, \n\tfRA_int: \t%.2f\n\tfRA: \t%.2f", fTA, fTA_[s]);
            PRINT_THROW();
        }

        if(input.modelType == 0)
            break;
    }

    // std::printf("mMinX: %d",
    //             (int)operations_research::sat::SolutionIntegerValue(mResponse, mMinX));

    /*
    size_t numberOfItems = mItems.size();
    for (size_t i = 0; i < numberOfItems; ++i)
    {
        for (size_t j = 0; j < numberOfItems; ++j)
        {
            if (i == j || mItems[i].pos >= mItems[j].pos)
            {
                continue;
            }

            for (size_t d = 0; d < mDimensions.size(); ++d)
            {
                const Dimension& dimension = mDimensions[d];

                bool fisrtDir =  operations_research::sat::SolutionBooleanValue(mResponse,
    mRelativeDirections[i][j][dimension.FirstDirection]); bool secondDir =
    operations_research::sat::SolutionBooleanValue(mResponse,
    mRelativeDirections[i][j][dimension.SecondDirection]);


                switch (d)
                {
                case AxisX:
                    // InFrontX, BehindX
                    std::printf("\tmRelativeDirections[%d][%d][InFrontX]: %d", (int)i,
    (int)j, (int)fisrtDir);
                    //std::printf("\tmRelativeDirections[%d][%d][BehindX]: %d", (int)i,
    (int)j, (int)secondDir); break;

                case AxisY:
                    // AxisY, RightY, LeftY
                    std::printf("\tmRelativeDirections[%d][%d][RightY]: %d", (int)i,
    (int)j, (int)fisrtDir); std::printf("\tmRelativeDirections[%d][%d][LeftY]: %d",
    (int)i, (int)j, (int)secondDir); break;

                 case AxisZ:
                    // AxisZ, AboveZ, BelowZ
                    std::printf("\tmRelativeDirections[%d][%d][AboveZ]: %d", (int)i,
    (int)j, (int)fisrtDir);
                    //std::printf("\tmRelativeDirections[%d][%d][LeftY]: %d", (int)i,
    (int)j, (int)secondDir); break; default: break;
                }

            }

            std::cout<<"\n";

        }
        std::cout<<"\n\n";
    }


    for(size_t i=0; i < numberOfItems; ++i)
    {
        int z = operations_research::sat::SolutionIntegerValue(mResponse,
    mStartPositionsZ[i]); std::printf("%d: %d\n", (int)i, z);
    }

    std::cout<<"\n";
  */
}

void ContainerLoadingCP::ExtractPacking(std::vector<Cuboid> &items) const
{
    for(size_t i = 0; i < items.size(); ++i)
    {
        auto &item = items[i];

        item.Rotated = (Rotation)operations_research::sat::SolutionBooleanValue(
            mResponse, mOrientation[i][RotationZ]);

        item.X = operations_research::sat::SolutionIntegerValue(mResponse, mStartPositionsX[i]);
        item.Y = operations_research::sat::SolutionIntegerValue(mResponse, mStartPositionsY[i]);
        item.Z = operations_research::sat::SolutionIntegerValue(mResponse, mStartPositionsZ[i]);
    }
}

std::vector<int> ContainerLoadingCP::ExtractSequence() const
{
    std::vector<std::tuple<int, int>> assignments;
    assignments.reserve(mNumberCustomers);
    for(size_t i = 0; i < mNumberCustomers; ++i)
    {
        assignments.emplace_back(
            operations_research::sat::SolutionIntegerValue(mResponse, mCustomerPosition[i]), i);
    }

    std::ranges::sort(assignments);

    std::vector<int> sequence = std::vector<int>();
    sequence.reserve(assignments.size());
    for(const auto &[position, id] : assignments)
    {
        sequence.push_back(id);
    }

    return sequence;
}

void ContainerLoadingCP::addVarsToPropagateVars()
{
    propagateVars = ORIntVars1D();

    propagateVars.insert(propagateVars.end(), mStartPositionsX.begin(), mStartPositionsX.end());
    propagateVars.insert(propagateVars.end(), mStartPositionsY.begin(), mStartPositionsY.end());
    propagateVars.insert(propagateVars.end(), mStartPositionsZ.begin(), mStartPositionsZ.end());
}

void ContainerLoadingCP::CreateVariables()
{
    size_t numberOfItems = mItems.size();
    //    std::printf("numberOfItems: %ld\n", numberOfItems);
    // std::printf("CreateVariables: GravityMM: %f\n", GravityMM);

    if(input.axleWights)
    {
        // cleaned this up, shouldnt make a difference
        // TODO: CHECK,
        int maxK = semiTrailer.maxMassRearAxle + semiTrailer.maxMassFrontAxle;

        forceK  = Vector<operations_research::sat::IntVar>(numStops);
        forceRA = Vector<operations_research::sat::IntVar>(numStops);
        forceFA = Vector<operations_research::sat::IntVar>(numStops);
        forceTA = Vector<operations_research::sat::IntVar>(numStops);

        for(int s=0; s < numStops; ++s)
        {
            forceK[s]  = mModelCP.NewIntVar({0,
                            scale * (int64_t)(GravityCmConst * maxK)});
            forceRA[s] = mModelCP.NewIntVar({0,
                            scale * (int64_t)(GravityCmConst * semiTrailer.maxMassRearAxle)});
            forceFA[s] = mModelCP.NewIntVar({0,
                            scale * (int64_t)(GravityCmConst * semiTrailer.maxMassFrontAxle)});

            forceTA[s] = mModelCP.NewIntVar({0,
                            scale * (int64_t)(GravityCmConst * semiTrailer.maxMassTrailerAxle)});

            if(input.modelType == 0)
                break;
        }

        int max0 =
            std::max(scale * GravityCm * maxK, scale * GravityCm * semiTrailer.maxMassFrontAxle);
        int max = std::max(max0, (int)(scale * GravityCm * semiTrailer.maxMassTrailerAxle));

        // std::printf("Max force: %d\n", max);

        // std::printf("max FK: %d\nmax FRA: %d\nmax FA: %d\nmax FTA: %d", (int)maxFK,
        // GravityMM*semiTrailer.maxMassRearAxle,
        //             GravityMM*semiTrailer.maxMassFrontAxle,
        //             GravityMM*semiTrailer.maxMassTrailerAxle);
    }

    int totalMass = 0;
    for(int i = 0; i < mItems.size(); ++i)
        totalMass += mItems[i].Weight;

    int limitWight = std::ceil(totalMass * input.balancedLoadingD) * scaleBalancedLoading2;

    if(input.balancedLoading)
    {
        sumRightBalancedLoading = Vector<operations_research::sat::IntVar>(numStops);
        sumLeftBalancedLoading  = Vector<operations_research::sat::IntVar>(numStops);

        for(int s=0; s < numStops; ++s)
        {
            sumRightBalancedLoading[s] = mModelCP.NewIntVar({0, limitWight});
            sumLeftBalancedLoading[s]  = mModelCP.NewIntVar({0, limitWight});

            if(input.modelType == 0)
                break;
        }
    }

    std::vector<Cuboid> itemCopy;
    itemCopy.reserve(mItems.size());
    for(const auto &item : mItems)
    {
        itemCopy.push_back(item);
    }

    auto placementPointsPerType =
        PlacementPointGenerator::GeneratePlacementPatterns(mContainer,
                                                           itemCopy,
                                                           mPlacementPatternTypeX,
                                                           mPlacementPatternTypeY,
                                                           mPlacementPatternTypeZ);

    mStartPositionsX.reserve(numberOfItems);
    mEndPositionsX.reserve(numberOfItems);
    mStartPositionsY.reserve(numberOfItems);
    mEndPositionsY.reserve(numberOfItems);
    mStartPositionsZ.reserve(numberOfItems);
    mEndPositionsZ.reserve(numberOfItems);
    sumAreaCompactness.reserve(numberOfItems);

    for(size_t i = 0; i < numberOfItems; i++)
    {
        const Cuboid &item = mItems[i];
        int minLength = item.EnableHorizontalRotation ? std::min(item.Dx, item.Dy) : item.Dx;
        int minWidth = item.EnableHorizontalRotation ? std::min(item.Dx, item.Dy) : item.Dy;

        // operations_research::Domain::FromValues(placementPointsPerType[item].X
        mStartPositionsX.emplace_back(mModelCP.NewIntVar({0, mContainer.Dx}));
        mEndPositionsX.emplace_back(mModelCP.NewIntVar({minLength, mContainer.Dx}));

        // operations_research::Domain::FromValues(placementPointsPerType[item].Y
        mStartPositionsY.emplace_back(mModelCP.NewIntVar({0, mContainer.Dy}));
        mEndPositionsY.emplace_back(mModelCP.NewIntVar({minWidth, mContainer.Dy}));

        // operations_research::Domain::FromValues(placementPointsPerType[item].Z
        mStartPositionsZ.emplace_back(mModelCP.NewIntVar({0, mContainer.Dz}));
        mEndPositionsZ.emplace_back(mModelCP.NewIntVar({item.Dz, mContainer.Dz}));

        if(input.axleWights)
            mR.emplace_back(mModelCP.NewIntVar({-scale * mContainer.Dx, scale * mContainer.Dx}));

        int max = std::max(item.Dx * item.Dz, item.Dy * item.Dz);

        sumAreaCompactness.emplace_back(mModelCP.NewIntVar({0, max}));
    }

    mLengths.reserve(numberOfItems);
    mWidths.reserve(numberOfItems);
    mHeights.reserve(numberOfItems);

    for(size_t i = 0; i < numberOfItems; i++)
    {
        const Cuboid &item = mItems[i];

        int minLength = item.EnableHorizontalRotation ? std::min(item.Dx, item.Dy) : item.Dx;
        int minWidth = item.EnableHorizontalRotation ? std::min(item.Dx, item.Dy) : item.Dy;

        int maxLength = item.EnableHorizontalRotation ? std::max(item.Dx, item.Dy) : item.Dx;
        int maxWidth = item.EnableHorizontalRotation ? std::max(item.Dx, item.Dy) : item.Dy;

        mLengths.emplace_back(mModelCP.NewIntVar(operations_research::Domain::FromIntervals(
            {{minLength, minLength}, {maxLength, maxLength}})));

        mWidths.emplace_back(mModelCP.NewIntVar(operations_research::Domain::FromIntervals(
            {{minWidth, minWidth}, {maxWidth, maxWidth}})));

        mHeights.emplace_back(mModelCP.NewIntVar({item.Dz, item.Dz}));
    }

    mPlacedOnFloor.reserve(numberOfItems);

    if(input.compactness)
        mPlacedOnLeft.reserve(numberOfItems);

    for(size_t i = 0; i < numberOfItems; i++)
        mPlacedOnFloor.emplace_back(mModelCP.NewBoolVar());

    if(input.compactness)
    {
        for(size_t i = 0; i < numberOfItems; i++)
            mPlacedOnLeft.emplace_back(mModelCP.NewBoolVar());
    }

    mIntervalsX.reserve(numberOfItems);
    mIntervalsY.reserve(numberOfItems);
    mIntervalsZ.reserve(numberOfItems);

    for(size_t i = 0; i < numberOfItems; i++)
    {
        mIntervalsX.emplace_back(
            mModelCP.NewIntervalVar(mStartPositionsX[i], mLengths[i], mEndPositionsX[i]));
        mIntervalsY.emplace_back(
            mModelCP.NewIntervalVar(mStartPositionsY[i], mWidths[i], mEndPositionsY[i]));
        mIntervalsZ.emplace_back(
            mModelCP.NewIntervalVar(mStartPositionsZ[i], mHeights[i], mEndPositionsZ[i]));
    }

    mOrientation.reserve(numberOfItems);
    for(size_t i = 0; i < numberOfItems; i++)
    {
        const Cuboid &itemI = mItems[i];
        mOrientation.emplace_back();
        mOrientation[i].reserve(mItemOrientations.size());

        for(size_t o = 0; o < mItemOrientations.size(); ++o)
        {
            mOrientation[i].emplace_back(mModelCP.NewBoolVar());
        }

        if(!itemI.EnableHorizontalRotation)
        {
            // TODO: consider not creating the variable instead of fixing it to zero.
            mModelCP.FixVariable(mOrientation[i][RotationZ], false);
        }
    }

    mRelativeDirections.reserve(numberOfItems);
    mSupportXY.reserve(numberOfItems);

    if(input.compactness)
        mLeftYZ.reserve(numberOfItems);

    for(size_t i = 0; i < numberOfItems; i++)
    {
        mRelativeDirections.emplace_back();
        mRelativeDirections[i].reserve(numberOfItems);

        if(mEnableFragility || mEnableSupport)
        {
            mSupportXY.emplace_back();
            mSupportXY[i].reserve(numberOfItems);
        }

        if(input.compactness)
        {
            mLeftYZ.emplace_back();
            mLeftYZ[i].reserve(numberOfItems);
        }

        for(size_t j = 0; j < numberOfItems; ++j)
        {
            mRelativeDirections[i].emplace_back();
            mRelativeDirections.reserve(mDimensions.size());
            for(size_t d = 0; d < mDimensions.size(); ++d)
            {
                mRelativeDirections[i][j].emplace_back(mModelCP.NewBoolVar());
                mRelativeDirections[i][j].emplace_back(mModelCP.NewBoolVar());
            }

            if(mEnableFragility || mEnableSupport)
            {
                mSupportXY[i].emplace_back(mModelCP.NewBoolVar());
            }

            if(input.compactness)
                mLeftYZ[i].emplace_back(mModelCP.NewBoolVar());
        }
    }

    mOverlapAreasXY.reserve(numberOfItems);
    mItemsOverlapsXY.reserve(numberOfItems);

    if(input.compactness)
    {
        mItemsOverlapsYZ.reserve(numberOfItems);
        mOverlapAreasYZ.reserve(numberOfItems);
        mTopSum.reserve(numberOfItems);
        mTopBool.reserve(numberOfItems);

        for(int i = 0; i < numberOfItems; ++i)
        {
            mTopSum.emplace_back(mModelCP.NewIntVar({0, (int)numberOfItems}));
            mTopBool.emplace_back(mModelCP.NewBoolVar());
        }
    }

    for(size_t i = 0; i < numberOfItems - 1; i++)
    {
        const Cuboid &itemI = mItems[i];
        mItemsOverlapsXY.emplace_back();
        mItemsOverlapsXY.reserve(numberOfItems - i);

        if(input.compactness)
        {
            mItemsOverlapsYZ.emplace_back();
            mItemsOverlapsYZ.reserve(numberOfItems - 1);
        }

        if(mEnableSupport)
        {
            mOverlapAreasXY.emplace_back();
            mOverlapAreasXY.reserve(numberOfItems - i);
        }
        if(input.compactness)
        {
            mOverlapAreasYZ.emplace_back();
            mOverlapAreasYZ.reserve(numberOfItems - i);
        }
        for(size_t j = i + 1; j < numberOfItems; j++)
        {
            const Cuboid &itemJ = mItems[j];
            int           maxIntersection = std::max(itemI.Dx * itemI.Dy, itemJ.Dx * itemJ.Dy);
            int maxIntersection2 = std::max(std::max(itemI.Dz * itemI.Dx, itemI.Dz * itemI.Dy),
                                            std::max(itemJ.Dz * itemJ.Dx, itemJ.Dz * itemJ.Dy));

            mItemsOverlapsXY[i].emplace_back(mModelCP.NewBoolVar());

            if(input.compactness)
                mItemsOverlapsYZ[i].emplace_back(mModelCP.NewBoolVar());

            double maxXYArea =
                InstanceNS::instanciaG.vetDimVeiculo[0] * InstanceNS::instanciaG.vetDimVeiculo[1];

            if(mEnableSupport)
            {
                mOverlapAreasXY[i].emplace_back(mModelCP.NewIntVar({0, maxIntersection}));
            }

            double maxYZArea =
                InstanceNS::instanciaG.vetDimVeiculo[2] * InstanceNS::instanciaG.vetDimVeiculo[1];
            if(input.compactness)
                mOverlapAreasYZ[i].emplace_back(mModelCP.NewIntVar({0, maxIntersection2}));
        }
    }

    if(mEnableLifo && !mFixedSequence)
    {
        mCustomerPosition.reserve(mNumberCustomers);
        for(size_t i = 0; i < mNumberCustomers; ++i)
        {
            mCustomerPosition.emplace_back(
                mModelCP.NewIntVar({1, static_cast<int>(mNumberCustomers)}));
        }

        mSuccessionMatrix.reserve(mNumberCustomers);
        for(size_t i = 0; i < mNumberCustomers - 1; i++)
        {
            mSuccessionMatrix.emplace_back();
            mSuccessionMatrix.reserve(mNumberCustomers - i);
            for(size_t j = i + 1; j < mNumberCustomers; j++)
            {
                mSuccessionMatrix[i].emplace_back(mModelCP.NewBoolVar());
            }
        }
    }

    mMaxLength = mModelCP.NewIntVar({0, mContainer.Dx});

    if(input.compactness)
    {
        mMinX = mModelCP.NewIntVar({0, 0});
        mModelCP.AddEquality(mMinX, 0);
    }

    if(useValuesFromHeuristic)
    {
        std::printf("Ini load solution\n");
        for(int i = 0; i < numberOfItems; ++i)
        {
            mModelCP.AddEquality(mStartPositionsX[i], posX[i]);
            mModelCP.AddEquality(mStartPositionsY[i], posY[i]);
            mModelCP.AddEquality(mStartPositionsZ[i], posZ[i]);
            mModelCP.FixVariable(mOrientation[i][rot[i]], true);
        }

        std::printf("End load solution\n");
    }

    // addVarsToPropagateVars();
}

void ContainerLoadingCP::CreateTopItem()
{

    for(int i = 0; i < mItems.size(); ++i)
    {
        operations_research::sat::LinearExpr linExpr;

        for(int t = 0; t < mItems.size(); ++t)
        {
            if(i == t)
                continue;

            linExpr += mSupportXY[t][i];
        }
        // s_i^{sum}
        mModelCP.AddEquality(mTopSum[i], linExpr);
        // t_i
        mModelCP.AddGreaterOrEqual(mTopSum[i], 1).OnlyEnforceIf(mTopBool[i].Not());
        mModelCP.AddLessOrEqual(mTopSum[i], 0).OnlyEnforceIf(mTopBool[i]);
    }
}

std::tuple<ORIntVars1D, ORIntVars1D> ContainerLoadingCP::GetIntVars(DimensionType dimension) const
{
    switch(dimension)
    {
    case AxisX:
        return std::make_tuple(mStartPositionsX, mEndPositionsX);
    case AxisY:
        return std::make_tuple(mStartPositionsY, mEndPositionsY);
    case AxisZ:
        return std::make_tuple(mStartPositionsZ, mEndPositionsZ);
    default:
        throw std::runtime_error("DimensionType not implemented.");
    }
}

void ContainerLoadingCP::AddConstraints()
{
    //PRINT_THROW();

    CreateNoOverlap();

    CreateItemOrientations();

    if(input.fragility || input.support)
    {
        CreateXYIntersectionBool();
        CreateSupportItem();
    }

    if(input.fragility)
    {
        CreateFragility();
    }

    if(input.support)
    {
        CreateOnFloorConstraints();
        CreateXYIntersectionArea();
        CreateSupportArea();
    }

    // std::printf("support disable\n");

    if(input.lifo)
        CreateLifoSequence();

    // std::printf("lifo disable\n");

    // std::printf("axleWights disable\n");
    if(input.axleWights)
        CreateAxleWeights();

    // std::printf("balancedLoading disable\n");
    if(input.balancedLoading)
        CreateBalancedLoading();

    if(input.compactness)
    {
        // std::printf("Ini Compactness\n");

        if(input.useTopItem)
            CreateTopItem();

        CreateCompactnessItem();
        // std::printf("Ini CreateOnLeftConstraints\n");
        CreateOnLeftConstraints();
        CreateCompactnessArea();
        CreateYZIntersectionBool();
        CreateYZIntersectionArea();
        // std::printf("End Compactness\n");
    }
}

void ContainerLoadingCP::CreateAxleWeights()
{

    for(int i=0; i < mItems.size(); ++i)
    {
        mModelCP
            .AddEquality(mR[i],
                         semiTrailer.distanceCargoSpaceTrailerAxle * scale -
                             mStartPositionsX[i] * scale - mLengths[i] * (scale / 2))
            .WithName("R0");
    }

    for(int s=0; s < numStops; ++s)
    {

        operations_research::sat::LinearExpr sumMoments;
        int64_t                              sumForces = 0;
        // std::printf("Force: ");
        for(int i:vetOfStops[s])
        {
            int64_t itemF = mItems[i].Weight * (int64_t)GravityCmConst;

            sumMoments += itemF * mR[i];
            sumForces += itemF;
        }

               //  EQ: 10 Fk:
        int temp = scale * semiTrailer.massTrailer * GravityCmConst *
                   semiTrailer.distanceMassTrailerTrailerAxle;

               // std::printf("Constant: %d\n", temp);

               //     fK = (1.0 / (double)distanceKingpinTrailerAxle) *
               // (sumM + (double)massTrailer * GravityCm * distanceMassTrailerTrailerAxle);
        mModelCP
            .AddGreaterOrEqual(semiTrailer.distanceKingpinTrailerAxle * forceK[s],
                               sumMoments +
                                   (int64_t)scale * (int64_t)semiTrailer.massTrailer *
                                       (int64_t)GravityCmConst *
                                       (int64_t)semiTrailer.distanceMassTrailerTrailerAxle -
                                   scale)
            .WithName("EQ10_0");
        mModelCP
            .AddLessOrEqual(semiTrailer.distanceKingpinTrailerAxle * forceK[s],
                            sumMoments +
                                (int64_t)scale * (int64_t)semiTrailer.massTrailer *
                                    (int64_t)GravityCmConst *
                                    (int64_t)semiTrailer.distanceMassTrailerTrailerAxle +
                                scale)
            .WithName("EQ10_1");

               // EQ: 11

               //     fFA = (1.0 / (double)wheelBase) *
               // (fK * (double)distanceKingpinRearAxle +
               //  (double)massTractor * GravityCm * distanceMassTractorRearAxle);

        mModelCP
            .AddGreaterOrEqual(semiTrailer.wheelBase * forceFA[s],
                               semiTrailer.distanceKingpinRearAxle * forceK[s] +
                                   (int64_t)scale * (int64_t)semiTrailer.massTractor *
                                       (int64_t)GravityCmConst *
                                       (int64_t)semiTrailer.distanceMassTractorRearAxle -
                                   scale)
            .WithName("EQ12_0");
        mModelCP
            .AddLessOrEqual(semiTrailer.wheelBase * forceFA[s],
                            semiTrailer.distanceKingpinRearAxle * forceK[s] +
                                (int64_t)scale * (int64_t)semiTrailer.massTractor *
                                    (int64_t)GravityCmConst *
                                    (int64_t)semiTrailer.distanceMassTractorRearAxle +
                                scale)
            .WithName("EQ12_1");

               // EQ: 10
               //     fRA = fK + (double)massTractor * GravityCm - fFA;

        mModelCP.AddGreaterOrEqual(forceRA[s],
            forceK[s] + (int64_t)scale * (int64_t)semiTrailer.massTractor * (int64_t)GravityCmConst
                - forceFA[s] - scale);

        mModelCP.AddLessOrEqual(forceRA[s],
            forceK[s] + (int64_t)scale * (int64_t)semiTrailer.massTractor * (int64_t)GravityCmConst
                - forceFA[s] + scale);

               //     fTA = sumF + (double)massTrailer * GravityCm - fK;
        mModelCP.AddGreaterOrEqual(forceTA[s],
            (int64_t)scale * sumForces +
                (int64_t)scale * (int64_t)semiTrailer.massTrailer * (int64_t)GravityCmConst
                - forceK[s] - scale);

        mModelCP.AddLessOrEqual(forceTA[s],
            scale * sumForces +
                (int64_t)scale * (int64_t)semiTrailer.massTrailer * (int64_t)GravityCmConst
                - forceK[s] + scale);

        if(input.modelType == 0)
            break;
    }
}

void ContainerLoadingCP::CreateBalancedLoading()
{


    const int64_t w = (InstanceNS::instanciaG.vetDimVeiculo[1]) * scaleBalancedLoading;
    const int64_t wDiv2 = (InstanceNS::instanciaG.vetDimVeiculo[1] / 2.0) * scaleBalancedLoading;

    //Vector<operations_research::sat::LinearExpr> vetLinearExpr(numStops);

    for(int s=0; s < numStops; ++s)
    {
        operations_research::sat::LinearExpr exp0;
        int64_t totalMass = 0;

        //if(s == (numStops-1) && vetOfStops[s].size() == 1)
        //    break;

        for(int i:vetOfStops[s])
        {
            totalMass += mItems[i].Weight;

            auto tempLeftf0 = mModelCP.NewIntVar({0, 100 * w});
            mModelCP.AddMaxEquality(
                tempLeftf0, {wDiv2 - mStartPositionsY[i] * scaleBalancedLoading, 0});

            auto tempLeftf1 = mModelCP.NewIntVar({0, 100 * w});
            mModelCP.AddMaxEquality(tempLeftf1,
                                    {wDiv2 - (mStartPositionsY[i] * scaleBalancedLoading +
                                              mWidths[i] * scaleBalancedLoading),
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
                resLeft, m * leftDiff, mWidths[i] * scaleBalancedLoading);
            exp0 += resLeft;

        }

        // Limit rounded down: the checker (Bin::computeLoadingBalancing) uses the exact
        // balancedLoadingD * totalMass; ceil let loadings over the limit pass (S20_288T truck 5).
        int64_t limit = (int64_t)std::floor(input.balancedLoadingD * (double)totalMass *
                                            (double)scaleBalancedLoading2);

        //std::printf("sumDemand stop(%d): %d; limit: %d\n", s, (int)totalMass,
        //            (int)std::ceil(input.balancedLoadingD * totalMass));


        // Each resLeft is rounded down (AddDivisionEquality), less than 1 unit per item: the
        // exact left sum is < exp0 + |items| (same margin as ContainerLoadingCP_MultDrop). The
        // right sum (total - exp0) is already an upper bound of the exact one.
        mModelCP.AddLessOrEqual(exp0 + (int64_t)vetOfStops[s].size(), limit);

        mModelCP.AddEquality(sumLeftBalancedLoading[s], exp0);
        mModelCP.AddEquality(sumRightBalancedLoading[s],
                             totalMass * scaleBalancedLoading2 - sumLeftBalancedLoading[s]);

        mModelCP.AddLessOrEqual(sumRightBalancedLoading[s], limit);

        if(input.modelType == 0)
            break;

    }

    //std::printf("\n\n");

    /*
    mModelCP.AddLessOrEqual(
        exp1,
        (int64_t)(std::ceil(input.balancedLoadingD * totalMass)*scaleBalancedLoading2));
    */

    //mModelCP.AddEquality(sumLeftBalancedLoading, exp0);
    //mModelCP.AddEquality(
    //    sumRightBalancedLoading, totalMass * scaleBalancedLoading2 - sumLeftBalancedLoading);
}

/// Relative directions of items. Necessary for non overlapping items.
void ContainerLoadingCP::CreateNoOverlap()
{
    size_t numberOfItems = mItems.size();

    for(size_t i = 0; i < numberOfItems; ++i)
    {
        for(size_t j = 0; j < numberOfItems; ++j)
        {
            if(i == j)
            {
                continue;
            }

            for(size_t d = 0; d < mDimensions.size(); ++d)
            {
                const Dimension &dimension = mDimensions[d];
                const auto [startPosition, endPosition] = GetIntVars(dimension.Type);

                mModelCP.AddLessOrEqual(endPosition[j], startPosition[i])
                    .OnlyEnforceIf(mRelativeDirections[i][j][dimension.FirstDirection]);
                mModelCP.AddLessThan(startPosition[i], endPosition[j])
                    .OnlyEnforceIf(mRelativeDirections[i][j][dimension.FirstDirection].Not());

                mModelCP.AddLessOrEqual(endPosition[i], startPosition[j])
                    .OnlyEnforceIf(mRelativeDirections[i][j][dimension.SecondDirection]);
                mModelCP.AddLessThan(startPosition[j], endPosition[i])
                    .OnlyEnforceIf(mRelativeDirections[i][j][dimension.SecondDirection].Not());

                mModelCP.AddEquality(mRelativeDirections[i][j][dimension.FirstDirection],
                                     mRelativeDirections[j][i][dimension.SecondDirection]);
            }

            // No overlap constraints
            mModelCP.AddAtLeastOne(mRelativeDirections[i][j]);
        }
    }

    /*
    for (size_t i = 0; i < numberOfItems; ++i)
    {
        for (size_t j = i+1; j < numberOfItems; ++j)
        {
            std::vector<BoolVar> dirs;

            for (size_t d = 0; d < mDimensions.size(); ++d)
            {
                const Dimension& dimension = mDimensions[d];
                const auto [startPosition, endPosition] = GetIntVars(dimension.Type);

                mModelCP.AddLessOrEqual(endPosition[j], startPosition[i])
                    .OnlyEnforceIf(mRelativeDirections[i][j][dimension.FirstDirection]);

                mModelCP.AddLessOrEqual(endPosition[i], startPosition[j])
                    .OnlyEnforceIf(mRelativeDirections[i][j][dimension.SecondDirection]);

                dirs.push_back(mRelativeDirections[i][j][dimension.FirstDirection]);
                dirs.push_back(mRelativeDirections[i][j][dimension.SecondDirection]);

                mModelCP.AddEquality(
                    mRelativeDirections[i][j][dimension.FirstDirection],
                    mRelativeDirections[j][i][dimension.SecondDirection]);
            }

            mModelCP.AddBoolOr(dirs);
        }
    }
    */
}

/// Set dimensions of items based on orientation
void ContainerLoadingCP::CreateItemOrientations()
{
    size_t numberOfItems = mItems.size();
    for(size_t i = 0; i < numberOfItems; ++i)
    {
        const Cuboid &item = mItems[i];
        for(size_t o = 0; o < mItemOrientations.size(); ++o)
        {
            // Dimensions of item depending on orientation
            auto [itemLength, itemWidth, itemHeight] =
                item.DetermineDimensions(mItemOrientations[o]);

            mModelCP.AddEquality(mLengths[i], itemLength).OnlyEnforceIf(mOrientation[i][o]);
            mModelCP.AddEquality(mWidths[i], itemWidth).OnlyEnforceIf(mOrientation[i][o]);
            mModelCP.AddEquality(mHeights[i], itemHeight).OnlyEnforceIf(mOrientation[i][o]);
        }

        mModelCP.AddExactlyOne(mOrientation[i]);
    }
}

/// Fragility of items
void ContainerLoadingCP::CreateFragility()
{
    size_t numberOfItems = mItems.size();

    // Variant 2 - fragile items can be stacked on fragile items.
    // Fragile items can be stacked onto other fragile or non-fragile items, whereas
    // non-fragile items must not touch fragile items from above.
    for(size_t i = 0; i < numberOfItems; ++i)
    {
        for(size_t j = 0; j < numberOfItems; ++j)
        {
            if(mItems[j].Fragility == Fragility::Fragile && mItems[i].Fragility == Fragility::None)
            {
                if(i != j)
                {
                    // Item j cannot support item i, if j is fragile and i non fragile.
                    mModelCP.FixVariable(mSupportXY[i][j], false);
                }
            }
        }
    }
}

/// Determines supported area of items
void ContainerLoadingCP::CreateSupportArea()
{
    for(size_t i = 0; i < mItems.size(); ++i)
    {
        ORLinExpr supportedAreaExpr;
        int       areaI = mItems[i].Dy * mItems[i].Dx;
        for(size_t j = 0; j < mItems.size(); ++j)
        {
            if(i == j)
            {
                continue;
            }

            if(!mEnableFragility || mItems[j].Fragility == Fragility::None ||
               (mItems[j].Fragility == Fragility::Fragile &&
                mItems[i].Fragility == Fragility::Fragile))
            {
                int                              areaJ = mItems[j].Dy * mItems[j].Dx;
                int                              minArea = std::min(areaI, areaJ);
                operations_research::sat::IntVar usableArea = mModelCP.NewIntVar({0, minArea});
                if(i < j)
                {
                    auto position = j - i - 1;
                    mModelCP.AddMultiplicationEquality(
                        usableArea, {mOverlapAreasXY[i][position], mSupportXY[i][j]});
                }
                else
                {
                    auto position = i - j - 1;
                    mModelCP.AddMultiplicationEquality(
                        usableArea, {mOverlapAreasXY[j][position], mSupportXY[i][j]});
                }

                mModelCP.AddEquality(usableArea, 0).OnlyEnforceIf(mSupportXY[i][j].Not());
                supportedAreaExpr += usableArea;
            }
        }

        operations_research::sat::IntVar supportedArea = mModelCP.NewIntVar({0, areaI});
        mModelCP.AddEquality(supportedArea, supportedAreaExpr)
            .OnlyEnforceIf(mPlacedOnFloor[i].Not());

        mModelCP
            .AddGreaterOrEqual(
                supportedArea, (int)(std::ceil(mSupportArea * mItems[i].Dx * mItems[i].Dy)))
            .OnlyEnforceIf(mPlacedOnFloor[i].Not());
    }
}

/// Set bool variable, if items i and j intersect in XY
void ContainerLoadingCP::CreateXYIntersectionBool()
{
    size_t numberOfItems = mItems.size();

    for(size_t i = 0; i < numberOfItems - 1; ++i)
    {
        for(size_t j = i + 1; j < numberOfItems; ++j)
        {
            auto positionJ = j - i - 1;

            mModelCP.AddAtLeastOne({mItemsOverlapsXY[i][positionJ],
                                    mRelativeDirections[i][j][LeftY],
                                    mRelativeDirections[i][j][RightY],
                                    mRelativeDirections[i][j][BehindX],
                                    mRelativeDirections[i][j][InFrontX]});

            mModelCP.AddImplication(
                mRelativeDirections[i][j][LeftY], mItemsOverlapsXY[i][positionJ].Not());
            mModelCP.AddImplication(
                mRelativeDirections[i][j][RightY], mItemsOverlapsXY[i][positionJ].Not());
            mModelCP.AddImplication(
                mRelativeDirections[i][j][BehindX], mItemsOverlapsXY[i][positionJ].Not());
            mModelCP.AddImplication(
                mRelativeDirections[i][j][InFrontX], mItemsOverlapsXY[i][positionJ].Not());
        }
    }
}

/// Determine intersection area of all items
void ContainerLoadingCP::CreateXYIntersectionArea()
{
    size_t numberOfItems = mItems.size();

    for(size_t i = 0; i < numberOfItems - 1; ++i)
    {
        for(size_t j = i + 1; j < numberOfItems; ++j)
        {
            if(mItems[i].Dz + mItems[j].Dz <= mContainer.Dz)
            {
                // Variant 2
                auto positionJ = j - i - 1;

                // Overlap in x
                operations_research::sat::IntVar diffXij = mModelCP.NewIntVar({0, mContainer.Dx});
                mModelCP
                    .AddEquality(diffXij,
                                 ORLinExpr::LinearExpr::WeightedSum(
                                     {mEndPositionsX[i], mStartPositionsX[j]}, {1, -1}))
                    .OnlyEnforceIf({mItemsOverlapsXY[i][positionJ]});

                operations_research::sat::IntVar diffXji = mModelCP.NewIntVar({0, mContainer.Dx});
                mModelCP
                    .AddEquality(diffXji,
                                 ORLinExpr::LinearExpr::WeightedSum(
                                     {mEndPositionsX[j], mStartPositionsX[i]}, {1, -1}))
                    .OnlyEnforceIf({mItemsOverlapsXY[i][positionJ]});

                operations_research::sat::IntVar xOverlap = mModelCP.NewIntVar({0, mContainer.Dx});
                mModelCP.AddMinEquality(xOverlap, {diffXij, diffXji, mLengths[i], mLengths[j]});
                mModelCP.AddEquality(xOverlap, 0)
                    .OnlyEnforceIf(mItemsOverlapsXY[i][positionJ].Not());

                // Overlap in y
                operations_research::sat::IntVar diffYij = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP
                    .AddEquality(diffYij,
                                 ORLinExpr::LinearExpr::WeightedSum(
                                     {mEndPositionsY[i], mStartPositionsY[j]}, {1, -1}))
                    .OnlyEnforceIf({mItemsOverlapsXY[i][positionJ]});

                operations_research::sat::IntVar diffYji = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP
                    .AddEquality(diffYji,
                                 ORLinExpr::LinearExpr::WeightedSum(
                                     {mEndPositionsY[j], mStartPositionsY[i]}, {1, -1}))
                    .OnlyEnforceIf({mItemsOverlapsXY[i][positionJ]});

                operations_research::sat::IntVar yOverlap = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP.AddMinEquality(yOverlap, {diffYij, diffYji, mWidths[i], mWidths[j]});
                mModelCP.AddEquality(yOverlap, 0)
                    .OnlyEnforceIf(mItemsOverlapsXY[i][positionJ].Not());

                // Area
                mModelCP.AddMultiplicationEquality(
                    mOverlapAreasXY[i][positionJ], {xOverlap, yOverlap});
            }
        }
    }
}

/// Set bool variable, if item j supports item i -> adjacent in Z AND items intersect in
/// XY
void ContainerLoadingCP::CreateSupportItem()
{
    for(size_t i = 0; i < mItems.size(); ++i)
    {
        mModelCP.FixVariable(mSupportXY[i][i], false);
        for(size_t j = 0; j < mItems.size(); ++j)
        {
            if(i == j)
            {
                continue;
            }

            BoolVar isVerticallyAdjacent = mModelCP.NewBoolVar();
            mModelCP.AddEquality(mEndPositionsZ[j], mStartPositionsZ[i])
                .OnlyEnforceIf(isVerticallyAdjacent);
            mModelCP.AddNotEqual(mEndPositionsZ[j], mStartPositionsZ[i])
                .OnlyEnforceIf(isVerticallyAdjacent.Not());

            mModelCP.AddImplication(isVerticallyAdjacent.Not(), mSupportXY[i][j].Not());

            if(i < j)
            {
                auto position = j - i - 1;

                mModelCP.AddAtLeastOne({mSupportXY[i][j],
                                        isVerticallyAdjacent.Not(),
                                        mItemsOverlapsXY[i][position].Not()});
                mModelCP.AddImplication(
                    mItemsOverlapsXY[i][position].Not(), mSupportXY[i][j].Not());
            }
            else
            {
                auto position = i - j - 1;

                mModelCP.AddAtLeastOne({mSupportXY[i][j],
                                        isVerticallyAdjacent.Not(),
                                        mItemsOverlapsXY[j][position].Not()});
                mModelCP.AddImplication(
                    mItemsOverlapsXY[j][position].Not(), mSupportXY[i][j].Not());
            }
        }
    }
}

/// LIFO unloading with given customer sequence
void ContainerLoadingCP::CreateLifoSequence()
{
    // std::printf("pos 3: %d\n", mItems[3].pos);
    // std::printf("pos 4: %d\n\n", mItems[4].pos);

    size_t numberOfItems = mItems.size();

    for(size_t i = 0; i < numberOfItems; ++i)
    {
        for(size_t j = 0; j < numberOfItems; ++j)
        {
            // <
            if(mItems[i].pos < mItems[j].pos)
            {
                // i is delevered first

                operations_research::sat::LinearExpr linExp;

                if(input.mlifo && !input.removeFromShortSide)
                {
                    BoolVar belowAndNotSupport = mModelCP.NewBoolVar();
                    // mModelCP.AddMultiplicationEquality(belowAndNotSupport,
                    //          {mSupportXY[j][i].Not(), mRelativeDirections[i][j][BelowZ]});
                    mModelCP.AddEquality(belowAndNotSupport, mRelativeDirections[i][j][BelowZ])
                        .OnlyEnforceIf(mSupportXY[j][i].Not());
                    mModelCP.AddEquality(belowAndNotSupport, 0).OnlyEnforceIf(mSupportXY[j][i]);

                    mModelCP
                        .AddAtLeastOne({mRelativeDirections[i][j][RightY],
                                        mRelativeDirections[i][j][AboveZ],
                                        belowAndNotSupport})
                        .OnlyEnforceIf({mRelativeDirections[i][j][InFrontX].Not(),
                                        mRelativeDirections[i][j][BehindX].Not()});
                }
                else if(!input.mlifo && input.removeFromShortSide)
                {
                    // InFrontX, AboveZ
                    mModelCP
                        .AddAtLeastOne({mRelativeDirections[i][j][InFrontX],
                                        mRelativeDirections[i][j][AboveZ]})
                        .OnlyEnforceIf({mRelativeDirections[i][j][LeftY].Not(),
                                        mRelativeDirections[i][j][RightY].Not()});
                }
                else if(!input.mlifo && !input.removeFromShortSide)
                {
                    mModelCP
                        .AddAtLeastOne({mRelativeDirections[i][j][RightY],
                                        mRelativeDirections[i][j][AboveZ]})
                        .OnlyEnforceIf({mRelativeDirections[i][j][InFrontX].Not(),
                                        mRelativeDirections[i][j][BehindX].Not()});
                }
                else if(input.mlifo && input.removeFromShortSide)
                {
                    mModelCP
                        .AddAtLeastOne({mRelativeDirections[i][j][BehindX],
                                        mRelativeDirections[i][j][AboveZ],
                                        mSupportXY[j][i].Not()})
                        .OnlyEnforceIf({mRelativeDirections[i][j][LeftY].Not(),
                                        mRelativeDirections[i][j][RightY].Not()});
                }
                else
                {
                    std::printf("ERROR in LIFO or removeFromShortSide parameters!\n");
                    PRINT_THROW();
                }
            }
        }
    }

    // std::printf("\n\n");
}

/// LIFO unloading without given customer sequence
void ContainerLoadingCP::CreateLifoNoSequence()
{
    for(size_t i = 0; i < mItems.size(); ++i)
    {
        auto customerI = mItems[i].GroupId;
        for(size_t j = 0; j < mItems.size(); ++j)
        {
            auto customerJ = mItems[j].GroupId;

            if(i != j && customerI != customerJ)
            {
                // Item i must be placed behind or below item j if
                // - item i is unloaded after item j (customer i succeeds customer j) and
                // - item i is not placed left or right of item j -> in way to rear end of
                // container.

                if(customerI < customerJ)
                {
                    auto position = customerJ - customerI - 1;
                    mModelCP
                        .AddAtLeastOne(
                            {mRelativeDirections[i][j][BehindX], mRelativeDirections[i][j][BelowZ]})
                        .OnlyEnforceIf({mRelativeDirections[i][j][LeftY].Not(),
                                        mRelativeDirections[i][j][RightY].Not(),
                                        mSuccessionMatrix[customerI][position]});
                }
                else
                {
                    auto position = customerI - customerJ - 1;
                    mModelCP
                        .AddAtLeastOne(
                            {mRelativeDirections[i][j][BehindX], mRelativeDirections[i][j][BelowZ]})
                        .OnlyEnforceIf({mRelativeDirections[i][j][LeftY].Not(),
                                        mRelativeDirections[i][j][RightY].Not(),
                                        mSuccessionMatrix[customerJ][position].Not()});
                }
            }
        }
    }
}

/// Positioning of customers in route if customer sequence is not given; needed for LIFO
void ContainerLoadingCP::CreatePositioningConstraints()
{
    mModelCP.AddAllDifferent(mCustomerPosition);

    for(size_t i = 0; i < mNumberCustomers - 1; i++)
    {
        for(size_t j = i + 1; j < mNumberCustomers; j++)
        {
            auto positionInVector = j - i - 1;

            // If customer i is visited after customer j => position of i is greater than
            // position of j Sequence of customers in ascending order
            mModelCP.AddGreaterThan(mCustomerPosition[i], mCustomerPosition[j])
                .OnlyEnforceIf(mSuccessionMatrix[i][positionInVector]);
            mModelCP.AddLessThan(mCustomerPosition[i], mCustomerPosition[j])
                .OnlyEnforceIf(mSuccessionMatrix[i][positionInVector].Not());
        }
    }
}

/// Determine which items are placed on the floor
void ContainerLoadingCP::CreateOnFloorConstraints()
{
    for(size_t i = 0; i < mItems.size(); ++i)
    {
        mModelCP.AddEquality(mStartPositionsZ[i], 0).OnlyEnforceIf(mPlacedOnFloor[i]);
        mModelCP.AddGreaterThan(mStartPositionsZ[i], 0).OnlyEnforceIf(mPlacedOnFloor[i].Not());
    }
}

void ContainerLoadingCP::AddObjective()
{
    mModelCP.AddMaxEquality(mMaxLength, mEndPositionsX);

    mModelCP.Minimize(mMaxLength);
}

void ContainerLoadingCP::CreateCompactnessItem()
{
    mModelCP.AddMinEquality(mMinX, mStartPositionsX);

    for(size_t i = 0; i < mItems.size(); ++i)
    {
        mModelCP.FixVariable(mLeftYZ[i][i], false);

        for(size_t j = 0; j < mItems.size(); ++j)
        {
            if(i == j)
            {
                continue;
            }

            BoolVar dNonNeg = mModelCP.NewBoolVar();
            BoolVar dWithinTol = mModelCP.NewBoolVar();
            BoolVar isAdjacent = mModelCP.NewBoolVar();

            // dNonNeg = true   => StartX[i] - EndX[j] >= 0
            mModelCP.AddGreaterOrEqual(mStartPositionsX[i] - mEndPositionsX[j], 0)
                .OnlyEnforceIf(dNonNeg);

            // dNonNeg = false  => StartX[i] - EndX[j] <  0
            mModelCP.AddLessThan(mStartPositionsX[i] - mEndPositionsX[j], 0)
                .OnlyEnforceIf(dNonNeg.Not());

            // dWithinTol = true   => StartX[i] - EndX[j] <= DifDistColision
            mModelCP.AddLessOrEqual(mStartPositionsX[i] - mEndPositionsX[j], DifDistColision)
                .OnlyEnforceIf(dWithinTol);

            // dWithinTol = false  => StartX[i] - EndX[j] >  DifDistColision
            mModelCP.AddGreaterThan(mStartPositionsX[i] - mEndPositionsX[j], DifDistColision)
                .OnlyEnforceIf(dWithinTol.Not());

            // isAdjacent <==> (dNonNeg AND dWithinTol)
            mModelCP.AddEquality(isAdjacent, 1).OnlyEnforceIf({dNonNeg, dWithinTol});
            mModelCP.AddImplication(isAdjacent, dNonNeg);
            mModelCP.AddImplication(isAdjacent, dWithinTol);

            // Retrieve the correct YZ overlap boolean using your upper-triangular indexing
            BoolVar overlapsYZ =
                (i < j) ? mItemsOverlapsYZ[i][j - i - 1] : mItemsOverlapsYZ[j][i - j - 1];

            // mLeftYZ[i][j] should be TRUE if AND ONLY IF they are adjacent in X AND overlap in YZ

            // 1. If mLeftYZ[i][j] is true, it implies BOTH conditions are met
            mModelCP.AddImplication(mLeftYZ[i][j], isAdjacent);
            mModelCP.AddImplication(mLeftYZ[i][j], overlapsYZ);

            // 2. If BOTH conditions are met, mLeftYZ[i][j] MUST be true
            mModelCP.AddEquality(mLeftYZ[i][j], 1).OnlyEnforceIf({isAdjacent, overlapsYZ});

            // 3. If either condition is false, mLeftYZ[i][j] is false
            mModelCP.AddImplication(isAdjacent.Not(), mLeftYZ[i][j].Not());
            mModelCP.AddImplication(overlapsYZ.Not(), mLeftYZ[i][j].Not());
        }
    }
}

// Check it
void ContainerLoadingCP::CreateCompactnessArea()
{
    for(int s=0; s < numStops; ++s)
    {
        for(size_t i:vetOfStops[s])
        {
            ORLinExpr supportedAreaExpr;
            // int       areaI = mItems[i].Dy * mItems[i].Dx;
            // int minAreaI = mItems[i].Dz * std::min(mItems[i].Dx, mItems[i].Dy);
            int maxAreaI = mItems[i].Dz * std::max(mItems[i].Dx, mItems[i].Dy);

                   // operations_research::sat::IntVar areaI = mModelCP.NewIntVar({minAreaI, maxAreaI});
                   // mModelCP.AddMultiplicationEquality(areaI, {mHeights[i], mLengths[i]});

            for(size_t j:vetOfStops[s])
            {
                if(i == j)
                {
                    continue;
                }

                       // if(!mEnableFragility || mItems[j].Fragility == Fragility::None ||
                       //    (mItems[j].Fragility == Fragility::Fragile &&
                       //     mItems[i].Fragility == Fragility::Fragile))
                {
                    // int minAreaJ = mItems[j].Dz * std::min(mItems[j].Dx, mItems[j].Dy);
                    int maxAreaJ = mItems[j].Dz * std::max(mItems[j].Dx, mItems[j].Dy);

                           // mModelCP.AddMultiplicationEquality(areaJ, {mHeights[j], mLengths[j]});

                    operations_research::sat::IntVar usableArea =
                        mModelCP.NewIntVar({0, std::max(maxAreaI, maxAreaJ)});
                    int position;
                    if(i < j)
                    {
                        position = j - i - 1;
                        // mModelCP.AddMultiplicationEquality(
                        //     usableArea, {mOverlapAreasYZ[i][position], mLeftYZ[i][j]});
                        mModelCP.AddEquality(usableArea, mOverlapAreasYZ[i][position])
                            .OnlyEnforceIf(mLeftYZ[i][j]);
                    }
                    else
                    {
                        position = i - j - 1;
                        mModelCP.AddEquality(usableArea, mOverlapAreasYZ[j][position])
                            .OnlyEnforceIf(mLeftYZ[i][j]);
                    }

                           // mModelCP.AddEquality(usableArea, mOverlapAreasYZ[i][position]).
                           //     OnlyEnforceIf(mLeftYZ[i][j]);

                    mModelCP.AddEquality(usableArea, 0).OnlyEnforceIf(mLeftYZ[i][j].Not());
                    supportedAreaExpr += usableArea;
                }
            }

                   // operations_research::sat::IntVar supportedArea = mModelCP.NewIntVar({0, maxAreaI});
                   // mModelCP.AddEquality(supportedArea, supportedAreaExpr)
                   //     .OnlyEnforceIf(mPlacedOnLeft[i].Not());

            //mModelCP.AddEquality(sumAreaCompactness[i], supportedAreaExpr);

            /*
            if(rot[i] == 0)
                std::printf("i(%d): %d\n", (int)i, (int)(msupportAreaLeft * mItems[i].Dy *
            mItems[i].Dz)); else std::printf("i(%d): %d\n", (int)i, (int)(msupportAreaLeft *
            mItems[i].Dx * mItems[i].Dz));
            */

            if(!input.useTopItem)
            {
                mModelCP
                    .AddGreaterOrEqual(
                        supportedAreaExpr,
                        static_cast<int64_t>(std::ceil(msupportAreaLeft * mItems[i].Dy * mItems[i].Dz)))
                    .OnlyEnforceIf({mPlacedOnLeft[i].Not(), mOrientation[i][NoRotation]});
                // mTopBool[i].Not()});

                mModelCP
                    .AddGreaterOrEqual(
                        supportedAreaExpr,
                        static_cast<int64_t>(std::ceil(msupportAreaLeft * mItems[i].Dx * mItems[i].Dz)))
                    .OnlyEnforceIf({mPlacedOnLeft[i].Not(), mOrientation[i][RotationZ]});
                // mTopBool[i].Not()});

            }
            else
            {
                mModelCP
                    .AddGreaterOrEqual(
                        supportedAreaExpr,
                        static_cast<int64_t>(std::ceil(msupportAreaLeft * mItems[i].Dy * mItems[i].Dz)))
                    .OnlyEnforceIf({mPlacedOnLeft[i].Not(), mOrientation[i][NoRotation],
                                    mTopBool[i].Not()});

                mModelCP
                    .AddGreaterOrEqual(
                        supportedAreaExpr,
                        static_cast<int64_t>(std::ceil(msupportAreaLeft * mItems[i].Dx * mItems[i].Dz)))
                    .OnlyEnforceIf({mPlacedOnLeft[i].Not(), mOrientation[i][RotationZ],
                                    mTopBool[i].Not()});
            }
        }

        if(input.modelType == 0)
            break;
    }

    // std::printf("\n");
    // std::printf("Compactness disabled\n");
}

void ContainerLoadingCP::CreateYZIntersectionBool()
{

    size_t numberOfItems = mItems.size();

    for(size_t i = 0; i < numberOfItems - 1; ++i)
    {
        for(size_t j = i + 1; j < numberOfItems; ++j)
        {
            auto positionJ = j - i - 1;

            mModelCP.AddAtLeastOne({mItemsOverlapsYZ[i][positionJ],
                                    mRelativeDirections[i][j][LeftY],
                                    mRelativeDirections[i][j][RightY],
                                    mRelativeDirections[i][j][BelowZ],
                                    mRelativeDirections[i][j][AboveZ]});

            mModelCP.AddImplication(
                mRelativeDirections[i][j][LeftY], mItemsOverlapsYZ[i][positionJ].Not());
            mModelCP.AddImplication(
                mRelativeDirections[i][j][RightY], mItemsOverlapsYZ[i][positionJ].Not());

            mModelCP.AddImplication(
                mRelativeDirections[i][j][BelowZ], mItemsOverlapsYZ[i][positionJ].Not());
            mModelCP.AddImplication(
                mRelativeDirections[i][j][AboveZ], mItemsOverlapsYZ[i][positionJ].Not());
        }
    }
}

void ContainerLoadingCP::CreateYZIntersectionArea()
{

    size_t numberOfItems = mItems.size();

    for(size_t i = 0; i < numberOfItems - 1; ++i)
    {
        for(size_t j = i + 1; j < numberOfItems; ++j)
        {
            // if(mItems[i].Dz + mItems[j].Dz <= mContainer.Dz)
            {
                // Variant 2
                auto positionJ = j - i - 1;

                // Overlap in x
                operations_research::sat::IntVar diffZij = mModelCP.NewIntVar({0, mContainer.Dz});
                mModelCP
                    .AddEquality(diffZij,
                                 ORLinExpr::LinearExpr::WeightedSum(
                                     {mEndPositionsZ[i], mStartPositionsZ[j]}, {1, -1}))
                    .OnlyEnforceIf({mItemsOverlapsYZ[i][positionJ]});

                operations_research::sat::IntVar diffZji = mModelCP.NewIntVar({0, mContainer.Dz});
                mModelCP
                    .AddEquality(diffZji,
                                 ORLinExpr::LinearExpr::WeightedSum(
                                     {mEndPositionsZ[j], mStartPositionsZ[i]}, {1, -1}))
                    .OnlyEnforceIf({mItemsOverlapsYZ[i][positionJ]});

                operations_research::sat::IntVar zOverlap = mModelCP.NewIntVar({0, mContainer.Dz});
                mModelCP.AddMinEquality(zOverlap, {diffZij, diffZji, mHeights[i], mHeights[j]});
                mModelCP.AddEquality(zOverlap, 0)
                    .OnlyEnforceIf(mItemsOverlapsYZ[i][positionJ].Not());

                // Overlap in y
                operations_research::sat::IntVar diffYij = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP
                    .AddEquality(diffYij,
                                 ORLinExpr::LinearExpr::WeightedSum(
                                     {mEndPositionsY[i], mStartPositionsY[j]}, {1, -1}))
                    .OnlyEnforceIf({mItemsOverlapsYZ[i][positionJ]});

                operations_research::sat::IntVar diffYji = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP
                    .AddEquality(diffYji,
                                 ORLinExpr::LinearExpr::WeightedSum(
                                     {mEndPositionsY[j], mStartPositionsY[i]}, {1, -1}))
                    .OnlyEnforceIf({mItemsOverlapsYZ[i][positionJ]});

                operations_research::sat::IntVar yOverlap = mModelCP.NewIntVar({0, mContainer.Dy});
                mModelCP.AddMinEquality(yOverlap, {diffYij, diffYji, mWidths[i], mWidths[j]});
                mModelCP.AddEquality(yOverlap, 0)
                    .OnlyEnforceIf(mItemsOverlapsYZ[i][positionJ].Not());

                // Area
                mModelCP.AddMultiplicationEquality(
                    mOverlapAreasYZ[i][positionJ], {zOverlap, yOverlap});

                mModelCP.AddEquality(diffZij, 0)
                    .OnlyEnforceIf(mItemsOverlapsYZ[i][positionJ].Not());

                mModelCP.AddEquality(diffZji, 0)
                    .OnlyEnforceIf(mItemsOverlapsYZ[i][positionJ].Not());

                mModelCP.AddEquality(diffYij, 0)
                    .OnlyEnforceIf(mItemsOverlapsYZ[i][positionJ].Not());

                mModelCP.AddEquality(diffYji, 0)
                    .OnlyEnforceIf(mItemsOverlapsYZ[i][positionJ].Not());
            }
        }
    }
}

void ContainerLoadingCP::CreateOnLeftConstraints()
{

    for(size_t i = 0; i < mItems.size(); ++i)
    {
        mModelCP.AddEquality(mStartPositionsX[i], 0).OnlyEnforceIf(mPlacedOnLeft[i]);
        mModelCP.AddGreaterThan(mStartPositionsX[i], 0).OnlyEnforceIf(mPlacedOnLeft[i].Not());
    }
}

} // namespace Algorithms
} // namespace ContainerLoading

/*
 *
 * TODO
 *
 */
