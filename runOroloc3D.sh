#!/usr/bin/env bash

if [ -z "$1" ]; then
    echo "Error: No argument provided!"
    echo "Usage: $0 <folder>"
    exit 1
fi

mkdir -p $1/CSV $1/Plot
cp -r build2 $1
EXEC=$1/build2/2L_SDVRP_MILP_Main/2L_SDVRP_MILP_Main
#echo $EXECC
# Every truck runs the CP models 0, 1, 2 (TesteOroloc3D.cpp: RunIrace = false, RunCpModels =
# true, RunMilp = false, RunBrkga = false). The program writes:
#   $1/oroloc3D.csv: first line "Date: <yyyy-mm-dd hh:mm:ss>" (when the file is created), then
#       the header "Inst; Seed; TruckId; NumberOfItems; M0_Status; M0_Time; M1_...; M2_..." (plus
#       the objective columns of model 2, where the items move) and one line per truck;
#   $1/orolocInfeasible.csv: the trucks with an infeasible model;
#   $1/CSV/<inst>_model<k>.csv: "item_id; truck_id; unload; px; py; pz; dx; dy; dz; stop", one row
#       per item (stop 0: the same loading at every stop); model 2 writes one block per stop;
#   $1/Plot/Model<k>/<inst>.txt: the loading in the Oroloc3D format.

#CONFIG="--compactness 0.8 --axleWeights 0.37 --support 0.12 --lifo 0.53 --itemsNotPacked 0.62 --loadBalancing 0.92 --gaDiscard 0.15 --gaElite 0.18 --gaIslands 4 --gaMigrInterval 72 --gaMigtRate 0.02 --gaInherit 0.72"

#CONFIG="--compactness 0.02 --axleWeights 0.23 --support 0.57 --lifo 0.02 --itemsNotPacked 1.31 --loadBalancing 0.02 --gaDiscard 0.12 --gaElite 0.2 --gaIslands 1"

#CONFIG="--compactness 0.06 --axleWeights 1.19 --support 7.6 --lifo 2.4 --itemsNotPacked 100.0 --loadBalancing 0.6 --gaDiscard 0.3 --gaElite 0.26 --gaIslands 4 --gaMigrInterval 38 --gaMigtRate 0.02 --gaInherit 0.69 --gaSoftGroup 1.52"

CONFIG="--compactness 0.1 --axleWeights 0.29 --support 4.63 --lifo 7.58 --itemsNotPacked 100.0 --loadBalancing 0.06 --gaDiscard 0.17 --gaElite 0.28 --gaIslands 8 --gaMigrInterval 36 --gaMigtRate 0.01 --gaInherit 0.68 --gaSoftGroup 1.59"

./$EXEC -i TransforData/InstancesV2/S10_240T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S10_240T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
./$EXEC -i TransforData/InstancesV2/S20_288T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S20_288T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
./$EXEC -i TransforData/InstancesV2/S30_288T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S30_288T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
./$EXEC -i TransforData/InstancesV2/S40_336T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S40_336T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
./$EXEC -i TransforData/InstancesV2/S50_360T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S50_360T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
./$EXEC -i TransforData/InstancesV2/S60_360T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S60_360T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
./$EXEC -i TransforData/InstancesV2/S70_384T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S70_384T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
./$EXEC -i TransforData/InstancesV2/S80_408T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S80_408T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
./$EXEC -i TransforData/InstancesV2/S90_432T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S90_432T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
./$EXEC -i TransforData/InstancesV2/S96_456T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S96_456T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
./$EXEC -i TransforData/InstancesV2/S99_480T.txt --solOroloc3D_2 TransforData/TrasnforSolutionV2/S99_480T_sol_items.csv --oroloc3D_2 --strOutputFolder $1 $CONFIG
