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
# Every truck runs the BRKGA of model 2 (feasible at every stop, items may change position;
# TesteOroloc3D.cpp: RunIrace = false, BrkgaModel = 2, RunBrkga = true, RunCpModels = false,
# RunMilp = false). Use a RELATIVE folder without spaces (e.g. Testes/13_12_2026): the commands
# below run ./$EXEC. The program writes:
#   $1/oroloc3D.csv: first line "Date: <name of the folder $1>" (when the file is created), then
#       the header "Inst; Seed; TruckId; NumberOfItems; BRKGA2_Status; BRKGA2_Time;
#       BRKGA2_Objective; BRKGA2_LB; BRKGA2_UB; BRKGA2_MovedItems" and one line per truck
#       (Status: FEASIBLE, NOT_FOUND or INFEASIBLE*; Objective = total movement);
#   $1/CSV/<inst>_brkga2.csv: "item_id; truck_id; unload; px; py; pz; dx; dy; dz; stop; rot;
#       changed": one block per stop with every item on board (truck_id = TruckId + 1);
#       rot = rotation (0 none, 1 around the vertical axis); changed = 1 if the position or the
#       rotation differs from the previous stop. Trucks without a BRKGA loading: stop 0 only;
#   $1/Plot/Brkga2/<inst>.txt: the loading in the Oroloc3D format.
# CONFIG: irace model 2, configuration 16 (tuning/V2/iraceModel2.log).

#CONFIG="--compactness 0.8 --axleWeights 0.37 --support 0.12 --lifo 0.53 --itemsNotPacked 0.62 --loadBalancing 0.92 --gaDiscard 0.15 --gaElite 0.18 --gaIslands 4 --gaMigrInterval 72 --gaMigtRate 0.02 --gaInherit 0.72"

#CONFIG="--compactness 0.02 --axleWeights 0.23 --support 0.57 --lifo 0.02 --itemsNotPacked 1.31 --loadBalancing 0.02 --gaDiscard 0.12 --gaElite 0.2 --gaIslands 1"

#CONFIG="--compactness 0.06 --axleWeights 1.19 --support 7.6 --lifo 2.4 --itemsNotPacked 100.0 --loadBalancing 0.6 --gaDiscard 0.3 --gaElite 0.26 --gaIslands 4 --gaMigrInterval 38 --gaMigtRate 0.02 --gaInherit 0.69 --gaSoftGroup 1.52"

#CONFIG="--compactness 0.1 --axleWeights 0.29 --support 4.63 --lifo 7.58 --itemsNotPacked 100.0 --loadBalancing 0.06 --gaDiscard 0.17 --gaElite 0.28 --gaIslands 8 --gaMigrInterval 36 --gaMigtRate 0.01 --gaInherit 0.68 --gaSoftGroup 1.59"

CONFIG="--compactness 0.16 --axleWeights 8.46 --support 3.73 --lifo 0.13 --itemsNotPacked 100.0 --loadBalancing 3.52 --gaDiscard 0.28 --gaElite 0.2 --gaIslands 8 --gaMigrInterval 42 --gaMigtRate 0.04 --gaInherit 0.65 --gaSoftGroup 1.36"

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
