cmake_minimum_required(VERSION 3.16)

project("2L_SDVRP"
    VERSION 0
    DESCRIPTION "Some library"
)

if (NOT CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
    message(STATUS "This project has a top-level one called [${CMAKE_PROJECT_NAME}]")
else()
    message(STATUS "This project is a top-level one")
endif()

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_BUILD_TYPE Release)
add_definitions(-DVAR_VECTOR_SANITY_CHECK=1)
message("set vector_sanity_check=1")

message(CMAKE_MODULE_PATH="${CMAKE_SOURCE_DIR}")

set(CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

cmake_policy(SET CMP0074 NEW)
#cmake_policy(SET CMP0167 NEW)
cmake_policy(SET CMP0144 NEW)
#find_package(Eigen3 3.3 REQUIRED)# NO_MODULE)
include_directories(${EIGEN3_INCLUDE_DIR})
find_package(ortools CONFIG REQUIRED)

#find_package(GUROBI REQUIRED)
#include_directories(${GUROBI_INCLUDE_DIRS})
#link_directories($ENV{GUROBI_HOME}/lib)

#include_directories($ENV{SCIPpp}/include)
#link_directories($ENV{SCIPpp}/lib)


find_package(Boost)
find_package(OpenMP REQUIRED)

#find_package(CPLEX REQUIRED)
#link_directories(${CPLEX_CP_LIBRARY})

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -g -fPIC")# -Wall -Wextra -fPIC")# -fsanitize=address")# -Wall")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -D __FILENAME__='\"$$(subst  ${CMAKE_SOURCE_DIR}/,,$$(abspath $$<))\"'")

#set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -ftrivial-auto-var-init=zero")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -ftrivial-auto-var-init=zero")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fsanitize=address,undefined")

add_definitions(-DVAR_VECTOR_SANITY_CHECK=1)
add_definitions(-DVAR_SOLUTION_BORROW_CHECKER=1)
message("set solution_borrow_checker=1")

add_library(${PROJECT_NAME} SHARED
    include/Commit.h
    changes.txt
)

target_sources(${PROJECT_NAME}
    PRIVATE
        src/BuscaLocal.cpp
        src/Construtivo.cpp
        src/rand.cpp
        src/InputOutput.cpp
        src/Instancia.cpp
        src/Solucao.cpp
        src/ConstrutivoBin.cpp
        src/Ig.cpp
        src/BinPackingCP.cpp
        src/Container.cpp
        src/PlacementPoints.cpp
        src/OPP_CP_3D.cpp
        src/LoadingChecker.cpp
        src/AxleWeights.cpp
        src/TesteOroloc3D.cpp
#        src/MILP.cpp
#        src/IBM_CpOptimizer.cpp
        #src/SCIP.cpp
        src/Constants.cpp
        src/c_api.cpp
        src/SetPartition.cpp
        src/DualFeasibleFunctions.cpp
        #src/Alarm.cpp
        src/ConstrutivoBin2.cpp
        src/RandomKey.cpp
        src/GA.cpp
        src/GA2.cpp
        src/StopData.cpp
        src/OPP_CP_3D2.cpp
        src/Model2MILP.cpp
)


target_link_libraries(${PROJECT_NAME} PRIVATE Eigen3::Eigen)
target_link_libraries(${PROJECT_NAME} PRIVATE ortools::ortools)
#target_link_libraries(${PROJECT_NAME} DwDecomp)
#target_link_libraries(${PROJECT_NAME} PRIVATE gurobi_c++)
#target_link_libraries(${PROJECT_NAME} PRIVATE gurobi)
target_link_libraries(${PROJECT_NAME} PRIVATE Boost::boost)
target_link_libraries(${PROJECT_NAME} PRIVATE OpenMP::OpenMP_CXX)
#target_link_libraries(${PROJECT_NAME} PRIVATE CPLEX::CPLEX)
target_link_libraries(${PROJECT_NAME} PRIVATE Timer)

#target_link_libraries(${PROJECT_NAME} PRIVATE ScipPP)
                        
target_include_directories(${PROJECT_NAME}
    PRIVATE
        # where the library itself will look for its internal headers
        ${CMAKE_CURRENT_SOURCE_DIR}/src
    PUBLIC
        # where top-level project will look for the library's public headers
        $<BUILD_INTERFACE:${CMAKE_CURRENT_SOURCE_DIR}/include>
        # where external projects will look for the library's public headers
        $<INSTALL_INTERFACE:${CMAKE_INSTALL_INCLUDEDIR}>
)

# totally optional listing of include directories
get_property(inclds
    TARGET ${PROJECT_NAME}
    PROPERTY INCLUDE_DIRECTORIES
)
message(STATUS "Listing include directories for ${PROJECT_NAME}...")
# "dumb" listing with "raw" generator expressions on configuration
foreach(pth ${inclds})
    message(STATUS "  ${pth}")
endforeach()
# actually evaluated generator expressions printed to file on generation
string(JOIN "\n" includeDirectories ${inclds})
file(GENERATE
    OUTPUT "${CMAKE_BINARY_DIR}/include-directories-2L_SDVRP.txt"
    CONTENT ${includeDirectories}
)

# without it public headers won't get installed
set(public_headers
    include/AuxT.h
    include/BinPackingCP.h
    include/BuscaLocal.h
    include/Constantes.h
    include/ConstrutivoBin.h
    include/Construtivo.h
    include/Convencoes.h
    include/cxxopts.hpp
    include/Ig.h
    include/InputOutput.h
    include/Instancia.h
    include/rand.h
    include/safe_matrix.h
    include/safe_vector.h
    include/sefe_array.h
    include/Solucao.h
    include/CPServices.h
    include/CPSolverParameters.h
    include/LoadingStatus.h
    include/PlacementPoints.h
    include/ProblemParameters.h
    include/LoadingChecker.h
    include/ModelServices.h
    include/ContainerLoadingInstance.h
    include/AxleWeights.h
    include/TesteOroloc3D.h
    include/MILP.h
#    include/IBM_CpOptimizer.h
    include/SCIP.h
    include/AuxGeometry.h
    include/SetPartition.h
    include/c_api.h
    include/DualFeasibleFunctions.h
    include/ConstrutivoBin2.h
    include/RandomKey.h
    include/GA.h
    include/StopData.h
    include/OPP_CP_3D.h
    include/Model2MILP.h
)

# where to find our CMake modules
#set(CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
#message(STATUS "CMake module path: ${CMAKE_MODULE_PATH}")
#include(Installing)
