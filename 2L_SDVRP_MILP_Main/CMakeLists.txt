cmake_minimum_required(VERSION 3.16)

project("2L_SDVRP_MILP_Main")

set(CMAKE_CXX_STANDARD 23)
#set(CMAKE_CXX_SCAN_FOR_MODULES ON)

set(CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
#find_package(Eigen3 3.3 REQUIRED NO_MODULE)
#find_package(GUROBI REQUIRED)
#include_directories(${GUROBI_INCLUDE_DIRS})
include_directories(include)
#include_directories(../2L_SDVRP/include/)
#link_directories($ENV{GUROBI_HOME}/lib)
include_directories(${EIGEN3_INCLUDE_DIR})
find_package(ortools CONFIG REQUIRED)
#find_package(GUROBI REQUIRED)
#include_directories(${GUROBI_INCLUDE_DIRS})
#link_directories($ENV{GUROBI_HOME}/lib)

cmake_policy(SET CMP0144 NEW)
#cmake_policy(SET CMP0167 NEW)
find_package(Boost)

add_definitions(-DVAR_VECTOR_SANITY_CHECK=1)
message("set vector_sanity_check=1")

#find_package(CPLEX REQUIRED)
#link_directories(${CPLEX_CP_LIBRARY})

#set(CMAKE_CXX_FLAGS "-pedantic")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -g")# -pedantic -Wall -Wextra -fPIC")

#set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -ftrivial-auto-var-init=zero")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -ftrivial-auto-var-init=zero")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fsanitize=address,undefined")

#find_package(Boost CONFIG)

#add_library(DW_Decomp SHARED)
#find_package(DW_Decomp CONFIG REQUIRED)
#add_directory(../DW_Decomp)
#include_directories(../DW_Decomp/include)

#add_library(Grafo SHARED)
#find_package(Grafo CONFIG REQUIRED)
#add_directory(../Grafo)
#include_directories(../Grafo/include)

add_executable(${PROJECT_NAME})


#target_sources(${PROJECT_NAME}
        #    PUBLIC
        #        FILE_SET cxx_modules TYPE CXX_MODULES
#        FILES
        #            src/teste.ixx

        #    PUBLIC
        #        src/teste.cxx
#)

target_sources(${PROJECT_NAME}
    PRIVATE
    src/main.cpp
)

target_link_libraries(${PROJECT_NAME} PRIVATE Eigen3::Eigen)
target_link_libraries(${PROJECT_NAME} PRIVATE ortools::ortools)
#target_link_libraries(${PROJECT_NAME} DwDecomp)
#target_link_libraries(${PROJECT_NAME} PRIVATE gurobi_c++)
#target_link_libraries(${PROJECT_NAME} PRIVATE gurobi)
target_link_libraries(${PROJECT_NAME} PRIVATE Boost::boost)

target_link_libraries(${PROJECT_NAME} PRIVATE 2L_SDVRP)

# Gurobi used by MathOpt (Model2MILP). or-tools 9.15 cannot load Gurobi >= 13 directly (it
# requires GRBcopyparams, removed in Gurobi 13): gurobi_ortools_shim links to GUROBI_LIB and adds
# that function; main.cpp loads the shim (GUROBI_SHIM_LIB).
set(GUROBI_LIB "/Library/gurobi1400/macos_universal2/lib/libgurobi140.dylib"
    CACHE FILEPATH "Gurobi C library loaded by or-tools (through gurobi_ortools_shim)")
enable_language(C)
add_library(gurobi_ortools_shim SHARED src/gurobi_ortools_shim.c)
target_link_libraries(gurobi_ortools_shim PRIVATE "${GUROBI_LIB}")
add_dependencies(${PROJECT_NAME} gurobi_ortools_shim)
target_compile_definitions(${PROJECT_NAME} PRIVATE
    GUROBI_SHIM_LIB="$<TARGET_FILE:gurobi_ortools_shim>")
#target_link_libraries(${PROJECT_NAME} PRIVATE CPLEX::CPLEX)
