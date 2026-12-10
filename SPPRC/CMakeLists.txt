cmake_minimum_required(VERSION 3.16)

project("SPPRC"
    VERSION 0
    DESCRIPTION "Some library"
)

if (NOT CMAKE_PROJECT_NAME STREQUAL PROJECT_NAME)
    message(STATUS "This project has a top-level one called [${CMAKE_PROJECT_NAME}]")
else()
    message(STATUS "This project is a top-level one")
endif()

include(CheckCXXCompilerFlag)

set(CMAKE_CXX_STANDARD 23)
set(CMAKE_BUILD_TYPE Release)
add_definitions(-DVAR_VECTOR_SANITY_CHECK=1)
message("set vector_sanity_check=1")
# add_compile_definitions(EIGEN_NO_DEBUG)   # put this before add_executable

message(CMAKE_MODULE_PATH="${CMAKE_SOURCE_DIR}")

set(CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")

cmake_policy(SET CMP0074 NEW)
cmake_policy(SET CMP0167 NEW)
cmake_policy(SET CMP0144 NEW)
find_package(Eigen3 3.3 REQUIRED)# NO_MODULE)
include_directories(${EIGEN3_INCLUDE_DIR})
#find_package(ortools CONFIG REQUIRED)
#find_package(GUROBI REQUIRED)
#include_directories(${GUROBI_INCLUDE_DIRS})
#link_directories($ENV{GUROBI_HOME}/lib)

#include_directories($ENV{SCIPpp}/include)
#link_directories($ENV{SCIPpp}/lib)


find_package(Boost)
find_package(OpenMP REQUIRED)

check_cxx_compiler_flag("-march=native" HAS_MARCH_NATIVE)
check_cxx_compiler_flag("-mcpu=native"  HAS_MCPU_NATIVE)

if(HAS_MCPU_NATIVE)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -mcpu=native")
elseif(HAS_MARCH_NATIVE)
    set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -march=native")
endif()

set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -O3 -g -fPIC")# -march=native")# -Wall -Wextra -fPIC")# -fsanitize=address")# -Wall")
set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -D __FILENAME__='\"$$(subst  ${CMAKE_SOURCE_DIR}/,,$$(abspath $$<))\"'")

# Profile-guided optimization (PGO, clang). Both off by default (normal build).
#   -DSPPRC_PGO_GEN=ON          instrumented library: writes a .profraw file (path in
#                               LLVM_PROFILE_FILE) when the program that loads it exits.
#   -DSPPRC_PGO_USE=<.profdata> optimized library built with a merged profile, e.g.
#                               -DSPPRC_PGO_USE=pgo/default.profdata (relative to this folder).
# pgo/pgo_train.sh does the instrumented build, the training runs and the merge.
# 2026-11-22, E-n101-k8 root (not in the training): labeling -9% (heuristic 4.53 -> 4.17 s,
# exact 5.29 -> 4.80 s), same results. After large changes to the labeling code the profile
# gets old (clang warns "profile data may be out of date"): run pgo/pgo_train.sh again.
option(SPPRC_PGO_GEN "Build the instrumented library for PGO training" OFF)
set(SPPRC_PGO_USE "" CACHE FILEPATH "Merged .profdata file for PGO (empty = no PGO)")

if(SPPRC_PGO_GEN AND SPPRC_PGO_USE)
    message(FATAL_ERROR "SPPRC_PGO_GEN and SPPRC_PGO_USE cannot be used together")
endif()

# (the flags are set on the target below, with target_compile_options: CMake quotes them
# there, and the profile path has a space, "[08] Projetos")
if(SPPRC_PGO_GEN)
    message(STATUS "PGO: instrumented build (training)")
elseif(SPPRC_PGO_USE)
    get_filename_component(SPPRC_PGO_FILE "${SPPRC_PGO_USE}" ABSOLUTE BASE_DIR "${CMAKE_SOURCE_DIR}")
    if(NOT EXISTS "${SPPRC_PGO_FILE}")
        message(FATAL_ERROR "PGO profile not found: ${SPPRC_PGO_FILE} (run pgo/pgo_train.sh)")
    endif()
    message(STATUS "PGO: optimized build with ${SPPRC_PGO_FILE}")
endif()

#set(CMAKE_C_FLAGS "${CMAKE_C_FLAGS} -ftrivial-auto-var-init=zero")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -ftrivial-auto-var-init=zero")
#set(CMAKE_CXX_FLAGS "${CMAKE_CXX_FLAGS} -fsanitize=address,undefined")

#add_definitions(-DVAR_VECTOR_SANITY_CHECK=1)
#add_definitions(-DVAR_SOLUTION_BORROW_CHECKER=1)
message("set solution_borrow_checker=1")

add_library(${PROJECT_NAME} SHARED
    include/psimd.h)

target_sources(${PROJECT_NAME}
    PRIVATE
    src/InstanceVRPTW.cpp
    src/Cvrp_DecompLabeling.cpp
    src/LabelingUtils.cpp
    src/VrpTW_DecompLabeling.cpp
    src/LowerBound.cpp
    src/Label.cpp
    src/SolomonInst.cpp
    src/LabelingAlgorithm.cpp
    src/VrpTW_Decomp.cpp
	src/Grafo.cpp
    src/rand.cpp
    src/Test.cpp
    src/c_api.cpp
    src/SrCut.cpp
)

if(SPPRC_PGO_GEN)
    target_compile_options(${PROJECT_NAME} PRIVATE -fprofile-instr-generate)
    # the profiling runtime is linked into the library
    target_link_options(${PROJECT_NAME} PRIVATE -fprofile-instr-generate)
elseif(SPPRC_PGO_USE)
    target_compile_options(${PROJECT_NAME} PRIVATE "-fprofile-instr-use=${SPPRC_PGO_FILE}")
    # recompile when the profile file changes
    get_target_property(spprcSources ${PROJECT_NAME} SOURCES)
    set_source_files_properties(${spprcSources} PROPERTIES OBJECT_DEPENDS "${SPPRC_PGO_FILE}")
endif()


target_link_libraries(${PROJECT_NAME} PRIVATE Eigen3::Eigen)
target_link_libraries(${PROJECT_NAME} PRIVATE Boost::boost)
target_link_libraries(${PROJECT_NAME} PRIVATE OpenMP::OpenMP_CXX)

                        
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
    OUTPUT "${CMAKE_BINARY_DIR}/include-directories-SPPRC.txt"
    CONTENT ${includeDirectories}
)

# without it public headers won't get installed
set(public_headers
    include/Cvrp_DecompLabeling.h
    include/LabelingConstants.h
    include/MemoryPool.h
    include/Test.h
    include/Label.h
    include/LabelingUtils.h
    include/NgSet.h
    include/VrpTW_Decomp.h
    include/LabelingAlgorithm.h
    include/LowerBound.h
    include/SolomonInst.h
    include/VrpTW_DecompLabeling.h
	include/Aux.h
	include/safe_matrix.h
	include/safe_vector.h
	include/safe_3D_matrix.h
	include/Grafo.h
    include/InstanceVRPTW.h
    include/sefe_array.h
    include/rand.h
    include/c_api.h
    include/SrCut.h
)

# GoogleTest suite (tests/). Skipped when GTest is not installed (brew install googletest).
option(SPPRC_BUILD_TESTS "Build the GoogleTest suite" ON)
if(SPPRC_BUILD_TESTS)
    find_package(GTest CONFIG)
    if(GTest_FOUND)
        enable_testing()
        add_subdirectory(tests)
    else()
        message(STATUS "GTest not found: tests not built")
    endif()
endif()

# where to find our CMake modules
#set(CMAKE_MODULE_PATH "${CMAKE_CURRENT_SOURCE_DIR}/cmake")
#message(STATUS "CMake module path: ${CMAKE_MODULE_PATH}")
#include(Installing)
