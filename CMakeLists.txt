cmake_minimum_required(VERSION 3.18)
project(genefam_dist LANGUAGES C)

if(NOT EXISTS "${CMAKE_CURRENT_SOURCE_DIR}/vendor/curupixa/CMakeLists.txt")
  message(FATAL_ERROR "Curupixá sources are missing. Run git submodule update --init --recursive before building from a Git checkout.")
endif()

set(CMAKE_C_VISIBILITY_PRESET hidden)
set(BUILD_SHARED_LIBS OFF)
set(CURUPIXA_BUILD_INFERENCE OFF CACHE BOOL "Build Curupixá inference algorithms")
set(CURUPIXA_BUILD_TESTS OFF CACHE BOOL "Build Curupixá tests")
add_subdirectory(vendor/curupixa)

find_package(Python3 3.11 REQUIRED COMPONENTS Interpreter Development.Module)
Python3_add_library(_treesignalc MODULE WITH_SOABI
  python/treesignal/_treesignalc.c
  lib/hashtable.c
  lib/lowlevel.c
  lib/random_number_gen.c
  lib/random_number.c
  lib/nexus_common.c
  lib/topology_common.c
  lib/topology_space.c
  lib/topology_mrca.c
  lib/bipartition.c
  lib/topology_build.c
  lib/topology_splitset.c
  lib/prob_distribution.c
  lib/empirical_frequency.c
  lib/genefam_dist.c)
# The legacy C ABI uses its own bool typedef, which is a keyword in C23.
set_target_properties(_treesignalc PROPERTIES C_STANDARD 17 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF)
target_compile_definitions(_treesignalc PRIVATE _GNU_SOURCE=1)
target_include_directories(_treesignalc PRIVATE lib)
target_link_libraries(_treesignalc PRIVATE curupixa::gene_species)
if(DEFINED GENEFAM_PYTHON_OUTPUT_DIR)
  set_target_properties(_treesignalc PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "$<1:${GENEFAM_PYTHON_OUTPUT_DIR}>"
    RUNTIME_OUTPUT_DIRECTORY "$<1:${GENEFAM_PYTHON_OUTPUT_DIR}>")
endif()
if(DEFINED GENEFAM_PYTHON_SUFFIX)
  set_target_properties(_treesignalc PROPERTIES SUFFIX "${GENEFAM_PYTHON_SUFFIX}")
endif()
