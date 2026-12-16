cmake_minimum_required(VERSION 3.18)
project(genefam_dist LANGUAGES C)

set(CMAKE_C_VISIBILITY_PRESET hidden)

add_library(genefam_curupixa INTERFACE)
add_subdirectory(cmake/installed_curupixa)
if(NOT GENEFAM_CURUPIXA_INSTALLED)
  include(FetchContent)
  set(BUILD_SHARED_LIBS OFF)
  set(CURUPIXA_BUILD_INFERENCE OFF CACHE BOOL "Build Curupixá inference algorithms")
  set(CURUPIXA_BUILD_TESTS OFF CACHE BOOL "Build Curupixá tests")
  FetchContent_Declare(curupixa
    GIT_REPOSITORY https://github.com/leomrtns/curupixa.git
    GIT_TAG main
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(curupixa)
  target_link_libraries(genefam_curupixa INTERFACE curupixa::gene_species)
endif()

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
target_link_libraries(_treesignalc PRIVATE genefam_curupixa)
if(DEFINED GENEFAM_PYTHON_OUTPUT_DIR)
  set_target_properties(_treesignalc PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "$<1:${GENEFAM_PYTHON_OUTPUT_DIR}>"
    RUNTIME_OUTPUT_DIRECTORY "$<1:${GENEFAM_PYTHON_OUTPUT_DIR}>")
  set(wheel_notices "${GENEFAM_PYTHON_OUTPUT_DIR}/licenses/curupixa")
  if(NOT GENEFAM_CURUPIXA_INSTALLED)
    file(COPY "${curupixa_SOURCE_DIR}/LICENSE" "${curupixa_SOURCE_DIR}/LICENSES"
      DESTINATION "${wheel_notices}")
  elseif(IS_DIRECTORY "${GENEFAM_CURUPIXA_LICENSE_DIR}")
    file(COPY "${GENEFAM_CURUPIXA_LICENSE_DIR}/" DESTINATION "${wheel_notices}")
  endif()
endif()
if(DEFINED GENEFAM_PYTHON_SUFFIX)
  set_target_properties(_treesignalc PROPERTIES SUFFIX "${GENEFAM_PYTHON_SUFFIX}")
endif()
