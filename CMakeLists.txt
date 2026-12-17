# Copyright (C) 2026 Leonardo de Oliveira Martins
# SPDX-License-Identifier: MIT

cmake_minimum_required(VERSION 3.21)
project(genefam_dist LANGUAGES C)

option(CURUPIXA_USE_SYSTEM "Use an installed Curupixa CMake package" OFF)

function(genefam_fetch_curupixa)
  include(FetchContent)
  set(BUILD_SHARED_LIBS OFF)
  set(CURUPIXA_BUILD_PHYLOGENETICS ON)
  set(CURUPIXA_BUILD_GENE_SPECIES ON)
  if(NOT DEFINED CURUPIXA_BUILD_INFERENCE)
    set(CURUPIXA_BUILD_INFERENCE OFF)
  endif()
  if(NOT DEFINED CURUPIXA_BUILD_TESTS)
    set(CURUPIXA_BUILD_TESTS OFF)
  endif()
  FetchContent_Declare(curupixa
    GIT_REPOSITORY https://github.com/leomrtns/curupixa.git
    GIT_TAG origin/main
    GIT_SHALLOW TRUE)
  FetchContent_MakeAvailable(curupixa)
endfunction()

if(TARGET curupixa::gene_species)
  message(STATUS "Using existing Curupixa target curupixa::gene_species")
elseif(TARGET curupixa::curupixa)
  message(FATAL_ERROR "The existing Curupixa build must provide curupixa::gene_species")
elseif(CURUPIXA_USE_SYSTEM)
  if(FETCHCONTENT_SOURCE_DIR_CURUPIXA)
    message(FATAL_ERROR "Choose either CURUPIXA_USE_SYSTEM or FETCHCONTENT_SOURCE_DIR_CURUPIXA")
  endif()
  find_package(curupixa CONFIG REQUIRED COMPONENTS gene_species)
  include("${CMAKE_CURRENT_LIST_DIR}/cmake/CheckCurupixa.cmake")
  message(STATUS "Using installed Curupixa package at ${curupixa_DIR}")
else()
  genefam_fetch_curupixa()
endif()
if(NOT TARGET curupixa::gene_species)
  message(FATAL_ERROR "Curupixa must provide curupixa::gene_species")
endif()

find_package(Python3 3.11 REQUIRED COMPONENTS Interpreter Development.Module)
Python3_add_library(_treesignalc MODULE WITH_SOABI
  python/treesignal/_treesignalc.c
  lib/hashtable.c
  lib/lowlevel.c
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
set_target_properties(_treesignalc PROPERTIES
  C_STANDARD 17 C_STANDARD_REQUIRED ON C_EXTENSIONS OFF C_VISIBILITY_PRESET hidden)
target_compile_definitions(_treesignalc PRIVATE _GNU_SOURCE=1)
target_include_directories(_treesignalc PRIVATE lib)
target_link_libraries(_treesignalc PRIVATE curupixa::gene_species)
# Keep bundled symbols private to the extension without changing the provider's
# visibility for other targets in the same CMake build.
if(APPLE)
  target_link_options(_treesignalc PRIVATE "LINKER:-exported_symbol,_PyInit__treesignalc")
elseif(CMAKE_SYSTEM_NAME STREQUAL "Linux")
  target_link_options(_treesignalc PRIVATE "LINKER:--exclude-libs,ALL")
endif()
if(DEFINED GENEFAM_PYTHON_OUTPUT_DIR)
  set_target_properties(_treesignalc PROPERTIES
    LIBRARY_OUTPUT_DIRECTORY "$<1:${GENEFAM_PYTHON_OUTPUT_DIR}>"
    RUNTIME_OUTPUT_DIRECTORY "$<1:${GENEFAM_PYTHON_OUTPUT_DIR}>")
  set(wheel_notices "${GENEFAM_PYTHON_OUTPUT_DIR}/licenses/curupixa")
  get_target_property(curupixa_imported curupixa::gene_species IMPORTED)
  if(NOT curupixa_imported)
    get_target_property(curupixa_source curupixa::gene_species SOURCE_DIR)
    if(EXISTS "${curupixa_source}/LICENSE" AND IS_DIRECTORY "${curupixa_source}/LICENSES")
      file(COPY "${curupixa_source}/LICENSE" "${curupixa_source}/LICENSES"
        DESTINATION "${wheel_notices}")
    endif()
  else()
    # Curupixa installs notices beside the include directory in its standard layout.
    get_target_property(curupixa_include_dirs curupixa::gene_species INTERFACE_INCLUDE_DIRECTORIES)
    foreach(curupixa_include IN LISTS curupixa_include_dirs)
      set(curupixa_notices "${curupixa_include}/../share/licenses/curupixa")
      if(EXISTS "${curupixa_notices}/LICENSE")
        file(COPY "${curupixa_notices}/" DESTINATION "${wheel_notices}")
        break()
      endif()
    endforeach()
  endif()
endif()
if(DEFINED GENEFAM_PYTHON_SUFFIX)
  set_target_properties(_treesignalc PROPERTIES SUFFIX "${GENEFAM_PYTHON_SUFFIX}")
endif()
