# Scope imported targets here so older packages cannot collide with targets
# provided by the source build in the parent directory.
set(CMAKE_FIND_PACKAGE_TARGETS_GLOBAL FALSE)
find_package(curupixa CONFIG QUIET)
if(NOT TARGET curupixa::gene_species)
  return()
endif()

include(CheckCSourceCompiles)
set(CMAKE_TRY_COMPILE_TARGET_TYPE EXECUTABLE)
set(CMAKE_REQUIRED_LIBRARIES curupixa::gene_species)
unset(GENEFAM_CURUPIXA_API CACHE)
check_c_source_compiles([=[
  #include <curupixa/gene_species_distances.h>
  #include <curupixa/global/global_variable.h>
  #include <curupixa/random_stream.h>
  #include <curupixa/reconciliation_roots.h>
  #include <curupixa/topology_distance.h>
  int main(void) {
    crpx_gene_species_comparison *comparison = 0;
    crpx_tree_distance_result distances;
    crpx_root_reconciliations *rootings = 0;
    crpx_distance_matrix_t matrix = 0;
    crpx_rng_stream stream;
    uint64_t draw;
    crpx_global_t context = crpx_global_init(1, "warning");
    crpx_logger_warning(context, "check runtime");
    crpx_logger_set_file(context, 0, "warning");
    crpx_global_finalise(context);
    crpx_rng_stream_init(&stream, 1, 0);
    return crpx_gene_species_comparison_new(0, 0, 0, 0, 1, &comparison)
      + crpx_tree_comparison_distance(0, 0, &distances)
      + crpx_reconcile_all_roots(0, 0, 0, CRPX_RECONCILE_REPRESENTED_SPECIES, &rootings)
      + crpx_tree_patristic_matrix(0, 0, &matrix, 0)
      + crpx_rng_stream_range(&stream, 2, &draw)
      + crpx_generate_bytesized_random_seeds_from_cpu(0, &draw, sizeof(draw));
  }
]=] GENEFAM_CURUPIXA_API)
if(GENEFAM_CURUPIXA_API)
  message(STATUS "Using installed Curupixá")
  target_link_libraries(genefam_curupixa INTERFACE curupixa::gene_species)
  set(GENEFAM_CURUPIXA_INSTALLED TRUE PARENT_SCOPE)
  set(GENEFAM_CURUPIXA_LICENSE_DIR "${PACKAGE_PREFIX_DIR}/share/licenses/curupixa" PARENT_SCOPE)
endif()
