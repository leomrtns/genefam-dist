/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */

#ifndef GENEFAM_CURUPIXA_BRIDGE_H
#define GENEFAM_CURUPIXA_BRIDGE_H

#include "topology_space.h"
#include <curupixa/gene_species_distances.h>
#include <curupixa/global/hash_functions.h>
#include <curupixa/lowlevel_algorithms.h>
#include <curupixa/random_stream.h>
#include <curupixa/reconciliation_roots.h>
#include <curupixa/topology_distance.h>
#include <curupixa/global/global_variable.h>

/* Curupixá declares its APIs with stdbool.h. The legacy headers and
 * definitions in these translation units use their existing bool typedef. */
#undef bool

/* Caller-owned PRNG for one tree generation or randomized comparison. */
void genefam_init_tree_rng (crpx_rng_stream *rng, uint64_t seed);
void genefam_randomize_topology (topology tree, crpx_rng_stream *rng);
void genefam_topology_apply_spr_unrooted (topology tree, bool update_done, crpx_rng_stream *rng);

/*! Convert without modifying the source. Free the tree with crpx_tree_free()
 * and the legacy-node-ID to Curupixá-node-ID map with free(). */
crpx_status genefam_topology_to_crupixa (topology source, crpx_tree **out, crpx_node_id **node_ids);
/*! Convert only tree connectivity, supplying the same node-ID map. */
crpx_status genefam_topology_shape_to_crupixa (topology source, crpx_tree **out, crpx_node_id **node_ids);
/*! Compute a malloc-owned row-major matrix in the source's leaf order. */
crpx_status genefam_topology_patristic_matrix (topology source, double **output);
/*! Fill one triangle of a legacy matrix, with unit edges if lengths are NULL. */
crpx_status genefam_topology_fill_patristic (distance_matrix output, topology source, double *lengths,
                                             bool use_upper);

/* Status-returning building blocks for checked comparisons. */
crpx_status genefam_prepare_comparison_map (topology gene, char_vector species);
crpx_status genefam_reconcile_minima (topology gene, topology species);
crpx_status genefam_compare_gene_species_splits (topology gene, topology species, splitset workspace);
/* On success the caller frees output with free(). Inadequate coverage is a
 * successful comparison with a vector of -1 values and comparable=false. */
crpx_status genefam_compare_topology_spaces (topology_space gene, topology_space species, bool rescale,
                                            double **output, int *length, bool *comparable);
crpx_status genefam_compare_topology_spaces_pvalue (topology_space gene, topology_space species, int n_reps,
                                                   double **output, int *length, bool *comparable);
crpx_status genefam_compare_length_spaces (topology_space gene, topology_space species, const int *mapping,
                                           bool normalize, double **output, int *length);

#endif
