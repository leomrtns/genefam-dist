#ifndef GENEFAM_CURUPIXA_BRIDGE_H
#define GENEFAM_CURUPIXA_BRIDGE_H

#include "topology_common.h"
#include <curupixa/gene_species_distances.h>
#include <curupixa/lowlevel_algorithms.h>
#include <curupixa/reconciliation_roots.h>
#include <curupixa/topology_distance.h>

/* Curupixá declares its APIs with stdbool.h. The legacy headers and
 * definitions in these translation units use their existing bool typedef. */
#undef bool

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

#endif
