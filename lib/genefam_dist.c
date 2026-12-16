/* 
 * This file is part of genefam-dist, a library for calculating distances between gene families and species trees. 
 * Copyright (C) 2016  Leonardo de Oliveira Martins [ leomrtns at gmail.com;  http://www.leomartins.org ]
 *
 * genefam-dist is free software; you can redistribute it and/or modify it under the terms of the GNU General Public 
 * License as published by the Free Software Foundation; either version 2 of the License, or (at your option) any later
 * version.
 *
 * This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied 
 * warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more 
 * details (file "COPYING" or http://www.gnu.org/copyleft/gpl.html).
 */

#include "genefam_dist.h"
#include "curupixa_bridge.h"
#include <float.h>
#include <limits.h>
#define NDISTS 6

/*! \brief calculate distances between gene tree and collection of sptrees, and storing into newly allocated distances[] */ 
bool generate_output_distances (topology_space gtree, topology_space stree, double **distances, int *n, bool rescale);
/*! \brief calculate distances between gene tree and random sptrees, accumulating into previously allocated pvalues[] */ 
int update_randomized_distances (topology gtree, topology stree, int n_obs, double *obs_dist, int *pvalues, int n_reps, double *maxdist);
/*! \brief defines upper bound for all distances based on theory, not empirical as p-value above */
bool calculate_max_distances (topology gt, double *maxd, splitset split);
/*! \brief copy a topology for calculations which mutate reconciliation or tree state */
static topology copy_topology_for_calculation (topology source);
/*! \brief wrap a copied topology in a minimal owning topology space */
static topology_space new_calculation_tree_space (topology source);

/* Create a Curupixá tree in parent-first order. For an induced tree, keep
 * the paths between selected leaves, dropping edges outside those paths.
 * Unary nodes on those paths are accepted by the comparison kernel. */
static crpx_status
convert_topology (topology source, const bool *keep, crpx_tree **out, crpx_node_id **node_ids, double *total)
{
  if (!out || !node_ids) return CRPX_ERROR_INVALID_ARGUMENT;
  *out = NULL;
  *node_ids = NULL;
  if (!source || !source->root || source->nnodes < 1) return CRPX_ERROR_INVALID_ARGUMENT;

  size_t count = (size_t)source->nnodes;
  if (count > SIZE_MAX / sizeof (topol_node) || count > SIZE_MAX / sizeof (size_t) ||
      count > SIZE_MAX / sizeof (crpx_node_id)) return CRPX_ERROR_OVERFLOW;
  topol_node *order = malloc (count * sizeof (*order));
  crpx_node_id *ids = malloc (count * sizeof (*ids));
  size_t *selected = keep ? calloc (count, sizeof (*selected)) : NULL;
  crpx_tree *tree = NULL;
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!order || !ids || (keep && !selected)) goto done;

  size_t visited = 1;
  order[0] = source->root;
  for (size_t i = 0; i < visited; i++) {
    topol_node node = order[i];
    ids[node->id] = CRPX_NODE_NONE;
    if (node->internal) {
      order[visited++] = node->left;
      order[visited++] = node->right;
    }
  }
  if (keep) {
    for (size_t i = visited; i > 0; i--) {
      topol_node node = order[i - 1];
      selected[node->id] = node->internal ? selected[node->left->id] + selected[node->right->id]
                                          : keep[node->id];
    }
  }

  status = crpx_tree_new (&tree);
  if (status == CRPX_OK) status = crpx_tree_reserve (tree, visited);
  if (status != CRPX_OK) goto done;
  double length_sum = 0.;
  for (size_t i = 0; i < visited; i++) {
    topol_node node = order[i];
    if (keep && !selected[node->id]) continue;
    crpx_node_id parent = node == source->root ? CRPX_NODE_NONE : ids[node->up->id];
    status = crpx_tree_add_node (tree, parent, &ids[node->id]);
    if (status == CRPX_OK && !node->internal && source->taxlabel && node->id < source->taxlabel->nstrings)
      status = crpx_tree_set_label (tree, ids[node->id], source->taxlabel->string[node->id]);
    if (status != CRPX_OK) goto done;
    if (source->blength) {
      bool on_path = !keep || selected[node->id] < selected[source->root->id];
      double length = on_path ? source->blength[node->id] : 0.;
      status = crpx_tree_set_branch_length (tree, ids[node->id], length);
      if (status != CRPX_OK) goto done;
      if (keep && on_path) length_sum += length;
    }
  }
  if (!isfinite (length_sum)) { status = CRPX_ERROR_OVERFLOW; goto done; }

  *out = tree;
  *node_ids = ids;
  if (total) *total = length_sum;
  tree = NULL;
  ids = NULL;
done:
  crpx_tree_free (tree);
  free (ids);
  free (order);
  free (selected);
  return status;
}

crpx_status
genefam_topology_to_crupixa (topology source, crpx_tree **out, crpx_node_id **node_ids)
{
  return convert_topology (source, NULL, out, node_ids, NULL);
}

crpx_status
genefam_topology_shape_to_crupixa (topology source, crpx_tree **out, crpx_node_id **node_ids)
{
  if (!source) return convert_topology (NULL, NULL, out, node_ids, NULL);
  struct topology_struct shape = *source;
  shape.blength = NULL;
  shape.taxlabel = NULL;
  return genefam_topology_to_crupixa (&shape, out, node_ids);
}

static crpx_status
index_patristic_matrix (const crpx_tree *tree, double missing_length, crpx_distance_matrix_t *matrix,
                        size_t **position)
{
  crpx_node_id *leaves = NULL;
  size_t nodes = crpx_tree_node_count (tree);
  *matrix = NULL;
  *position = NULL;
  if (nodes > SIZE_MAX / sizeof (**position)) return CRPX_ERROR_OVERFLOW;
  crpx_status status = crpx_tree_patristic_matrix (tree, missing_length, matrix, &leaves);
  if (status == CRPX_OK) {
    *position = malloc (nodes * sizeof (**position));
    if (!*position) {
      crpx_distance_matrix_free (*matrix);
      *matrix = NULL;
      status = CRPX_ERROR_ALLOCATION;
    } else {
      for (size_t i = 0; i < crpx_distance_matrix_size (*matrix); i++) (*position)[leaves[i]] = i;
    }
  }
  crpx_tree_node_ids_free (leaves);
  return status;
}

/* Curupixá's packed matrix uses its leaf-ID order. The caller's order can
 * differ, and a mapped species tip can occur once per gene copy. */
static crpx_status
ordered_patristic_matrix (const crpx_tree *tree, const crpx_node_id *tips, size_t count, double **output)
{
  crpx_distance_matrix_t matrix = NULL;
  size_t *position = NULL;
  double *values = NULL;
  *output = NULL;
  if (!count || count > SIZE_MAX / count / sizeof (*values)) return CRPX_ERROR_OVERFLOW;
  crpx_status status = index_patristic_matrix (tree, NAN, &matrix, &position);
  if (status != CRPX_OK) goto done;
  values = malloc (count * count * sizeof (*values));
  if (!values) { status = CRPX_ERROR_ALLOCATION; goto done; }

  for (size_t i = 0; i < count; i++)
    for (size_t j = 0; j <= i; j++) {
      double value;
      status = crpx_distance_matrix_get (matrix, position[tips[i]], position[tips[j]], &value);
      if (status != CRPX_OK) goto done;
      values[i * count + j] = values[j * count + i] = value;
    }
  *output = values;
  values = NULL;
done:
  crpx_distance_matrix_free (matrix);
  free (position);
  free (values);
  return status;
}

crpx_status
genefam_topology_patristic_matrix (topology source, double **output)
{
  if (!output) return CRPX_ERROR_INVALID_ARGUMENT;
  *output = NULL;
  if (!source || !source->blength) return CRPX_ERROR_NOT_FOUND;
  crpx_tree *tree = NULL;
  crpx_node_id *ids = NULL;
  crpx_status status = genefam_topology_to_crupixa (source, &tree, &ids);
  if (status == CRPX_OK) status = ordered_patristic_matrix (tree, ids, (size_t)source->nleaves, output);
  crpx_tree_free (tree);
  free (ids);
  return status;
}

crpx_status
genefam_topology_fill_patristic (distance_matrix output, topology source, double *lengths, bool use_upper)
{
  struct topology_struct working = *source;
  working.blength = lengths;
  working.taxlabel = NULL;
  crpx_tree *tree = NULL;
  crpx_node_id *ids = NULL;
  crpx_distance_matrix_t matrix = NULL;
  size_t *position = NULL;
  double missing_length = lengths ? NAN : 1.;
  bool signed_lengths = false;
  if (lengths)
    for (int i = 0; i < source->nnodes; i++)
      if (i != source->root->id && lengths[i] < 0.) { signed_lengths = true; break; }

  crpx_status status = genefam_topology_to_crupixa (&working, &tree, &ids);
  if (status == CRPX_OK && !signed_lengths)
    status = index_patristic_matrix (tree, missing_length, &matrix, &position);
  if (status != CRPX_OK) goto done;
  for (int i = 0; i < source->nleaves; i++) {
    output->d[i][i] = 0.;
    for (int j = 0; j < i; j++) {
      double value;
      if (signed_lengths) status = crpx_tree_patristic_distance (tree, ids[i], ids[j], missing_length, &value);
      else status = crpx_distance_matrix_get (matrix, position[ids[i]], position[ids[j]], &value);
      if (status != CRPX_OK) goto done;
      if (use_upper) output->d[j][i] = value;
      else output->d[i][j] = value;
    }
  }
done:
  crpx_distance_matrix_free (matrix);
  crpx_tree_free (tree);
  free (position);
  free (ids);
  return status;
}

typedef struct {
  crpx_tree *tree;
  crpx_node_id *tips;
  double *paths;
  double total;
} length_tree;

static void
release_length_tree (length_tree *input)
{
  crpx_tree_free (input->tree);
  free (input->tips);
  free (input->paths);
}

static crpx_status
prepare_length_tree (topology source, const bool *keep, const int *selected, size_t count, length_tree *out)
{
  crpx_node_id *ids = NULL;
  crpx_status status = convert_topology (source, keep, &out->tree, &ids, &out->total);
  if (status == CRPX_OK) {
    out->tips = malloc (count * sizeof (*out->tips));
    if (!out->tips) status = CRPX_ERROR_ALLOCATION;
  }
  if (status == CRPX_OK) {
    for (size_t i = 0; i < count; i++) out->tips[i] = ids[selected[i]];
    status = ordered_patristic_matrix (out->tree, out->tips, count, &out->paths);
  }
  free (ids);
  return status;
}

static double
patristic_rms (const length_tree *gene, const length_tree *species, size_t count, bool normalize)
{
  double pairs = (double)count * (count - 1) / 2.;
  double gene_scale = 0., species_scale = 0., rms = 0.;
  if (normalize)
    for (size_t i = 0; i < count; i++)
      for (size_t j = 0; j < i; j++) {
        gene_scale += gene->paths[i * count + j] / pairs;
        species_scale += species->paths[i * count + j] / pairs;
      }
  if (gene_scale == 0.) gene_scale = 1.;
  if (species_scale == 0.) species_scale = 1.;
  for (size_t i = 0; i < count; i++)
    for (size_t j = 0; j < i; j++)
      rms = hypot (rms, gene->paths[i * count + j] / gene_scale - species->paths[i * count + j] / species_scale);
  return rms / sqrt (pairs);
}

static crpx_status
divide_branch_lengths (crpx_tree *tree, double divisor)
{
  if (divisor <= 0. || divisor == 1.) return CRPX_OK;
  crpx_node_id root = crpx_tree_root (tree);
  for (size_t i = 0; i < crpx_tree_node_count (tree); i++) {
    if (i == root) continue;
    double length;
    crpx_status status = crpx_tree_branch_length (tree, (crpx_node_id)i, &length);
    if (status == CRPX_OK) status = crpx_tree_set_branch_length (tree, (crpx_node_id)i, length / divisor);
    if (status != CRPX_OK) return status;
  }
  return CRPX_OK;
}

static crpx_status
compare_splits (const length_tree *gene, length_tree *species, size_t count, bool mapped, bool normalize, double *result)
{
  crpx_tree_comparison *gene_index = NULL, *species_index = NULL;
  crpx_gene_species_comparison *expanded = NULL;
  crpx_node_id *mapping = NULL;
  crpx_tree *temporary = NULL;
  const crpx_tree *left = gene->tree;
  crpx_tree_distance_result distances;
  double divisor = 1.;
  crpx_status status = CRPX_OK;
  if (normalize) {
    status = divide_branch_lengths (species->tree, species->total);
  } else if (gene->total > DBL_MAX - species->total) {
    /* The library also computes a combined length denominator, which can
     * overflow even if both requested raw distances are finite. */
    divisor = 2.;
    status = crpx_tree_clone (gene->tree, &temporary);
    if (status == CRPX_OK) status = divide_branch_lengths (temporary, divisor);
    if (status == CRPX_OK) status = divide_branch_lengths (species->tree, divisor);
    left = temporary;
  }
  if (status != CRPX_OK) goto done;

  if (mapped) {
    mapping = malloc (crpx_tree_node_count (left) * sizeof (*mapping));
    if (!mapping) { status = CRPX_ERROR_ALLOCATION; goto done; }
    for (size_t i = 0; i < count; i++) mapping[gene->tips[i]] = species->tips[i];
    status = crpx_gene_species_comparison_new (left, species->tree, mapping, false, true, &expanded);
    if (status == CRPX_OK) status = crpx_tree_comparison_distance (expanded->gene, expanded->species, &distances);
  } else {
    status = crpx_tree_comparison_new (left, gene->tips, count, false, true, &gene_index);
    if (status == CRPX_OK)
      status = crpx_tree_comparison_new (species->tree, species->tips, count, false, true, &species_index);
    if (status == CRPX_OK) status = crpx_tree_comparison_distance (gene_index, species_index, &distances);
  }
  if (status == CRPX_OK) {
    result[0] = distances.weighted_rf * divisor;
    result[1] = distances.branch_score * divisor;
    if (!isfinite (result[0]) || !isfinite (result[1])) status = CRPX_ERROR_OVERFLOW;
  }
done:
  crpx_tree_comparison_free (gene_index);
  crpx_tree_comparison_free (species_index);
  crpx_gene_species_comparison_free (expanded);
  crpx_tree_free (temporary);
  free (mapping);
  return status;
}

static int
length_distances (topology_space gene, topology_space species, const int *mapping, bool normalize, double **output)
{
  if (!output) return 0;
  *output = NULL;
  if (!gene || !species || !gene->ndistinct || !species->ndistinct) return 0;
  topology first = gene->distinct[0];
  if (!first->blength) return 0;
  for (int i = 0; i < species->ndistinct; i++) if (!species->distinct[i]->blength) return 0;
  if (species->ndistinct > INT_MAX / 3 ||
      (size_t)species->ndistinct > SIZE_MAX / 3 / sizeof (double)) return -1;

  int *gene_ids = malloc ((size_t)first->nleaves * sizeof (*gene_ids));
  int *species_ids = malloc ((size_t)first->nleaves * sizeof (*species_ids));
  bool *gene_keep = calloc ((size_t)first->nleaves, sizeof (*gene_keep));
  int species_count = species->distinct[0]->nleaves;
  bool *species_keep = calloc ((size_t)species_count, sizeof (*species_keep));
  double *values = NULL;
  length_tree gene_tree = {0};
  crpx_status status = CRPX_ERROR_ALLOCATION;
  if (!gene_ids || !species_ids || !gene_keep || !species_keep) goto done;

  size_t common = 0, represented = 0;
  for (int i = 0; i < first->nleaves; i++) {
    int j = mapping ? mapping[i] : lookup_hashtable (species->taxlabel_hash, first->taxlabel->string[i]);
    if ((mapping && j < -1) || j >= species_count) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
    if (j < 0) continue;
    gene_keep[i] = true;
    if (!species_keep[j]) represented++;
    species_keep[j] = true;
    gene_ids[common] = i;
    species_ids[common++] = j;
  }
  if (represented < 2) { status = CRPX_ERROR_INVALID_ARGUMENT; goto done; }
  status = prepare_length_tree (first, gene_keep, gene_ids, common, &gene_tree);
  if (status == CRPX_OK && normalize) status = divide_branch_lengths (gene_tree.tree, gene_tree.total);
  if (status != CRPX_OK) goto done;
  values = malloc ((size_t)species->ndistinct * 3 * sizeof (*values));
  if (!values) { status = CRPX_ERROR_ALLOCATION; goto done; }
  for (int i = 0; i < species->ndistinct; i++) {
    length_tree species_tree = {0};
    double *result = values + 3 * i;
    status = prepare_length_tree (species->distinct[i], species_keep, species_ids, common, &species_tree);
    if (status == CRPX_OK) {
      result[0] = patristic_rms (&gene_tree, &species_tree, common, normalize);
      if (!isfinite (result[0])) status = CRPX_ERROR_OVERFLOW;
    }
    if (status == CRPX_OK) status = compare_splits (&gene_tree, &species_tree, common, mapping != NULL, normalize, result + 1);
    release_length_tree (&species_tree);
    if (status != CRPX_OK) goto done;
  }
  *output = values;
  values = NULL;
done:
  release_length_tree (&gene_tree);
  free (values);
  free (gene_ids);
  free (species_ids);
  free (gene_keep);
  free (species_keep);
  if (status == CRPX_OK) return 3 * species->ndistinct;
  return status == CRPX_ERROR_INVALID_ARGUMENT || status == CRPX_ERROR_NOT_FOUND ? 0 : -1;
}

int
genefam_module_treesignal_lengths (topology_space gene, topology_space species, bool normalize, double **output)
{
  return length_distances (gene, species, NULL, normalize, output);
}

int
genefam_module_treesignal_lengths_mapped (topology_space gene, topology_space species, const int *mapping,
                                          bool normalize, double **output)
{
  if (!mapping) return 0;
  return length_distances (gene, species, mapping, normalize, output);
}

topology_space
genefam_module_generate_tree_space (int nleaves, int count, int nspr, unsigned long long seed)
{
  int i, j;
  char label[40];
  topology current, copy;
  topology_space space = new_topology_space ();

  space->taxlabel = new_char_vector (nleaves);
  space->taxlabel_hash = new_hashtable (nleaves);
  for (i = 0; i < nleaves; i++) {
    snprintf (label, sizeof (label), "T%d", i + 1);
    char_vector_add_string_at_position (space->taxlabel, label, i);
    insert_hashtable (space->taxlabel_hash, space->taxlabel->string[i], i);
  }
  biomcmc_random_number_init (seed);
  current = new_topology (nleaves);
  randomize_topology (current);
  for (i = 0; i < count; i++) {
    if (i) for (j = 0; j < nspr; j++) topology_apply_spr_unrooted (current, false);
    copy = copy_topology_for_calculation (current);
    copy->taxlabel = space->taxlabel;
    space->taxlabel->ref_counter++;
    topology_malloc_blength (copy);
    for (j = 0; j < copy->nnodes; j++) copy->blength[j] = 1.;
    copy->blength[copy->root->id] = 0.;
    copy->blength[copy->root->left->id] = copy->blength[copy->root->right->id] = 0.5;
    add_topology_to_topology_space_if_distinct (copy, space, true);
  }
  space->has_branch_lengths = true;
  del_topology (current);
  biomcmc_random_number_finalize ();
  return space;
}

topology_space
genefam_module_parse_newick_trees (const char *treelist_string, bool use_root_location)
{
  size_t str_size;
  char *str_start, *str_end;
  topology_space ts = NULL;

  str_start = strchr (treelist_string, '(');
  if (!str_start) biomcmc_error ("Couldn't read first tree (single or from list) in newick format");
  while (str_start) {
    str_end = strchr (str_start, ';');
    if (str_end == NULL) str_size = strlen (str_start);
    else str_size = str_end - str_start;
    add_string_with_size_to_topology_space (&ts, str_start, str_size, use_root_location);
    if (str_end) str_start = strchr (str_end, '(');
    else str_start = NULL;
  }
  return ts;
}

static topology
copy_topology_for_calculation (topology source)
{
  topology copy = new_topology (source->nleaves);
  copy_topology_from_topology (copy, source);
  if (source->taxlabel) {
    copy->taxlabel = source->taxlabel;
    copy->taxlabel->ref_counter++;
  }
  return copy;
}

static topology_space
new_calculation_tree_space (topology source)
{
  topology_space working = new_topology_space ();
  working->ndistinct = working->ntrees = 1;
  working->distinct = (topology*) biomcmc_malloc (sizeof (topology));
  working->tree = (topology*) biomcmc_malloc (sizeof (topology));
  working->distinct[0] = copy_topology_for_calculation (source);
  working->tree[0] = working->distinct[0];
  return working;
}

int
genefam_module_treesignal_from_topology_spaces (topology_space genetree, topology_space sptree, double **output_distances)
{
  int n_output = 0;
  topology_space working_gene;

  if ((!genetree) || (!sptree) || (genetree->ndistinct < 1) || (sptree->ndistinct < 1)) return 0;
  working_gene = new_calculation_tree_space (genetree->distinct[0]);
  generate_output_distances (working_gene, sptree, output_distances, &n_output, false);
  del_topology_space (working_gene);
  return n_output;
}

int
genefam_module_treesignal_from_topology_spaces_rescale (topology_space genetree, topology_space sptree, double **output_distances)
{
  int n_output = 0;
  topology_space working_gene;

  if ((!genetree) || (!sptree) || (genetree->ndistinct < 1) || (sptree->ndistinct < 1)) return 0;
  working_gene = new_calculation_tree_space (genetree->distinct[0]);
  generate_output_distances (working_gene, sptree, output_distances, &n_output, true);
  del_topology_space (working_gene);
  return n_output;
}

int
genefam_module_treesignal_fromtrees (const char *gtree_str, const char *splist_str, double **output_distances)
{
  int n_output = 0;
  topology_space genetree = NULL, sptree = NULL;

  genetree = genefam_module_parse_newick_trees (gtree_str, false);
  sptree = genefam_module_parse_newick_trees (splist_str, true);
  // TODO: reduce sptrees to genetree species here (and notice that afterwards some sptrees may be same)
  /* 
  int i;
  char *s; s = topology_to_string_by_id (genetree->distinct[0], NULL);  printf ("DEBUG2 g: %s\n", s); free(s); 
  for (i=0; i < sptree->ndistinct; i++) {
    s = topology_to_string_by_id (sptree->distinct[i], NULL);    printf ("DEBUG2 s[%d]: %s\n", i, s); free(s); 
  } */

  n_output = genefam_module_treesignal_from_topology_spaces (genetree, sptree, output_distances);
  del_topology_space (genetree);
  del_topology_space (sptree);
  return n_output;
}

int
genefam_module_treesignal_fromtrees_rescale (const char *gtree_str, const char *splist_str, double **output_distances)
{
  int n_output = 0;
  topology_space genetree = NULL, sptree = NULL;


  sptree = genefam_module_parse_newick_trees (splist_str, true);
  genetree = genefam_module_parse_newick_trees (gtree_str, false);

  n_output = genefam_module_treesignal_from_topology_spaces_rescale (genetree, sptree, output_distances);
  del_topology_space (genetree);
  del_topology_space (sptree);
  return n_output;
}

int
genefam_module_treesignal_from_topology_spaces_pvalue (topology_space genetree, topology_space sptree, int n_reps, double **output_distances)
{
  int n_output = 0, i, j, k, *pvalues, n_samples = 0;
  double *obs_distances = NULL;
  double dist_bounds[2 * NDISTS]; // min and max values (first and last values, respect.)
  bool valid_trees = true;
  topology_space working_gene;
  topology working_species;

  if ((!genetree) || (!sptree) || (genetree->ndistinct < 1) || (sptree->ndistinct < 1)) return 0;
  working_gene = new_calculation_tree_space (genetree->distinct[0]);
  working_species = copy_topology_for_calculation (sptree->distinct[0]);

  valid_trees = generate_output_distances (working_gene, sptree, &obs_distances, &n_output, false);
  *output_distances = (double*) biomcmc_malloc (sizeof (double) * 2 * n_output); /* pointer used (and freed) by calling function */
  if (! valid_trees) { // exit now, returning bogus vector 
    for (i=0; i < 2 * n_output; i++) (*output_distances)[i] = -1.;
    if (obs_distances) free (obs_distances);
    del_topology (working_species);
    del_topology_space (working_gene);
    return 2 * n_output;
  }

  pvalues = (int*) biomcmc_malloc (sizeof (int) * n_output); /* for openMP this should be a 2D matrix */
  biomcmc_random_number_init(0ULL);

  for (i=0; i < n_output; i++) pvalues[i] = 0;
  for (i=0; i < sptree->ndistinct; i++) for (j=0; j < sptree->ndistinct; j++) for (k=0; k < NDISTS; k++) 
    if ((i != j ) && (obs_distances[NDISTS*j + k] >= obs_distances[NDISTS*i + k])) pvalues[NDISTS*j + k]++;

  for (k=0; k < NDISTS; k++) dist_bounds[k] = dist_bounds[k + NDISTS] = obs_distances[k]; // initial values for min and max
  for (i=1; i < sptree->ndistinct; i++) for (k=0; k < NDISTS; k++) {
    if (dist_bounds[k] > obs_distances[NDISTS*i + k]) dist_bounds[k] = obs_distances[NDISTS*i + k]; // min 
    if (dist_bounds[NDISTS+k] < obs_distances[NDISTS*i + k]) dist_bounds[NDISTS+k] = obs_distances[NDISTS*i + k]; // max
  }

  n_samples = sptree->ndistinct - 1; /* number of comparisons per tree, for calculating p-value */
  n_samples += update_randomized_distances (working_gene->distinct[0], working_species, sptree->ndistinct, obs_distances, pvalues, n_reps, dist_bounds);
  for (i=0; i < n_output; i++) (*output_distances)[i] = ((double)pvalues[i])/(double)(n_samples); /* first trees X NDISTS are p-values */

  /* second half of output vector has tree-distance pairs, scaled to min and max observed values */
  for (k=0; k < NDISTS; k++) if (dist_bounds[NDISTS+k] - dist_bounds[k] < 0.00001) dist_bounds[k] = -1.; // min==max, then make all values = 1
  //for (k=0; k < NDISTS; k++) { printf ("%3.0lf %4.0lf | ", dist_bounds[k], dist_bounds[NDISTS+k]); } printf (" bounds::DEBUG \n"); 
  for (i=0; i < sptree->ndistinct; i++) for (k=0; k < NDISTS; k++) // y = (x-min)/(max-min)
    (*output_distances)[n_output + NDISTS * i + k] = (obs_distances[NDISTS * i + k] - dist_bounds[k])/(dist_bounds[NDISTS+k] - dist_bounds[k]);

  del_topology (working_species);
  del_topology_space (working_gene);
  if (pvalues) free (pvalues);
  if (obs_distances) free (obs_distances);
  biomcmc_random_number_finalize(); /* free the global variable */
  return 2 * n_output;
}

int
genefam_module_treesignal_fromtrees_pvalue (const char *gtree_str, const char *splist_str, int n_reps, double **output_distances)
{
  int n_output;
  topology_space genetree = genefam_module_parse_newick_trees (gtree_str, false);
  topology_space sptree = genefam_module_parse_newick_trees (splist_str, true);

  n_output = genefam_module_treesignal_from_topology_spaces_pvalue (genetree, sptree, n_reps, output_distances);
  del_topology_space (genetree);
  del_topology_space (sptree);
  return n_output;
}

bool
generate_output_distances (topology_space gtree, topology_space stree, double **distances, int *n, bool rescale)
{
  int i, j=0;
  double maxdistance[NDISTS];
  splitset split;

  *n = stree->ndistinct * NDISTS;
  (*distances) = (double*) biomcmc_malloc (sizeof (double) * *n);

  split = create_splitset_dSPR_genespecies (gtree->distinct[0], stree->distinct[0]);
  if (! calculate_max_distances (gtree->distinct[0], maxdistance, split)) { // one of the trees is too small 
    for (j = 0; j < *n; j++) (*distances)[j] = -1.;
    fprintf (stderr, "WARNING: one of the trees is too small, or they do not have enough species in common; setting whole spectrum to '-1'\n");
    del_splitset (split);
    return false;
  }
  //for (j = 0; j < NDISTS; j++) { printf ("%.1lf | ", maxdistance[j]); } printf (" max::DEBUG \n"); 

  for (i=0; i < stree->ndistinct; i++) {
    //printf ("%d ", i); fflush(stdout);  // ::DEBUG::
    genefam_gene_tree_reconcile_minima (gtree->distinct[0], stree->distinct[i]);
    dSPR_gene_species (gtree->distinct[0], stree->distinct[i], split);
    (*distances)[NDISTS * i + 0] = (double) gtree->distinct[0]->rec->ndups; 
    (*distances)[NDISTS * i + 1] = (double) gtree->distinct[0]->rec->nloss; 
    (*distances)[NDISTS * i + 2] = (double) gtree->distinct[0]->rec->ndcos;
    (*distances)[NDISTS * i + 3] = (double) split->rf;
    (*distances)[NDISTS * i + 4] = (double) split->hdist;
    (*distances)[NDISTS * i + 5] = (double) split->spr + split->spr_extra;   // order changed in 2018.08.15 (used to be spr, rf, hdist)
    if (rescale) for (j = 0; j < NDISTS; j++) (*distances)[NDISTS * i + j] /= maxdistance[j]; 
  }
  //printf ("sptrees::DEBUG \n"); 
  del_splitset (split);
  // TODO: If sptrees are repeated, we must transform distances[distinct] into distances_new[tree] and then re-map later to avoid repeated computations
  return true;
}

int
update_randomized_distances (topology gtree, topology stree, int n_obs, double *obs_dist, int *pvalues, int n_reps, double *bounds)
{
  int i, j, k;
  splitset split;
  double tmp_dist[NDISTS];

  split = create_splitset_dSPR_genespecies (gtree, stree);

  for (i=0; i < n_reps; i++) {
    randomize_topology (gtree); 
    randomize_topology (stree); 
    genefam_gene_tree_reconcile_minima (gtree, stree);
    dSPR_gene_species (gtree, stree, split);
    tmp_dist[0] = (double) gtree->rec->ndups; 
    tmp_dist[1] = (double) gtree->rec->nloss; 
    tmp_dist[2] = (double) gtree->rec->ndcos;
    tmp_dist[3] = (double) split->rf;
    tmp_dist[4] = (double) split->hdist;
    tmp_dist[5] = (double) split->spr + split->spr_extra;
    /* pvalues[] is freq of distances as low as observed */
    for (j=0; j < n_obs; j++) for (k=0; k < NDISTS; k++) if (obs_dist[NDISTS*j + k] >= tmp_dist[k]) pvalues[NDISTS*j + k]++;
    for (k=0; k < NDISTS; k++) {
      if (bounds[k]        > tmp_dist[k]) bounds[k]        = tmp_dist[k]; 
      if (bounds[NDISTS+k] < tmp_dist[k]) bounds[NDISTS+k] = tmp_dist[k];
    }
  }

  del_splitset (split);
  return n_reps;
}

bool
calculate_max_distances (topology gt, double *maxd, splitset split)
{
  if ((gt->nleaves < 4) || (gt->rec->sp_size < 4) || (split->n_g < 2) || (split->n_s < 2)) return false;
  // max dups: all gene nodes (n-1) point to same (root) sptree node = n-2 dups 
  maxd[0] = (double) (gt->nleaves - 2);
  // max losses: for each dup, (n-1) losses leaving only one leaf = n_dups*(n-1), where n is number of species
  maxd[1] = (double) ((gt->nleaves - 2) * gt->rec->sp_size);
  // max deepcoal: dcos=loss-2 dups + 2 |diff in gt and st|; this bound is based on simulations as well
  maxd[2] = (double) ((gt->nleaves - 2) * (gt->rec->sp_size - 1) + (2 * gt->rec->size_diff));
  // max mulRF: total number of bipartitions
  maxd[3] = (double) (split->n_g + split->n_s);
  // max hdist = when disagreement large (n/2) for all edge pairs, w/ n=gene tree leaves
  maxd[4] = (double) (split->n_g * split->n_g);
  // max uSPR: n-3
  maxd[5] = (double) (((split->n_g) < (split->n_s)) ? (split->n_g) : (split->n_s));
  return true;
}

char*
genefam_module_randomise_trees_with_spr (const char *splist_str, int n_copies, int n_spr)
{
  topology_space strees = NULL;
  topology randtree;
  int n_strees, i, j, k;
  size_t  new_str_size;
  char *s, *output_tree_string;

  biomcmc_random_number_init(0ULL);
  strees = genefam_module_parse_newick_trees (splist_str, true);
  n_strees = strees->ndistinct;

  for (i=0; i < n_strees; i++) for (j = 0; j < n_copies; j++) {
    randtree = new_topology (strees->distinct[0]->nleaves);
    copy_topology_from_topology (randtree, strees->distinct[i]);
    randtree->taxlabel = strees->taxlabel; /* taxlabel is shared among all topologies */
    strees->taxlabel->ref_counter++;    /* since it is shared, it cannot be deleted if still in use */

    for (k = 0; k < n_spr; k++) topology_apply_spr_unrooted (randtree, false); /* SPR that does NOT preserve root location */
    add_topology_to_topology_space_if_distinct (randtree, strees, true); /* 'true' means that different rootings are treated as distinct trees */
  }

  s = topology_to_string_by_name (strees->distinct[0], NULL); /* second parameter is vector with branch lengths */
  new_str_size = strlen (s) + 2; /* semicolon and terminating NUL */
  output_tree_string = (char*) biomcmc_malloc (new_str_size);
  snprintf (output_tree_string, new_str_size, "%s;", s);
  free (s);
  for (i=1; i < strees->ndistinct; i++) {
    size_t current_size = strlen (output_tree_string);
    s = topology_to_string_by_name (strees->distinct[i], NULL);
    new_str_size = current_size + strlen (s) + 3; /* space, semicolon, NUL */
    output_tree_string = (char*) biomcmc_realloc (output_tree_string, new_str_size);
    snprintf (output_tree_string + current_size, new_str_size - current_size, " %s;", s);
    free (s);
  }

  biomcmc_random_number_finalize(); /* free the global variable */
  del_topology_space (strees);

  return output_tree_string;
}

char*
genefam_module_generate_spr_trees (int n_leaves, int n_iter, int n_spr)
{
  topology origtree, randtree; /* these trees don't have taxa labels */
  char *s, *output_tree_string;
  int i, j;
  size_t  new_str_size;
  splitset split;

  if (n_leaves < 4) n_leaves = 4; 
  if (n_iter < 0) n_iter = 0; 
  if (!n_spr) n_spr = n_leaves - 3; 
  biomcmc_random_number_init(0ULL);
  split = new_splitset_dSPR (n_leaves);
  origtree = new_topology (n_leaves);
  randtree = new_topology (n_leaves);

  randomize_topology (randtree);
  s = topology_to_string_create_name (randtree, NULL); /* second parameter is vector with branch lengths */
  new_str_size = strlen (s) + 2; /* semicolon and terminating NUL */
  output_tree_string = (char*) biomcmc_malloc (new_str_size);
  snprintf (output_tree_string, new_str_size, "%s;", s);
  free (s);

  for (i=0; i < n_iter; i++) {
    copy_topology_from_topology (origtree, randtree);
    do {
      for (j = 0; j < n_spr; j++) topology_apply_spr_unrooted (randtree, false);
    } while (topology_is_equal_unrooted (origtree, randtree, split, false));
    /* add random tree to list (string) */
    size_t current_size = strlen (output_tree_string);
    s = topology_to_string_create_name (randtree, NULL);
    new_str_size = current_size + strlen (s) + 3; /* space, semicolon, NUL */
    output_tree_string = (char*) biomcmc_realloc (output_tree_string, new_str_size);
    snprintf (output_tree_string + current_size, new_str_size - current_size, " %s;", s);
    free (s);
  }

  biomcmc_random_number_finalize(); /* free the global variable */
  del_topology (randtree);
  del_topology (origtree);
  del_splitset (split);

  return output_tree_string;
}
