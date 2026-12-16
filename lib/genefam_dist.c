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

#include "genefam_context.h"
#include "curupixa_bridge.h"
#include <float.h>
#include <limits.h>
#define NDISTS 6

static crpx_status collect_topology_scores (topology gene, topology_space species, bool rescale,
                                           double **output, int *length, bool *comparable);
static crpx_status update_randomized_distances (topology gene, topology species, int n_obs,
                                                const double *observed, int *pvalues, int n_reps, double *bounds);
/*! \brief defines upper bound for all distances based on theory, not empirical as p-value above */
bool calculate_max_distances (topology gt, double *maxd, splitset split);
/*! \brief copy a topology for calculations which mutate reconciliation or tree state */
static topology copy_topology_for_calculation (topology source);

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

crpx_status
genefam_compare_length_spaces (topology_space gene, topology_space species, const int *mapping, bool normalize,
                               double **output, int *length)
{
  if (!output || !length) return CRPX_ERROR_INVALID_ARGUMENT;
  *output = NULL;
  *length = 0;
  if (!gene || !species || !gene->ndistinct || !species->ndistinct) return CRPX_ERROR_INVALID_ARGUMENT;
  topology first = gene->distinct[0];
  if (!first->blength) return CRPX_ERROR_NOT_FOUND;
  for (int i = 0; i < species->ndistinct; i++) if (!species->distinct[i]->blength) return CRPX_ERROR_NOT_FOUND;
  if (species->ndistinct > INT_MAX / 3 ||
      (size_t)species->ndistinct > SIZE_MAX / 3 / sizeof (double)) return CRPX_ERROR_OVERFLOW;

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
    int j = mapping ? mapping[i] : lookup_hashtable_const (species->taxlabel_hash, first->taxlabel->string[i]);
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
  *length = 3 * species->ndistinct;
  values = NULL;
done:
  release_length_tree (&gene_tree);
  free (values);
  free (gene_ids);
  free (species_ids);
  free (gene_keep);
  free (species_keep);
  return status;
}

static int
length_distances (topology_space gene, topology_space species, const int *mapping, bool normalize, double **output)
{
  int length;
  crpx_status status = genefam_compare_length_spaces (gene, species, mapping, normalize, output, &length);
  if (status == CRPX_OK) return length;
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
  crpx_rng_stream rng;
  topology_space space = new_topology_space ();

  space->taxlabel = new_char_vector (nleaves);
  space->taxlabel_hash = new_hashtable (nleaves);
  for (i = 0; i < nleaves; i++) {
    snprintf (label, sizeof (label), "T%d", i + 1);
    char_vector_add_string_at_position (space->taxlabel, label, i);
    insert_hashtable (space->taxlabel_hash, space->taxlabel->string[i], i);
  }
  genefam_init_tree_rng (&rng, seed);
  current = new_topology (nleaves);
  genefam_randomize_topology (current, &rng);
  for (i = 0; i < count; i++) {
    if (i) for (j = 0; j < nspr; j++) genefam_topology_apply_spr_unrooted (current, false, &rng);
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
    char_vector labels = source->taxlabel;
    copy->taxlabel = new_char_vector (labels->nstrings);
    for (int i = 0; i < labels->nstrings; i++) {
      size_t length = strlen (labels->string[i]);
      size_t capacity = length > labels->nchars[i] ? length : labels->nchars[i];
      copy->taxlabel->string[i] = biomcmc_realloc (copy->taxlabel->string[i], capacity + 1);
      memcpy (copy->taxlabel->string[i], labels->string[i], length + 1);
      copy->taxlabel->nchars[i] = labels->nchars[i];
    }
    copy->taxlabel->next_avail = labels->next_avail;
  }
  return copy;
}

crpx_status
genefam_compare_topology_spaces (topology_space gene, topology_space species, bool rescale,
                                 double **output, int *length, bool *comparable)
{
  if (!output || !length || !comparable) return CRPX_ERROR_INVALID_ARGUMENT;
  *output = NULL;
  *length = 0;
  *comparable = false;
  if (!gene || !species || gene->ndistinct < 1 || species->ndistinct < 1 ||
      !gene->distinct || !gene->distinct[0] || !species->distinct || !species->distinct[0])
    return CRPX_ERROR_INVALID_ARGUMENT;
  topology working_gene = copy_topology_for_calculation (gene->distinct[0]);
  crpx_status status = collect_topology_scores (working_gene, species, rescale, output, length, comparable);
  del_topology (working_gene);
  return status;
}

static int
legacy_topology_result (crpx_status status, int length, bool comparable)
{
  if (status == CRPX_ERROR_INVALID_ARGUMENT) return 0;
  if (status != CRPX_OK)
    biomcmc_error ("Gene/species topology comparison failed: %s", crpx_status_string (status));
  if (!comparable)
    fprintf (stderr, "WARNING: one of the trees is too small, or they do not have enough species in common; setting whole spectrum to '-1'\n");
  return length;
}

int
genefam_module_treesignal_from_topology_spaces (topology_space gene, topology_space species, double **output)
{
  int length = 0;
  bool comparable = false;
  crpx_status status = genefam_compare_topology_spaces (gene, species, false, output, &length, &comparable);
  return legacy_topology_result (status, length, comparable);
}

int
genefam_module_treesignal_from_topology_spaces_rescale (topology_space gene, topology_space species, double **output)
{
  int length = 0;
  bool comparable = false;
  crpx_status status = genefam_compare_topology_spaces (gene, species, true, output, &length, &comparable);
  return legacy_topology_result (status, length, comparable);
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

crpx_status
genefam_compare_topology_spaces_pvalue (topology_space gene, topology_space species, int n_reps,
                                        double **output, int *length, bool *comparable)
{
  if (!output || !length || !comparable) return CRPX_ERROR_INVALID_ARGUMENT;
  *output = NULL;
  *length = 0;
  *comparable = false;
  if (!gene || !species || gene->ndistinct < 1 || species->ndistinct < 1 || n_reps < 0 ||
      !gene->distinct || !gene->distinct[0] || !species->distinct || !species->distinct[0])
    return CRPX_ERROR_INVALID_ARGUMENT;
  if (species->ndistinct > INT_MAX / (2 * NDISTS) ||
      (size_t) species->ndistinct > SIZE_MAX / (2 * NDISTS) / sizeof (double) ||
      n_reps > INT_MAX - (species->ndistinct - 1)) return CRPX_ERROR_OVERFLOW;

  double *observed = NULL, *values = NULL;
  int *pvalues = NULL, count = 0;
  bool valid;
  topology working_species = NULL, working_gene = copy_topology_for_calculation (gene->distinct[0]);
  crpx_status status = collect_topology_scores (working_gene, species, false, &observed, &count, &valid);
  if (status != CRPX_OK) goto done;

  values = malloc ((size_t) count * 2 * sizeof (*values));
  if (!values) { status = CRPX_ERROR_ALLOCATION; goto done; }
  if (!valid) {
    for (int i = 0; i < 2 * count; i++) values[i] = -1.;
  } else {
    pvalues = calloc ((size_t) count, sizeof (*pvalues));
    if (!pvalues) { status = CRPX_ERROR_ALLOCATION; goto done; }
    working_species = copy_topology_for_calculation (species->distinct[0]);
    double bounds[2 * NDISTS];
    for (int k = 0; k < NDISTS; k++) bounds[k] = bounds[k + NDISTS] = observed[k];
    for (int i = 1; i < species->ndistinct; i++) for (int k = 0; k < NDISTS; k++) {
      double value = observed[NDISTS * i + k];
      if (value < bounds[k]) bounds[k] = value;
      if (value > bounds[NDISTS + k]) bounds[NDISTS + k] = value;
    }

    status = update_randomized_distances (working_gene, working_species, species->ndistinct,
                                          observed, pvalues, n_reps, bounds);
    if (status != CRPX_OK) goto done;
    int samples = species->ndistinct - 1 + n_reps;
    for (int i = 0; i < count; i++) values[i] = (double) pvalues[i] / samples;

    /* Keep the legacy convention for metrics with a constant observed range. */
    for (int k = 0; k < NDISTS; k++)
      if (bounds[NDISTS + k] - bounds[k] < 0.00001) bounds[k] = -1.;
    for (int i = 0; i < species->ndistinct; i++) for (int k = 0; k < NDISTS; k++)
      values[count + NDISTS * i + k] = (observed[NDISTS * i + k] - bounds[k]) / (bounds[NDISTS + k] - bounds[k]);
  }
  *output = values;
  *length = 2 * count;
  *comparable = valid;
  values = NULL;
done:
  if (working_species) del_topology (working_species);
  del_topology (working_gene);
  free (pvalues);
  free (observed);
  free (values);
  return status;
}

int
genefam_module_treesignal_from_topology_spaces_pvalue (topology_space gene, topology_space species, int n_reps,
                                                     double **output)
{
  int length = 0;
  bool comparable = false;
  crpx_status status = genefam_compare_topology_spaces_pvalue (gene, species, n_reps, output, &length, &comparable);
  return legacy_topology_result (status, length, comparable);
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

static crpx_status
topology_pair_scores (topology gene, topology species, splitset workspace, double *scores)
{
  crpx_status status = genefam_reconcile_minima (gene, species);
  if (status == CRPX_OK) status = genefam_compare_gene_species_splits (gene, species, workspace);
  if (status != CRPX_OK) return status;
  scores[0] = (double) gene->rec->ndups;
  scores[1] = (double) gene->rec->nloss;
  scores[2] = (double) gene->rec->ndcos;
  scores[3] = (double) workspace->rf;
  scores[4] = (double) workspace->hdist;
  scores[5] = (double) workspace->spr + workspace->spr_extra;
  return CRPX_OK;
}

static crpx_status
collect_topology_scores (topology gene, topology_space species, bool rescale,
                          double **output, int *length, bool *comparable)
{
  topology first_reference = species->distinct[0];
  if (gene->nleaves < 2 || !first_reference->taxlabel ||
      first_reference->nleaves != first_reference->taxlabel->nstrings) return CRPX_ERROR_INVALID_ARGUMENT;
  for (int i = 0; i < species->ndistinct; i++)
    if (!species->distinct[i] || species->distinct[i]->nleaves != first_reference->nleaves)
      return CRPX_ERROR_INVALID_ARGUMENT;

  int scratch_size = gene->nleaves - 1;
  int largest_tree = gene->nleaves > first_reference->nleaves ? gene->nleaves : first_reference->nleaves;
  if (species->ndistinct > INT_MAX / NDISTS ||
      (size_t) species->ndistinct > SIZE_MAX / NDISTS / sizeof (double) ||
      scratch_size > INT_MAX / scratch_size ||
      first_reference->nleaves > (INT_MAX - largest_tree) / 2)
    return CRPX_ERROR_OVERFLOW;

  crpx_status status = genefam_prepare_comparison_map (gene, first_reference->taxlabel);
  if (status != CRPX_OK) return status;

  int count = species->ndistinct * NDISTS;
  double *values = malloc ((size_t) count * sizeof (*values));
  if (!values) return CRPX_ERROR_ALLOCATION;
  double maxdistance[NDISTS];
  splitset workspace = create_splitset_dSPR_genespecies (gene, first_reference);
  bool valid = calculate_max_distances (gene, maxdistance, workspace);
  if (!valid) {
    for (int i = 0; i < count; i++) values[i] = -1.;
  } else {
    for (int i = 0; i < species->ndistinct; i++) {
      double *scores = values + NDISTS * i;
      status = topology_pair_scores (gene, species->distinct[i], workspace, scores);
      if (status != CRPX_OK) break;
      if (rescale) for (int j = 0; j < NDISTS; j++) scores[j] /= maxdistance[j];
    }
  }
  del_splitset (workspace);
  if (status == CRPX_OK) {
    *output = values;
    *length = count;
    *comparable = valid;
  } else free (values);
  return status;
}

static crpx_status
update_randomized_distances (topology gene, topology species, int n_obs,
                             const double *observed, int *pvalues, int n_reps, double *bounds)
{
  crpx_rng_stream rng;
  genefam_init_tree_rng (&rng, 0);
  splitset workspace = create_splitset_dSPR_genespecies (gene, species);
  crpx_status status = CRPX_OK;

  for (int i = 0; i < n_reps; i++) {
    double scores[NDISTS];
    genefam_randomize_topology (gene, &rng);
    genefam_randomize_topology (species, &rng);
    status = topology_pair_scores (gene, species, workspace, scores);
    if (status != CRPX_OK) break;
    for (int j = 0; j < n_obs; j++) for (int k = 0; k < NDISTS; k++)
      if (observed[NDISTS * j + k] >= scores[k]) pvalues[NDISTS * j + k]++;
    for (int k = 0; k < NDISTS; k++) {
      if (bounds[k] > scores[k]) bounds[k] = scores[k];
      if (bounds[NDISTS + k] < scores[k]) bounds[NDISTS + k] = scores[k];
    }
  }
  del_splitset (workspace);
  return status;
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
  crpx_rng_stream rng;

  genefam_init_tree_rng (&rng, 0);
  strees = genefam_module_parse_newick_trees (splist_str, true);
  n_strees = strees->ndistinct;

  for (i=0; i < n_strees; i++) for (j = 0; j < n_copies; j++) {
    randtree = new_topology (strees->distinct[0]->nleaves);
    copy_topology_from_topology (randtree, strees->distinct[i]);
    randtree->taxlabel = strees->taxlabel; /* taxlabel is shared among all topologies */
    strees->taxlabel->ref_counter++;    /* since it is shared, it cannot be deleted if still in use */

    for (k = 0; k < n_spr; k++) genefam_topology_apply_spr_unrooted (randtree, false, &rng);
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
  crpx_rng_stream rng;

  if (n_leaves < 4) n_leaves = 4; 
  if (n_iter < 0) n_iter = 0; 
  if (!n_spr) n_spr = n_leaves - 3; 
  genefam_init_tree_rng (&rng, 0);
  split = new_splitset_dSPR (n_leaves);
  origtree = new_topology (n_leaves);
  randtree = new_topology (n_leaves);

  genefam_randomize_topology (randtree, &rng);
  s = topology_to_string_create_name (randtree, NULL); /* second parameter is vector with branch lengths */
  new_str_size = strlen (s) + 2; /* semicolon and terminating NUL */
  output_tree_string = (char*) biomcmc_malloc (new_str_size);
  snprintf (output_tree_string, new_str_size, "%s;", s);
  free (s);

  for (i=0; i < n_iter; i++) {
    copy_topology_from_topology (origtree, randtree);
    do {
      for (j = 0; j < n_spr; j++) genefam_topology_apply_spr_unrooted (randtree, false, &rng);
    } while (topology_is_equal_unrooted (origtree, randtree, split, false));
    /* add random tree to list (string) */
    size_t current_size = strlen (output_tree_string);
    s = topology_to_string_create_name (randtree, NULL);
    new_str_size = current_size + strlen (s) + 3; /* space, semicolon, NUL */
    output_tree_string = (char*) biomcmc_realloc (output_tree_string, new_str_size);
    snprintf (output_tree_string + current_size, new_str_size - current_size, " %s;", s);
    free (s);
  }

  del_topology (randtree);
  del_topology (origtree);
  del_splitset (split);

  return output_tree_string;
}

static crpx_status
report_comparison (crpx_global_t context, const char *metric, crpx_status status, bool comparable)
{
  if (!context) return status;
  if (status != CRPX_OK)
    crpx_logger_error (context, "%s failed: %s", metric, crpx_status_string (status));
  else if (!comparable)
    crpx_logger_warning (context, "Insufficient species or usable splits for %s; returning -1 scores", metric);
  else crpx_logger_info (context, "Calculated %s", metric);
  return status;
}

crpx_status
genefam_compare_topology_spaces_with_context (topology_space gene, topology_space species, int rescale,
                                             crpx_global_t context, double **output, int *length, int *comparable)
{
  bool eligible = false;
  crpx_status status = genefam_compare_topology_spaces (gene, species, rescale != 0, output, length, &eligible);
  if (comparable) *comparable = eligible;
  return report_comparison (context, "topology distances", status, eligible);
}

crpx_status
genefam_compare_topology_spaces_pvalue_with_context (topology_space gene, topology_space species, int n_reps,
                                                    crpx_global_t context, double **output, int *length,
                                                    int *comparable)
{
  if (n_reps <= 0) {
    if (output) *output = NULL;
    if (length) *length = 0;
    if (comparable) *comparable = 0;
    return report_comparison (context, "topology p-values", CRPX_ERROR_INVALID_ARGUMENT, false);
  }
  bool eligible = false;
  crpx_status status = genefam_compare_topology_spaces_pvalue (gene, species, n_reps, output, length, &eligible);
  if (comparable) *comparable = eligible;
  return report_comparison (context, "topology p-values", status, eligible);
}

crpx_status
genefam_compare_length_spaces_with_context (topology_space gene, topology_space species, const int *mapping,
                                           int normalize, crpx_global_t context, double **output, int *length)
{
  crpx_status status = genefam_compare_length_spaces (gene, species, mapping, normalize != 0, output, length);
  return report_comparison (context, "branch-length distances", status, true);
}
