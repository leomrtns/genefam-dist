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

/*! \file genefam_dist.h 
 *  \brief biomcmc library interface to external programs, specific to genefam_dist repo.
 *
 *  The idea is for genefam_dist is to be general for several sofware, including treesignal but also parallel projects by
 *  leomrtns. This library started as a branching from the biomcmc library (from the guenomu software)
 */

#ifndef _genefam_dist_h_
#define _genefam_dist_h_

#include "topology_space.h"
#include "topology_mrca.h"
#include "topology_build.h"
#include "prob_distribution.h" 
#include "nexus_common.h" // opaque library called by alignment.c, but should also be visible to other progs 

#ifdef THESE_ARE_COMMENTS
#include "lowlevel.h" // called by bipartition.h, hashtable.h, random_number.h, topology_common.h etc
#include "hashtable.h"    // called by alignment.h topology_space.h common.h 
#include "bipartition.h"  // called by topology_common.h
#include "topology_common.h" // called by topology_mrca.h, topology_build.h and topology_splitset.h
#include "topology_splitset.h" // called by topology_space.h
#include "random_number_gen.h" // called by random_number.h
#include "random_number.h"   // called by topology_build.h
#include "empirical_frequency.h" // called by topology_mrca.h, nexus_common.h  and alignment.h 
#endif // of THESE_ARE_COMMENTS

/*! \brief Parse one or more Newick trees into an owning native tree-space object. */
topology_space genefam_module_parse_newick_trees (const char *treelist_string, bool use_root_location);

/*! \brief Length distances on the common induced taxon set (patristic RMS, weighted RF, KF).
 * Missing lengths or fewer than two shared taxa return zero. Normalization divides
 * each matrix by its mean pair distance and each split vector by total edge
 * length; an all-zero matrix or tree is left at zero. */
int genefam_module_treesignal_lengths (topology_space gene, topology_space species, bool normalize, double **output);
/*! Compare in gene-copy coordinates after expanding mapped species tips into
 * zero-length polytomies. Mapping is indexed by gene leaf ID and contains
 * species leaf IDs or -1 for omitted gene tips. At least two mapped species
 * are required. The output layout and normalization match the ordinary API. */
int genefam_module_treesignal_lengths_mapped (topology_space gene, topology_space species, const int *mapping,
                                              bool normalize, double **output);
/*! \brief Generate exactly count native reference trees, with unit unrooted edge lengths. */
topology_space genefam_module_generate_tree_space (int nleaves, int count, int nspr, unsigned long long seed);

/*! \brief Calculate unnormalized distances from already-parsed native tree spaces. */
int genefam_module_treesignal_from_topology_spaces (topology_space genetree, topology_space sptree, double **output_distances);
/*! \brief Calculate theoretically rescaled distances from already-parsed native tree spaces. */
int genefam_module_treesignal_from_topology_spaces_rescale (topology_space genetree, topology_space sptree, double **output_distances);
/*! \brief Calculate p-values from already-parsed native tree spaces without changing their topologies. */
int genefam_module_treesignal_from_topology_spaces_pvalue (topology_space genetree, topology_space sptree, int n_reps, double **output_distances);

/* Legacy string-based API. These compatibility functions parse Newick input on
 * every call and then delegate to the native topology-space API above. New code
 * should retain topology_space objects and use the functions above instead. */
/*! \brief given a gene tree and a group of species trees, both in newick format, return the spectrum of unnormalized distances */
int genefam_module_treesignal_fromtrees (const char *gtree_str, const char *splist_str, double **output_distances);
/*! \brief given a gene tree and a group of species trees, both in newick format, return the spectrum of rescaled distances */
int genefam_module_treesignal_fromtrees_rescale (const char *gtree_str, const char *splist_str, double **output_distances);
/*! \brief given a gene tree and a group of species trees, both in newick format, return frequencies of random sptrees with distances smaller than group */
int genefam_module_treesignal_fromtrees_pvalue (const char *gtree_str, const char *splist_str, int n_reps, double **output_distances);
/*! \brief given set of trees, return trees with SPR neighbours (as newick string). Useful for generating reference sptrees */
char* genefam_module_randomise_trees_with_spr (const char *splist_str, int n_copies, int n_spr);
/*! \brief generate a set of trees (as newick string), all separated from previous one by a number of SPR moves */
char* genefam_module_generate_spr_trees (int n_leaves, int n_iter, int n_spr);

#endif
