/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */

#ifndef GENEFAM_CONTEXT_H
#define GENEFAM_CONTEXT_H

/* Curupixá's runtime header can introduce the standard bool macro before
 * genefam-dist declares its historical unsigned-char bool typedef. */
#ifdef bool
#pragma push_macro("bool")
#pragma push_macro("true")
#pragma push_macro("false")
#undef bool
#undef true
#undef false
#include "genefam_dist.h"
#pragma pop_macro("false")
#pragma pop_macro("true")
#pragma pop_macro("bool")
#else
#include "genefam_dist.h"
#endif

#include <curupixa/status.h>
#include <curupixa/global/context_types.h>

/* Pass parsed tree spaces. A non-NULL context is borrowed for the duration of
 * the call and receives diagnostics at its configured log level. NULL
 * suppresses those diagnostics.
 *
 * Output and length are required. When both are supplied, any failure leaves
 * *output NULL and *length zero. On CRPX_OK the caller owns *output and frees
 * it with free(); *length is the number of doubles. Invalid arguments, missing
 * data and Curupixá failures return status codes. Historical allocations in
 * the topology copy and approximate SPR workspace may still terminate the
 * process on out-of-memory errors.
 */

/* Six topology scores per stored reference, on the raw or rescaled scale.
 * Insufficient coverage returns CRPX_OK and a vector of -1 values.
 * If supplied, comparable is set to 1 for a usable comparison and 0 otherwise.
 */
crpx_status genefam_compare_topology_spaces_with_context (topology_space gene, topology_space species,
                                                         int rescale, crpx_global_t context, double **output,
                                                         int *length, int *comparable);

/* P-values followed by the empirically rescaled scores. The number of random
 * comparisons, n_reps, must be positive. Uses the same coverage convention.
 */
crpx_status genefam_compare_topology_spaces_pvalue_with_context (topology_space gene, topology_space species,
                                                                int n_reps, crpx_global_t context, double **output,
                                                                int *length, int *comparable);

/* Patristic RMS, weighted RF, and Kuhner–Felsenstein scores per reference.
 * A NULL mapping uses exact labels. Otherwise, mapping contains one species
 * leaf ID per gene leaf in native order. Use -1 to omit a gene leaf. The
 * reference expands to gene-copy coordinates. A nonzero normalize scales the
 * path matrices by their means and the split lengths by their induced totals.
 */
crpx_status genefam_compare_length_spaces_with_context (topology_space gene, topology_space species,
                                                       const int *mapping, int normalize, crpx_global_t context,
                                                       double **output, int *length);

#endif
