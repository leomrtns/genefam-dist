/* Copyright (C) 2009–2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 */

#ifndef _biomcmc_random_number_h_
#define _biomcmc_random_number_h_

#include "lowlevel.h"

typedef struct biomcmc_rng_struct *biomcmc_rng;

/* Legacy standalone C entry points use this caller-managed stream. Concurrent
 * work should use the explicit streams in the context API. */
extern biomcmc_rng biomcmc_random_number;

/* A zero seed requests a fresh seed. Nonzero seeds are reproducible with
 * Curupixa and produce different sequences from the historical generator. */
void biomcmc_random_number_init (unsigned long long int seed);
void biomcmc_random_number_finalize (void);

/* Create an independent stream, or create one and make it current. */
biomcmc_rng new_biomcmc_rng (unsigned long long int seed, int stream_number);
biomcmc_rng new_biomcmc_rng_from_seed (unsigned long long int seed, int stream_number);
void del_biomcmc_rng (biomcmc_rng rng);
unsigned long long int biomcmc_rng_get_initial_seed (void);

/* Both historical names draw a standard normal variate. */
double biomcmc_rng_snorm32 (void);
double biomcmc_rng_snorm (void);

/* Draw from [0, 1], (0, 1], or the integers [0, n), as named. */
double biomcmc_rng_unif (void);
double biomcmc_rng_unif_pos (void);
uint64_t biomcmc_rng_unif_int64 (uint64_t n);
double biomcmc_rng_unif32 (void);
double biomcmc_rng_unif_pos32 (void);
uint32_t biomcmc_rng_unif_int (uint32_t n);

uint64_t biomcmc_rng_get (void);
double biomcmc_rng_get_52 (void);
uint32_t biomcmc_rng_get_32 (void);

void biomcmc_get_time (int *time);
double biomcmc_elapsed_time (int *now, int *past);

#endif
