/* Copyright (C) 2009–2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 */

#include "random_number.h"
#include "random_number_internal.h"
#include <curupixa/global/hash_functions.h>
#include <curupixa/prob_distribution.h>

struct biomcmc_rng_struct {
  crpx_rng_stream stream;
};

biomcmc_rng biomcmc_random_number;

crpx_rng_stream *
genefam_legacy_rng_stream (void)
{
  if (!biomcmc_random_number) biomcmc_error ("Random number stream is not initialized");
  return &biomcmc_random_number->stream;
}

void
biomcmc_random_number_init (unsigned long long int seed)
{
  if (biomcmc_random_number) biomcmc_error ("Random number stream is already initialized");
  if (!seed) seed = biomcmc_rng_get_initial_seed ();
  biomcmc_random_number = new_biomcmc_rng (seed, 0);
}

void
biomcmc_random_number_finalize (void)
{
  del_biomcmc_rng (biomcmc_random_number);
}

biomcmc_rng
new_biomcmc_rng (unsigned long long int seed, int stream_number)
{
  biomcmc_rng rng = biomcmc_malloc (sizeof (*rng));
  crpx_rng_stream_init (&rng->stream, seed, (uint64_t)stream_number);
  return rng;
}

biomcmc_rng
new_biomcmc_rng_from_seed (unsigned long long int seed, int stream_number)
{
  biomcmc_random_number = new_biomcmc_rng (seed, stream_number);
  return biomcmc_random_number;
}

void
del_biomcmc_rng (biomcmc_rng rng)
{
  if (rng == biomcmc_random_number) biomcmc_random_number = NULL;
  free (rng);
}

unsigned long long int
biomcmc_rng_get_initial_seed (void)
{
  uint64_t seed = 0;
  if (crpx_generate_bytesized_random_seeds_from_cpu (NULL, &seed, sizeof (seed)) == sizeof (seed) && seed)
    return seed;

  int now[2];
  biomcmc_get_time (now);
  seed = ((uint64_t)(uint32_t)now[0] << 32) | (uint32_t)now[1];
  seed ^= (uint64_t)getpid ();
  return seed ? seed : 1;
}

uint64_t
biomcmc_rng_get (void)
{
  return crpx_rng_stream_next (genefam_legacy_rng_stream ());
}

uint32_t
biomcmc_rng_get_32 (void)
{
  return (uint32_t)biomcmc_rng_get ();
}

double
biomcmc_rng_get_52 (void)
{
  return (double)(biomcmc_rng_get () >> 12);
}

uint64_t
biomcmc_rng_unif_int64 (uint64_t n)
{
  uint64_t value = 0;
  crpx_status status = crpx_rng_stream_range (genefam_legacy_rng_stream (), n, &value);
  if (status != CRPX_OK) biomcmc_error ("Cannot draw a random integer: %s", crpx_status_string (status));
  return value;
}

uint32_t
biomcmc_rng_unif_int (uint32_t n)
{
  return (uint32_t)biomcmc_rng_unif_int64 (n);
}

double
biomcmc_rng_unif32 (void)
{
  return biomcmc_rng_get_32 () / (double)UINT32_MAX;
}

double
biomcmc_rng_unif (void)
{
  return biomcmc_rng_get_52 () / 4503599627370495.0;
}

double
biomcmc_rng_unif_pos32 (void)
{
  double value;
  do { value = biomcmc_rng_unif32 (); } while (value == 0.);
  return value;
}

double
biomcmc_rng_unif_pos (void)
{
  double value;
  do { value = biomcmc_rng_unif (); } while (value == 0.);
  return value;
}

double
biomcmc_rng_snorm (void)
{
  return crpx_rng_norm (genefam_legacy_rng_stream (), 0., 1.);
}

double
biomcmc_rng_snorm32 (void)
{
  return biomcmc_rng_snorm ();
}

void
biomcmc_get_time (int *time)
{
#if _POSIX_TIMERS > 0
  struct timespec now;
  clock_gettime (CLOCK_REALTIME, &now);
  time[1] = now.tv_nsec;
#else
  struct timeval now;
  gettimeofday (&now, NULL);
  time[1] = now.tv_usec;
#endif
  time[0] = now.tv_sec;
}

#ifdef _POSIX_TIMERS
#define TIMEWARP 1e9
#else
#define TIMEWARP 1e6
#endif

double
biomcmc_elapsed_time (int *now, int *past)
{
  if (now[1] < past[1])
    return ((past[1] + TIMEWARP - now[1]) / TIMEWARP) - 1. + (double)(now[0] - past[0]);
  return (now[1] - past[1]) / TIMEWARP + (double)(now[0] - past[0]);
}
