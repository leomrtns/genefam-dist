/* Copyright (C) 2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT
 */

#ifndef GENEFAM_RANDOM_NUMBER_INTERNAL_H
#define GENEFAM_RANDOM_NUMBER_INTERNAL_H

#include <curupixa/random_stream.h>

/* These legacy entry points share the stream initialized by their caller. */
crpx_rng_stream *genefam_legacy_rng_stream (void);

#endif
