/* Copyright (C) 2016-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */

#include "prob_distribution.h"
#include "random_number_internal.h"
#include <curupixa/prob_distribution.h>
#undef bool

#include <math.h>

void
biomcmc_discrete_gamma (double alpha, double beta, double *rate, int nrates)
{
  crpx_discrete_gamma (alpha, beta, rate, nrates > 0 ? (size_t) nrates : 0);
}

double
biomcmc_dexp_dt (double x, double lambda, double maximum, bool log_p)
{
  return crpx_dexp_dt (x, lambda, maximum, log_p);
}

double
biomcmc_pexp_dt (double x, double lambda, double maximum, bool log_p)
{
  return crpx_pexp_dt (x, lambda, maximum, log_p);
}

double
biomcmc_qexp_dt (double p, double lambda, double maximum, bool log_p)
{
  return crpx_qexp_dt (p, lambda, maximum, log_p);
}

double
biomcmc_dgamma (double x, double alpha, double beta, bool log_p)
{
  return crpx_dgamma (x, alpha, beta, log_p);
}

double
biomcmc_pgamma (double x, double alpha, double beta, bool log_p)
{
  return crpx_pgamma (x, alpha, beta, log_p);
}

double
biomcmc_qgamma (double p, double alpha, double beta, bool log_p)
{
  return crpx_qgamma (p, alpha, beta, log_p);
}

double
biomcmc_dnorm (double x, double mu, double sigma, bool log_p)
{
  return crpx_dnorm (x, mu, sigma, log_p);
}

double
biomcmc_pnorm (double x, double mu, double sigma, bool log_p)
{
  return crpx_pnorm (x, mu, sigma, log_p);
}

double
biomcmc_qnorm (double p, double mu, double sigma, bool log_p)
{
  return crpx_qnorm (p, mu, sigma, log_p);
}

double
biomcmc_dlnorm (double x, double meanlog, double sdlog, bool log_p)
{
  return crpx_dlnorm (x, meanlog, sdlog, log_p);
}

double
biomcmc_plnorm (double x, double meanlog, double sdlog, bool log_p)
{
  return crpx_plnorm (x, meanlog, sdlog, log_p);
}

double
biomcmc_qlnorm (double p, double meanlog, double sdlog, bool log_p)
{
  return crpx_qlnorm (p, meanlog, sdlog, log_p);
}

double
biomcmc_dpois (double x, double lambda, bool log_p)
{
  return crpx_dpois (x, lambda, log_p);
}

double
biomcmc_ppois (double x, double lambda, bool log_p)
{
  return crpx_ppois (x, lambda, log_p);
}

double
biomcmc_qpois (double p, double lambda, bool log_p)
{
  return crpx_qpois (p, lambda, log_p);
}

double
biomcmc_rng_gamma (double alpha, double beta)
{
  return crpx_rng_gamma (genefam_legacy_rng_stream (), alpha, beta);
}

double
biomcmc_rng_norm (double mu, double sigma)
{
  return crpx_rng_norm (genefam_legacy_rng_stream (), mu, sigma);
}

double
biomcmc_rng_lnorm (double meanlog, double sdlog)
{
  return crpx_rng_lnorm (genefam_legacy_rng_stream (), meanlog, sdlog);
}

double
biomcmc_rng_pois (double lambda)
{
  return crpx_rng_pois (genefam_legacy_rng_stream (), lambda);
}

double
biomcmc_lgammafn (double x, int *sign)
{
  return crpx_lgammafn (x, sign);
}

double
biomcmc_gammafn (double x)
{
  return crpx_gammafn (x);
}

double
biomcmc_log1p (double x)
{
  return crpx_log1p (x);
}

double
biomcmc_log1pmx (double x)
{
  return crpx_log1pmx (x);
}

double
biomcmc_expm1 (double x)
{
  return crpx_expm1 (x);
}

double
biomcmc_logspace_add (double logx, double logy)
{
  return crpx_logspace_add (logx, logy);
}

double
biomcmc_logspace_sub (double logx, double logy)
{
  return crpx_logspace_sub (logx, logy);
}

bool
biomcmc_isfinite (double x)
{
  return isfinite (x) != 0;
}

discrete_sample
new_discrete_sample_from_frequencies (double *prob, size_t size)
{
  discrete_sample sampler = NULL;
  crpx_discrete_sampler_new (prob, size, &sampler);
  return sampler;
}

void
del_discrete_sample (discrete_sample sampler)
{
  crpx_discrete_sampler_free (sampler);
}

size_t
biomcmc_rng_discrete (discrete_sample sampler)
{
  if (!sampler) return SIZE_MAX;
  if (crpx_discrete_sampler_size (sampler) == 1) return 0;
  size_t index;
  crpx_status status = crpx_discrete_sampler_sample (sampler, genefam_legacy_rng_stream (), &index);
  return status == CRPX_OK ? index : SIZE_MAX;
}

double
biomcmc_discrete_sample_pdf (discrete_sample sampler, size_t index)
{
  if (sampler && index >= crpx_discrete_sampler_size (sampler)) return 0.;
  double value;
  crpx_status status = crpx_discrete_sampler_pdf (sampler, index, &value);
  return status == CRPX_OK ? value : NAN;
}
