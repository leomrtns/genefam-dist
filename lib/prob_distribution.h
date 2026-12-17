/* Copyright (C) 2016-2026 Leonardo de Oliveira Martins
 * SPDX-License-Identifier: MIT */

#ifndef _biomcmc_prob_distribution_h_
#define _biomcmc_prob_distribution_h_

#include "lowlevel.h"
#include "random_number.h"

/* Legacy entry points for Curupixa's probability distributions. Gamma uses
 * shape alpha and rate beta. The p functions return lower-tail probabilities.
 * log_p requests log output for d/p and log input for q. */
void biomcmc_discrete_gamma (double alpha, double beta, double *rate, int nrates);

double biomcmc_dexp_dt (double x, double lambda, double maximum, bool log_p);
double biomcmc_pexp_dt (double x, double lambda, double maximum, bool log_p);
double biomcmc_qexp_dt (double p, double lambda, double maximum, bool log_p);

double biomcmc_dgamma (double x, double alpha, double beta, bool log_p);
double biomcmc_pgamma (double x, double alpha, double beta, bool log_p);
double biomcmc_qgamma (double p, double alpha, double beta, bool log_p);

double biomcmc_dnorm (double x, double mu, double sigma, bool log_p);
double biomcmc_pnorm (double x, double mu, double sigma, bool log_p);
double biomcmc_qnorm (double p, double mu, double sigma, bool log_p);

double biomcmc_dlnorm (double x, double meanlog, double sdlog, bool log_p);
double biomcmc_plnorm (double x, double meanlog, double sdlog, bool log_p);
double biomcmc_qlnorm (double p, double meanlog, double sdlog, bool log_p);

double biomcmc_dpois (double x, double lambda, bool log_p);
double biomcmc_ppois (double x, double lambda, bool log_p);
double biomcmc_qpois (double p, double lambda, bool log_p);

double biomcmc_rng_gamma (double alpha, double beta);
double biomcmc_rng_norm (double mu, double sigma);
double biomcmc_rng_lnorm (double meanlog, double sdlog);
double biomcmc_rng_pois (double lambda);

double biomcmc_lgammafn (double x, int *sign);
double biomcmc_gammafn (double x);
double biomcmc_log1p (double x);
double biomcmc_log1pmx (double x);
double biomcmc_expm1 (double x);
double biomcmc_logspace_add (double logx, double logy);
double biomcmc_logspace_sub (double logx, double logy);
bool biomcmc_isfinite (double x);

/* Samplers own their tables. Construction returns NULL on failure. Draws
 * return an index or SIZE_MAX on failure. Use the destructor to free a sampler. */
typedef struct crpx_discrete_sampler_struct *discrete_sample;
discrete_sample new_discrete_sample_from_frequencies (double *prob, size_t size);
void del_discrete_sample (discrete_sample sampler);
size_t biomcmc_rng_discrete (discrete_sample sampler);
double biomcmc_discrete_sample_pdf (discrete_sample sampler, size_t index);

#endif
