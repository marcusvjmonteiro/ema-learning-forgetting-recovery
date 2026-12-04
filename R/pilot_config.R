# Pilot configuration (Sprint 3). Frozen at tag pilot-v1; thresholds below are the registered ones (OSF section 7-8).
# Nothing here may be edited after the pilot has been run.

PILOT <- list(
  master_seed = 20261204L,
  N = 100L, T = 100L, dt = 1,
  # data-generating values: frequent consequences, low noise (no misclassification, no missingness)
  mu_alpha = 1.0, tau_alpha = 0.25, delta_dt = 0.5, tau_logdelta = 0.5, rho = 0,
  beta = -0.5, tau_beta = 0.2, kappa = 0.7,
  R = 200L,
  # arm 1 = single lag ("paired"); arm 2 = lag diversity, schemes rotate over replications
  arms = list(
    arm1 = list(cell_id = 1L, schemes = "paired", T = 100L),
    arm2 = list(cell_id = 2L, schemes = c("jitter", "twolag", "fixed"), T = c(jitter = 100L, twolag = 70L, fixed = 100L))
  ),
  methods = c("M3", "C1", "C2", "C3"),
  c3_lags = 3L,
  fit = list(chains = 4L, iter_warmup = 1000L, iter_sampling = 1000L, adapt_delta = 0.95),
  prior_dt_guess = 0.5  # delta*dt guess used in the mu_logdelta prior mean (default_priors)
)

# Mini-pilot: same code path on small data, only to check the pipeline. Not an analysis.
MINI <- modifyList(PILOT, list(N = 30L, T = 40L, R = 2L,
  arms = list(arm1 = list(cell_id = 101L, schemes = "paired", T = 40L),
              arm2 = list(cell_id = 102L, schemes = c("jitter", "twolag", "fixed"), T = c(jitter = 40L, twolag = 28L, fixed = 40L))),
  fit = list(chains = 2L, iter_warmup = 300L, iter_sampling = 300L, adapt_delta = 0.9)))

# Registered thresholds (pilot)
CRIT <- list(bias_logdelta = 0.10, relbias_alpha = 0.10, cover_lo = 0.90, cover_hi = 0.98, conv_min = 0.95,
             spearman_min = 0.70, sd_ratio_min = 2, sd_ratio_share = 0.90, ridge_cor_min = 0.5, c1_relbias = 0.10)
