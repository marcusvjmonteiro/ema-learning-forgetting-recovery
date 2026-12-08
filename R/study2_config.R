# Study 2 configuration (pre-registration estudo2/preregistro_estudo2.md, added to OSF registration
# 10.17605/OSF.IO/SMZTQ as RQ4 by Amendment 4). Frozen at tag study2-v1 together with the rest of the code;
# nothing here may be edited after the first Study 2 replication is fitted.
# Reuses the pilot engine (R/pilot.R): each scheme is an "arm" with its own cell_id, so datasets are
# independent across schemes, with one stream per (scheme, replication) from master seed 20261208.

STUDY2 <- list(
  master_seed = 20261208L,
  N = 100L, T = 100L, dt = 1,
  # generating values: identical to the Study 1 pilot (preregistration section 3.1)
  mu_alpha = 1.0, tau_alpha = 0.25, delta_dt = 0.5, tau_logdelta = 0.5, rho = 0,
  beta = -0.5, tau_beta = 0.2, kappa = 0.7,
  R = 100L,
  # section 3.2: the four schemes, matched at about 100 signals per person.
  # T_reg = 61 for the schemes with an extra probe (calibrate_T in estudo2/fisher_info_schemes.py).
  arms = list(
    fixed     = list(cell_id = 21L, schemes = "fixed",     T = 100L),
    random    = list(cell_id = 22L, schemes = "random",    T = 100L),
    twolag    = list(cell_id = 23L, schemes = "twolag",    T = 61L),
    eventcont = list(cell_id = 24L, schemes = "eventcont", T = 61L)
  ),
  methods = "M3",
  # section 5: 4 chains, warmup 1000, sampling 2000, adapt_delta 0.95
  fit = list(chains = 4L, iter_warmup = 1000L, iter_sampling = 2000L, adapt_delta = 0.95),
  prior_dt_guess = 0.5
)

# Technical check (section 5): 2 replications per scheme with reduced N and T, as the Study 1 mini-pilot.
# Tests the pipeline only; its fits are not analysed and not reported as results. Own cell_ids.
STUDY2_CHECK <- modifyList(STUDY2, list(N = 30L, R = 2L,
  fit = list(chains = 2L, iter_warmup = 300L, iter_sampling = 300L, adapt_delta = 0.9)))
STUDY2_CHECK$arms <- list(
  fixed     = list(cell_id = 121L, schemes = "fixed",     T = 40L),
  random    = list(cell_id = 122L, schemes = "random",    T = 40L),
  twolag    = list(cell_id = 123L, schemes = "twolag",    T = 25L),
  eventcont = list(cell_id = 124L, schemes = "eventcont", T = 25L))

# Registered decision constants (section 7)
STUDY2_CRIT <- list(z = 1.96, spearman_ceiling = 0.70)
