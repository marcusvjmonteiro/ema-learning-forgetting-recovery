# Study 2 runner. Usage: Rscript run_study2.R <check|study2|check2b|study2b|check2c|study2c|checkrho0|rho0s2|rho0s2b> [rep_from rep_to]
# check2c / study2c: third exploratory cell (high load; R/study2c_config.R; specification estudo2/celula3_exploratoria.md).
# check2d / study2d: fourth exploratory cell (tau_alpha = 0.5; R/study2d_config.R; specification estudo2/celula4_tau_alpha.md).
# checkrho0 / rho0s2 / rho0s2b: refit of the Study 2 (reps 1-50) and Study 2b datasets with rho fixed at 0
#   (R/refit_rho0_config.R; stan/m3_hier_r1_rs_rho0.stan; specification estudo2/reajuste_rho0.md).
# check2b / study2b: the second, exploratory cell (T = 300; R/study2b_config.R; specification estudo2/celula2_exploratoria.md).
# check  : technical check (pre-registration section 5): 2 replications per scheme, N = 30, reduced T, short chains.
#          Pipeline test only; not analysed, not reported. Output: results/study2_check
# study2 : the registered run, R = 100 per scheme (fixed, random, twolag, eventcont), M3 only. Resumable (existing
#          files are skipped). Output: results/study2
# Computational knob (environment): P2_THREADS = threads_per_chain for M3 reduce_sum (default 1; computational only).
# Warmup, sampling and adapt_delta are the registered ones and are NOT overridable here.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "check"
for (f in c("m3_generator.R", "stan_data.R", "fit_models.R", "pilot.R", "study2_config.R", "study2b_config.R", "study2c_config.R", "study2d_config.R", "refit_rho0_config.R")) source(file.path("R", f))
suppressPackageStartupMessages(library(cmdstanr))
thr <- Sys.getenv("P2_THREADS", "")
cfg <- switch(mode, check = STUDY2_CHECK, study2 = STUDY2, check2b = STUDY2B_CHECK, study2b = STUDY2B,
              check2c = STUDY2C_CHECK, study2c = STUDY2C, check2d = STUDY2D_CHECK, study2d = STUDY2D, checkrho0 = RHO0_CHECK, rho0s2 = RHO0_S2, rho0s2b = RHO0_S2B,
              stop("mode must be check, study2, check2b, study2b, check2c, study2c, check2d, study2d, checkrho0, rho0s2 or rho0s2b"))
is_rho0 <- mode %in% c("checkrho0", "rho0s2", "rho0s2b")
if (nzchar(thr)) { x <- as.integer(thr); if (is.na(x) || x < 1L) stop("P2_THREADS must be a positive integer"); cfg$fit$threads_per_chain <- x }
rf <- if (length(args) >= 3) as.integer(args[2]) else 1L
rt <- if (length(args) >= 3) as.integer(args[3]) else cfg$R
stopifnot(rf >= 1L, rt <= cfg$R, rf <= rt)
out <- file.path("results", switch(mode, check = "study2_check", study2 = "study2", check2b = "study2b_check", study2b = "study2b",
                                    check2c = "study2c_check", study2c = "study2c", check2d = "study2d_check", study2d = "study2d", checkrho0 = "rho0_check",
                                    rho0s2 = "rho0_study2", rho0s2b = "rho0_study2b"))
cat(sprintf("[run_study2] mode=%s reps %d..%d fit: %s -> %s\n", mode, rf, rt,
            paste(names(cfg$fit), unlist(cfg$fit), sep = "=", collapse = " "), out))
mods <- compile_models("stan", m3_file = "m3_hier_r1_rs.stan")
if (is_rho0) {
  # rho0 refit: swap in the rho-free model (same reduce_sum form, so grainsize and threads apply unchanged) and drop rho
  # from the population parameters used by the convergence rules. R/fit_models.R itself is not edited.
  dest <- dirname(mods$m3$stan_file()); file.copy(file.path("stan", "m3_hier_r1_rs_rho0.stan"), dest, overwrite = TRUE)
  native <- Sys.getenv("P2_NATIVE", "1") != "0"
  cpp <- if (native) list(STAN_NO_RANGE_CHECKS = "true", CXXFLAGS_OPTIM = "-O3 -march=native -mtune=native") else list()
  mods$m3 <- cmdstan_model(file.path(dest, "m3_hier_r1_rs_rho0.stan"), quiet = TRUE, cpp_options = c(cpp, list(stan_threads = TRUE)))
  POP_PARS <- setdiff(POP_PARS, "rho")
}
run_pilot(cfg, out, rf, rt, mods)
if (mode %in% c("check", "check2b", "check2c", "check2d", "checkrho0")) {
  d <- do.call(rbind, lapply(list.files(out, full.names = TRUE, pattern = "csv$"), read.csv))
  cat("\nTechnical check: pipeline OK if no 'fit_failed' rows and every scheme has files.\n")
  print(table(d$arm[!duplicated(d[, c("arm", "rep")])])); print(table(d$estimand == "fit_failed"))
  print(aggregate(n_signals ~ arm, d[!duplicated(d[, c("arm", "rep")]), ], mean))
  print(unique(d$error[nzchar(d$error)]))
}
