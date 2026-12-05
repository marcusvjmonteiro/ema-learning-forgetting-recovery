# Efficiency experiments (Sprint 3 pre-pilot). Not part of the registered pipeline: nothing here changes
# priors, thresholds, data-generating values or the convergence rule. Outputs go to results/efficiency (git-ignored).
for (f in c("m3_generator.R", "stan_data.R", "fit_models.R", "pilot_config.R", "pilot.R")) source(file.path("R", f))
suppressPackageStartupMessages({ library(cmdstanr); library(posterior) })

EFF_DIR <- file.path("results", "efficiency")
dir.create(file.path(EFF_DIR, "data"), recursive = TRUE, showWarnings = FALSE)
dir.create(file.path(EFF_DIR, "fits"), recursive = TRUE, showWarnings = FALSE)

# Same data and seed as run_pilot.R benchmark (run_replication): sim_arm(PILOT, arm, rep) and rep_seed(PILOT, cell, rep).
bench_data <- function(arm_name, rep, cfg = PILOT) {
  f <- file.path(EFF_DIR, "data", sprintf("%s_rep%d.rds", arm_name, rep))
  if (file.exists(f)) return(readRDS(f))
  arm <- cfg$arms[[arm_name]]
  sm <- sim_arm(cfg, arm, rep)
  out <- list(arm = arm_name, rep = rep, scheme = sm$scheme, seed = rep_seed(cfg, arm$cell_id, rep),
              sd_m3 = build_stan_data_m3(sm$panel, default_priors(cfg$dt, cfg$prior_dt_guess)),
              panel = sm$panel)
  saveRDS(out, f)
  out
}

# Compile a Stan file from stan/ in a path without spaces (as compile_models does). cpp_options passed through.
compile_variant <- function(file, cpp_options = list(), suffix = "", force = FALSE, ...) {
  dest <- file.path(tempdir(), paste0("p2_eff", suffix)); dir.create(dest, showWarnings = FALSE, recursive = TRUE)
  file.copy(file.path("stan", file), file.path(dest, file), overwrite = TRUE)
  cmdstan_model(file.path(dest, file), cpp_options = cpp_options, force_recompile = force, quiet = TRUE, ...)
}

# Gradient time printed by CmdStan at the start of each chain ("Gradient evaluation took X seconds").
grad_times <- function(fit) {
  out <- tryCatch(fit$output(), error = function(e) NULL)
  if (is.null(out)) return(NA_real_)
  txt <- unlist(lapply(seq_along(out), function(i) out[[i]]))
  x <- regmatches(txt, regexpr("Gradient evaluation took [0-9.eE-]+ seconds", txt))
  as.numeric(gsub("[^0-9.eE-]", "", sub("Gradient evaluation took ", "", sub(" seconds", "", x))))
}

# Per-parameter diagnostics for the population parameters + sampler diagnostics. One row per parameter.
diag_fit <- function(fit, wall_s, variant, d, pars = POP_PARS) {
  s <- fit$summary(pars, mean = mean, sd = sd, rhat = posterior::rhat, ess_bulk = posterior::ess_bulk,
                   ess_tail = posterior::ess_tail)
  sdg <- posterior::as_draws_df(fit$sampler_diagnostics())
  md <- fit$metadata()
  mtd <- md$max_treedepth
  n_draws <- md$iter_sampling * fit$num_chains()
  cr <- convergence_report(fit, pars)
  tm <- fit$time()
  gt <- grad_times(fit)
  # time per leapfrog step (~ one gradient) in the sampling phase, averaged over chains
  lf <- tapply(sdg$n_leapfrog__, sdg$.chain, sum)
  ms_per_leapfrog <- 1000 * mean(tm$chains$sampling / lf[as.character(tm$chains$chain_id)])
  data.frame(variant = variant, arm = d$arm, rep = d$rep, scheme = d$scheme, M = d$sd_m3$M,
             par = s$variable, mean = s$mean, sd = s$sd, rhat = s$rhat, ess_bulk = s$ess_bulk, ess_tail = s$ess_tail,
             n_div = sum(sdg$divergent__), frac_div = sum(sdg$divergent__) / n_draws,
             max_treedepth = mtd, n_td_sat = sum(sdg$treedepth__ >= mtd), frac_td_sat = mean(sdg$treedepth__ >= mtd),
             mean_treedepth = mean(sdg$treedepth__), mean_leapfrog = mean(sdg$n_leapfrog__),
             stepsize = mean(tapply(sdg$stepsize__, sdg$.chain, mean)),
             iter_warmup = md$iter_warmup, iter_sampling = md$iter_sampling, chains = fit$num_chains(),
             wall_s = wall_s, chain_total_max_s = max(tm$chains$total), chain_warmup_mean_s = mean(tm$chains$warmup),
             chain_sampling_mean_s = mean(tm$chains$sampling), grad_ms = 1000 * mean(gt, na.rm = TRUE), ms_per_leapfrog = ms_per_leapfrog,
             min_ess_bulk_per_min = min(s$ess_bulk) / (wall_s / 60),
             converged = cr$converged,
             # Amendment 1: location parameters only (mu_beta, mu_alpha, mu_logdelta) + divergence rule; same formula as R/pilot.R
             converged_loc = with(s[s$variable %in% c("mu_beta", "mu_alpha", "mu_logdelta"), ],
                                  all(rhat <= 1.01) && all(ess_bulk >= 400) && all(ess_tail >= 400)) && cr$frac_div <= 0.005,
             stringsAsFactors = FALSE)
}

# Run one variant on one benchmark dataset; idempotent (skips if the result file exists).
run_variant <- function(variant, mod, d, data = d$sd_m3, chains = 4L, parallel_chains = 4L, iter_warmup = 1000L,
                        iter_sampling = 1000L, adapt_delta = 0.95, max_treedepth = 10L, pars = POP_PARS, ...) {
  f <- file.path(EFF_DIR, "fits", sprintf("%s__%s_rep%d.csv", variant, d$arm, d$rep))
  if (file.exists(f)) return(read.csv(f, stringsAsFactors = FALSE))
  odir <- file.path(tempdir(), "csv", variant); dir.create(odir, recursive = TRUE, showWarnings = FALSE)
  t0 <- Sys.time()
  fit <- mod$sample(data = data, chains = chains, parallel_chains = parallel_chains, iter_warmup = iter_warmup,
                    iter_sampling = iter_sampling, seed = d$seed, adapt_delta = adapt_delta,
                    max_treedepth = max_treedepth, refresh = 0, show_messages = FALSE, output_dir = odir, ...)
  wall <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  res <- diag_fit(fit, wall, variant, d, pars)
  write.csv(res, paste0(f, ".tmp"), row.names = FALSE); file.rename(paste0(f, ".tmp"), f)
  unlink(fit$output_files())
  cat(sprintf("[%s] %-14s %s rep%d (%s): %.1f min, conv=%s/loc=%s, min ESS bulk %.0f (%s), max Rhat %.3f, div %d, td-sat %d, grad %.2f ms\n",
              format(Sys.time(), "%H:%M:%S"), variant, d$arm, d$rep, d$scheme, wall / 60, res$converged[1], res$converged_loc[1],
              min(res$ess_bulk), res$par[which.min(res$ess_bulk)], max(res$rhat), res$n_div[1], res$n_td_sat[1], res$grad_ms[1]))
  res
}
