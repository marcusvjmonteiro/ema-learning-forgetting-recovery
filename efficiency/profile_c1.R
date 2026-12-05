# Profile of C1 (lagged_logit_hier.stan, K = 1) on the benchmark data: where do the minutes go?
# Decomposes wall time into compilation, data transfer (JSON), sampler (warmup/sampling per chain), CSV read-back,
# and reports gradient time, leapfrogs per iteration and tree depth. Compares compile flags.
# Usage: Rscript efficiency/profile_c1.R   -> results/efficiency/profile_c1.csv
source(file.path("efficiency", "common.R"))

c1_data <- function(d) {
  sd_ <- build_stan_data_lag(d$panel, K = 1L)
  if (d$arm == "arm1") { pos <- ave(seq_len(sd_$M), sd_$pid, FUN = seq_along); sd_$X[, 1] <- sd_$X[, 1] * as.numeric(pos %% 2 == 0) }
  sd_
}

flag_sets <- list(
  default = list(),                                                     # CmdStan default: -O3, generic x86-64
  native  = list(CXXFLAGS_OPTIM = "-march=native -mtune=native"),       # -O3 is already the default (O ?= 3)
  native_norange = list(CXXFLAGS_OPTIM = "-march=native -mtune=native", STAN_NO_RANGE_CHECKS = "true")
)

rows <- list()
for (fl in names(flag_sets)) {
  t0 <- Sys.time()
  mod <- compile_variant("lagged_logit_hier.stan", flag_sets[[fl]], suffix = paste0("_c1_", fl), force = TRUE)
  t_compile <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
  for (s in list(c("arm1", 1), c("arm2", 1))) {
    d <- bench_data(s[1], as.integer(s[2])); sd_ <- c1_data(d)
    for (pc in c(4L, 1L)) {
      if (pc == 1L && fl != "default") next
      jf <- tempfile(fileext = ".json"); t0 <- Sys.time(); write_stan_json(sd_, jf)
      t_json <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      odir <- tempfile("c1csv"); dir.create(odir)
      t0 <- Sys.time()
      fit <- mod$sample(data = jf, chains = 4, parallel_chains = pc, iter_warmup = 1000, iter_sampling = 1000,
                        seed = d$seed, adapt_delta = 0.95, refresh = 0, show_messages = FALSE, output_dir = odir)
      t_sample <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      t0 <- Sys.time(); cr <- convergence_report(fit, c("mu_b0", "mu_b", "tau_b0", "tau_b"))
      sm <- fit$summary("mu_b"); t_read <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
      sdg <- posterior::as_draws_df(fit$sampler_diagnostics()); tm <- fit$time()
      lf <- tapply(sdg$n_leapfrog__, sdg$.chain, sum)
      rows[[length(rows) + 1]] <- data.frame(
        flags = fl, arm = d$arm, rep = d$rep, parallel_chains = pc, compile_s = t_compile, json_s = t_json,
        sample_wall_s = t_sample, chain_warmup_mean_s = mean(tm$chains$warmup), chain_sampling_mean_s = mean(tm$chains$sampling),
        summary_read_s = t_read, csv_mb = sum(file.size(fit$output_files())) / 2^20,
        grad_ms = 1000 * mean(grad_times(fit)), ms_per_leapfrog = 1000 * mean(tm$chains$sampling / lf),
        mean_leapfrog = mean(sdg$n_leapfrog__), mean_treedepth = mean(sdg$treedepth__), stepsize = mean(sdg$stepsize__),
        n_div = cr$n_div, max_rhat = cr$max_rhat, min_ess_bulk = cr$min_ess_bulk, converged = cr$converged,
        mu_b = sm$mean, stringsAsFactors = FALSE)
      print(rows[[length(rows)]], digits = 3, row.names = FALSE)
      unlink(odir, recursive = TRUE)
    }
  }
}
tab <- do.call(rbind, rows)
write.csv(tab, file.path(EFF_DIR, "profile_c1.csv"), row.names = FALSE)
print(tab, digits = 3, row.names = FALSE)
