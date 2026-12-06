# Seed-level equivalence check (complements tools/equivalence_rs.R, whose per-fit MCSE can be optimistic for tau_logdelta and rho).
# For two mini-size datasets, fit the reference and the rs model with the SAME 6 seeds each; the 6 posterior means per model are
# independent draws of the Monte Carlo error, so a Welch t-test on them compares the two models without relying on any MCSE estimate.
# Usage: Rscript tools/equivalence_rs_seeds.R   -> results/equivalence_rs_seeds.md
for (f in c("m3_generator.R", "stan_data.R", "fit_models.R", "pilot_config.R", "pilot.R")) source(file.path("R", f))
suppressPackageStartupMessages({ library(cmdstanr); library(posterior) })
ref <- compile_models("stan", "m3_hier_r1.stan")$m3; rs <- compile_models("stan", "m3_hier_r1_rs.stan")$m3
out <- character(); say <- function(...) { x <- paste0(...); cat(x, "\n"); out <<- c(out, x) }
cases <- list(list(arm = "arm1", rep = 1L), list(arm = "arm2", rep = 1L))
K <- 6L; tab <- list()
for (cs in cases) {
  arm <- MINI$arms[[cs$arm]]; sm <- sim_arm(MINI, arm, cs$rep); s0 <- rep_seed(MINI, arm$cell_id, cs$rep)
  sd0 <- build_stan_data_m3(sm$panel, default_priors(MINI$dt, MINI$prior_dt_guess)); sdr <- c(sd0, list(grainsize = 10L))
  M <- list(ref = NULL, rs = NULL)
  for (k in 0:(K - 1)) { sk <- as.integer((s0 + 1000L * k) %% 2147483647L)
    fa <- fit_model(ref, sd0, chains = 4, iter_warmup = 1000, iter_sampling = 2000, seed = sk, adapt_delta = 0.95)
    fb <- fit_model(rs, sdr, chains = 4, iter_warmup = 1000, iter_sampling = 2000, seed = sk, adapt_delta = 0.95, threads_per_chain = 1L)
    M$ref <- rbind(M$ref, fa$summary(POP_PARS, "mean")$mean); M$rs <- rbind(M$rs, fb$summary(POP_PARS, "mean")$mean)
    ps <- fa$summary(POP_PARS, "sd")$sd; if (k == 0) psd <- ps }
  for (j in seq_along(POP_PARS)) { tt <- t.test(M$rs[, j], M$ref[, j])
    tab[[length(tab) + 1]] <- data.frame(data = sprintf("%s rep%d", cs$arm, cs$rep), par = POP_PARS[j], mean_ref = mean(M$ref[, j]), mean_rs = mean(M$rs[, j]),
      seed_sd_ref = sd(M$ref[, j]), seed_sd_rs = sd(M$rs[, j]), post_sd = psd[j], t = unname(tt$statistic), p = tt$p.value) }
}
T <- do.call(rbind, tab)
say("### (3) seed-level comparison: ", K, " seeds per model, same seeds, posterior mean per fit; Welch t on the ", K, " means (4 chains, 1000 + 2000)")
say("")
say("| data | parameter | mean of means ref | mean of means rs | seed-to-seed SD ref | seed-to-seed SD rs | posterior SD | Welch t | p |")
say("|---|---|---|---|---|---|---|---|---|")
for (i in seq_len(nrow(T))) say(sprintf("| %s | %s | %.4f | %.4f | %.4f | %.4f | %.4f | %+.2f | %.3f |", T$data[i], T$par[i], T$mean_ref[i], T$mean_rs[i], T$seed_sd_ref[i], T$seed_sd_rs[i], T$post_sd[i], T$t[i], T$p[i]))
say("")
say(sprintf("Max |t| = %.2f over %d tests (Bonferroni 5%% level for 14 tests: p < %.4f); smallest p = %.3f; max |difference of means| / posterior SD = %.3f.",
            max(abs(T$t)), nrow(T), 0.05 / nrow(T), min(T$p), max(abs(T$mean_rs - T$mean_ref) / T$post_sd)))
ok <- min(T$p) > 0.05 / nrow(T)
say(""); say("**seed-level equivalence (no Welch p below the Bonferroni level 0.05/14): ", if (ok) "PASS" else "FAIL", "**")
writeLines(out, file.path("results", "equivalence_rs_seeds.md")); saveRDS(T, file.path("results", "equivalence_rs_seeds.rds"))
quit(status = if (ok) 0 else 1)
