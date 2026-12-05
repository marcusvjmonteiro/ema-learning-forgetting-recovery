# Wall time of C1, C2, C3 at pilot size with the registered pilot settings (4 chains, 1000 + 1000, adapt_delta 0.95),
# through the pilot engine itself (fit_one in R/pilot.R), for the cost model. Data: arm1 rep1, arm2 rep1..3.
source(file.path("efficiency", "common.R"))
mods <- compile_models("stan")
rows <- list()
for (s in list(c("arm1", 1), c("arm2", 1), c("arm2", 2), c("arm2", 3))) {
  d <- bench_data(s[1], as.integer(s[2])); arm <- PILOT$arms[[d$arm]]
  per <- d$panel[!duplicated(d$panel$person), c("person", "alpha_true", "delta_true")]; per <- per[order(per$person), ]
  truth_pop <- list(mu_beta = PILOT$beta, mu_alpha = PILOT$mu_alpha, mu_logdelta = log(PILOT$delta_dt / PILOT$dt),
                    tau_beta = PILOT$tau_beta, tau_alpha = PILOT$tau_alpha, tau_logdelta = PILOT$tau_logdelta, rho = PILOT$rho)
  u1 <- if (d$arm == "arm1") mean(per$alpha_true * exp(-per$delta_true * PILOT$dt)) else NA_real_
  base <- data.frame(cell_id = arm$cell_id, arm = d$arm, rep = d$rep, seed = d$seed, scheme = d$scheme, N = PILOT$N,
                     n_signals = nrow(d$panel) / PILOT$N, n_occ = NA, stringsAsFactors = FALSE)
  for (m in c("C1", "C2", "C3")) {
    r <- fit_one(PILOT, m, d$panel, truth_pop, list(alpha = per$alpha_true, delta = per$delta_true), u1, base, mods, d$seed)
    rows[[length(rows) + 1]] <- data.frame(arm = d$arm, rep = d$rep, scheme = d$scheme, method = m, runtime_s = r$runtime_s[1],
                                           converged = r$converged[1], converged_loc = r$converged_loc[1], min_ess_bulk = r$min_ess_bulk[1],
                                           max_rhat = r$max_rhat[1], error = r$error[1])
    print(rows[[length(rows)]], row.names = FALSE)
  }
}
tab <- do.call(rbind, rows); write.csv(tab, file.path(EFF_DIR, "time_comparators.csv"), row.names = FALSE); print(tab, row.names = FALSE)
