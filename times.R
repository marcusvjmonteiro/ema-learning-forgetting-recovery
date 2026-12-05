# Summarises fit times from the benchmark files already saved (safe to run while nothing else is running).
fs <- list.files(file.path("results", "benchmark"), full.names = TRUE, pattern = "csv$")
d <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE))
d <- d[!duplicated(d[, c("arm", "rep", "method")]), c("arm", "rep", "scheme", "method", "runtime_s", "converged", "n_signals", "n_occ", "max_rhat", "min_ess_bulk", "min_ess_tail", "n_div")]
d$runtime_min <- round(d$runtime_s / 60, 1)
print(d[order(d$arm, d$rep, d$method), ], row.names = FALSE)

# Which population parameter is worst in each M3 fit (diagnostic rows written by the pilot engine)
dd <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE))
dd <- dd[dd$level == "diag", c("arm", "rep", "scheme", "estimand", "estimate")]
cat("\nWorst ESS / R-hat parameter per M3 fit:\n"); print(dd[order(dd$arm, dd$rep, dd$estimand), ], row.names = FALSE)
cat("\nPosterior mean/SD of tau_logdelta and rho per M3 fit (truth: 0.5 and 0):\n")
pp <- dd0 <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE))
print(pp[pp$method == "M3" & pp$estimand %in% c("tau_logdelta", "rho", "mu_logdelta", "mu_alpha"), c("arm", "rep", "estimand", "truth", "estimate", "se", "lo", "hi")], row.names = FALSE)
