# Summarises fit times from the benchmark files already saved (safe to run while nothing else is running).
fs <- list.files(file.path("results", "benchmark"), full.names = TRUE, pattern = "csv$")
d <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE))
d <- d[!duplicated(d[, c("arm", "rep", "method")]), c("arm", "rep", "scheme", "method", "runtime_s", "converged", "n_signals", "n_occ", "max_rhat", "min_ess_bulk", "min_ess_tail", "n_div")]
d$runtime_min <- round(d$runtime_s / 60, 1)
print(d[order(d$arm, d$rep, d$method), ], row.names = FALSE)
