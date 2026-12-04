# Usage: Rscript run_pilot.R <mini|benchmark|pilot> [rep_from rep_to]
# mini      : same code on small data (N=30, T=40, 2 reps/arm); checks the pipeline. Output: results/mini
# benchmark : pilot-size data (N=100, T=100), 3 reps per arm; prints fit times and the projected pilot duration.
# pilot     : 200 reps per arm, resumable (existing files are skipped). Output: results/pilot
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "mini"
for (f in c("m3_generator.R", "stan_data.R", "fit_models.R", "pilot_config.R", "pilot.R")) source(file.path("R", f))
suppressPackageStartupMessages(library(cmdstanr))
mods <- compile_models("stan")

if (mode == "mini") {
  run_pilot(MINI, file.path("results", "mini"), 1L, MINI$R, mods)
  d <- do.call(rbind, lapply(list.files(file.path("results", "mini"), full.names = TRUE, pattern = "csv$"), read.csv))
  print(aggregate(runtime_s ~ arm + method, d[!duplicated(d[, c("arm", "rep", "method")]), ], mean))
  cat("\nMini-pilot finished: pipeline OK if no 'fit_failed' rows below.\n"); print(table(d$estimand == "fit_failed"))
  print(unique(d$error[nzchar(d$error)]))
} else if (mode == "benchmark") {
  cfg <- modifyList(PILOT, list(R = 3L))
  out <- file.path("results", "benchmark"); run_pilot(cfg, out, 1L, 3L, mods)
  d <- do.call(rbind, lapply(list.files(out, full.names = TRUE, pattern = "csv$"), read.csv))
  d1 <- d[!duplicated(d[, c("arm", "rep", "method")]), ]
  tab <- aggregate(runtime_s ~ arm + method, d1, mean); print(tab)
  per_rep <- sum(tab$runtime_s)  # one replication of both arms, all methods
  cat(sprintf("\nMean seconds per replication (both arms, 4 methods): %.0f\nProjected pilot (200 reps, 1 process): %.1f hours; with 2 processes: %.1f h; with 4: %.1f h\n",
              per_rep, 200 * per_rep / 3600, 100 * per_rep / 3600, 50 * per_rep / 3600))
  cat("\nConvergence by method (share of fits meeting the registered rule):\n")
  print(aggregate(converged ~ method + arm, d1, mean))
  m3 <- d[d$method == "M3" & d$level == "population", ]
  print(aggregate(cbind(max_rhat, min_ess_bulk, min_ess_tail, n_div) ~ arm + rep, m3[!duplicated(m3[, c("arm", "rep")]), ], mean))
} else if (mode == "pilot") {
  rf <- if (length(args) >= 3) as.integer(args[2]) else 1L
  rt <- if (length(args) >= 3) as.integer(args[3]) else PILOT$R
  run_pilot(PILOT, file.path("results", "pilot"), rf, rt, mods)
} else stop("mode must be mini, benchmark or pilot")
