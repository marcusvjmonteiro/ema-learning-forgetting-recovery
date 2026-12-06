# Usage: Rscript run_pilot.R <mini|benchmark|pilot|calibrate> [rep_from rep_to]
# mini      : same code on small data (N=30, T=40, 2 reps/arm); checks the pipeline. Output: results/mini
#             (optional rep_from rep_to: used by run_shard.sh for its end-to-end test; default 1..MINI$R)
# benchmark : pilot-size data (N=100, T=100), 3 reps per arm; prints fit times and the projected pilot duration.
# pilot     : 200 reps per arm, resumable (existing files are skipped). Output: results/pilot
# calibrate : M3 only, arm 2 / fixed scheme, own master_seed (Emenda 1 calibration). Output: results/calibration_<P2_SAMPLING>
#
# Computational budget knobs (environment only; PILOT in R/pilot_config.R is never edited). Read here and nowhere else:
#   P2_WARMUP   iter_warmup   (default 1000 = registered)
#   P2_SAMPLING iter_sampling (default 1000 = registered)
#   P2_THREADS  threads_per_chain for M3 reduce_sum (default 1; computational only)
# With none of them set the fit settings are exactly the registered PILOT$fit.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "mini"
for (f in c("m3_generator.R", "stan_data.R", "fit_models.R", "pilot_config.R", "pilot.R")) source(file.path("R", f))
suppressPackageStartupMessages(library(cmdstanr))

env_int <- function(name) { v <- Sys.getenv(name, ""); if (!nzchar(v)) return(NULL)
  x <- suppressWarnings(as.integer(v)); if (is.na(x) || x < 1L) stop(name, " must be a positive integer, got '", v, "'"); x }
with_budget <- function(cfg) {  # applies P2_* on a COPY of cfg$fit
  ov <- Filter(Negate(is.null), list(iter_warmup = env_int("P2_WARMUP"), iter_sampling = env_int("P2_SAMPLING"),
                                     threads_per_chain = env_int("P2_THREADS")))
  if (length(ov)) cfg$fit <- modifyList(cfg$fit, ov)
  cfg
}
cat(sprintf("[run_pilot] mode=%s P2_WARMUP=%s P2_SAMPLING=%s P2_THREADS=%s\n", mode, Sys.getenv("P2_WARMUP", "<unset>"),
            Sys.getenv("P2_SAMPLING", "<unset>"), Sys.getenv("P2_THREADS", "<unset>")))
mods <- compile_models("stan", m3_file = "m3_hier_r1_rs.stan")  # M3 = m3_hier_r1_rs (same model as m3_hier_r1; docs/equivalencia_rs.md)

if (mode == "mini") {
  rf <- if (length(args) >= 3) as.integer(args[2]) else 1L
  rt <- if (length(args) >= 3) as.integer(args[3]) else MINI$R
  cfg <- with_budget(MINI)
  run_pilot(cfg, file.path("results", "mini"), rf, rt, mods)
  d <- do.call(rbind, lapply(list.files(file.path("results", "mini"), full.names = TRUE, pattern = "csv$"), read.csv))
  print(aggregate(runtime_s ~ arm + method, d[!duplicated(d[, c("arm", "rep", "method")]), ], mean))
  cat("\nMini-pilot finished: pipeline OK if no 'fit_failed' rows below.\n"); print(table(d$estimand == "fit_failed"))
  print(unique(d$error[nzchar(d$error)]))
} else if (mode == "benchmark") {
  cfg <- with_budget(modifyList(PILOT, list(R = 3L)))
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
  run_pilot(with_budget(PILOT), file.path("results", "pilot"), rf, rt, mods)
} else if (mode == "calibrate") {
  if (length(args) < 3) stop("usage: Rscript run_pilot.R calibrate <rep_from> <rep_to>")
  rf <- as.integer(args[2]); rt <- as.integer(args[3])
  CAL <- modifyList(PILOT, list(master_seed = 20261205L, methods = "M3",
                                arms = list(arm2 = list(cell_id = 202L, schemes = "fixed", T = c(fixed = 100L)))))
  # modifyList merges lists recursively, so arm1 would survive: keep only arm2 (runner-side fix, config untouched)
  CAL$arms <- CAL$arms["arm2"]
  stopifnot(identical(names(CAL$arms), "arm2"), identical(CAL$methods, "M3"), CAL$arms$arm2$cell_id == 202L,
            identical(CAL$arms$arm2$schemes, "fixed"), identical(CAL$master_seed, 20261205L))
  CAL <- with_budget(CAL)
  out <- file.path("results", paste0("calibration_", CAL$fit$iter_sampling))
  cat(sprintf("[run_pilot] calibrate: reps %d..%d, fit = %s -> %s\n", rf, rt,
              paste(names(CAL$fit), unlist(CAL$fit), sep = "=", collapse = " "), out))
  run_pilot(CAL, out, rf, rt, mods)
} else stop("mode must be mini, benchmark, pilot or calibrate")
