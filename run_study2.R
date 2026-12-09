# Study 2 runner. Usage: Rscript run_study2.R <check|study2|check2b|study2b> [rep_from rep_to]
# check2b / study2b: the second, exploratory cell (T = 300; R/study2b_config.R; specification estudo2/celula2_exploratoria.md).
# check  : technical check (pre-registration section 5): 2 replications per scheme, N = 30, reduced T, short chains.
#          Pipeline test only; not analysed, not reported. Output: results/study2_check
# study2 : the registered run, R = 100 per scheme (fixed, random, twolag, eventcont), M3 only. Resumable (existing
#          files are skipped). Output: results/study2
# Computational knob (environment): P2_THREADS = threads_per_chain for M3 reduce_sum (default 1; computational only).
# Warmup, sampling and adapt_delta are the registered ones and are NOT overridable here.
args <- commandArgs(trailingOnly = TRUE)
mode <- if (length(args) >= 1) args[1] else "check"
for (f in c("m3_generator.R", "stan_data.R", "fit_models.R", "pilot.R", "study2_config.R", "study2b_config.R")) source(file.path("R", f))
suppressPackageStartupMessages(library(cmdstanr))
thr <- Sys.getenv("P2_THREADS", "")
cfg <- switch(mode, check = STUDY2_CHECK, study2 = STUDY2, check2b = STUDY2B_CHECK, study2b = STUDY2B,
              stop("mode must be check, study2, check2b or study2b"))
if (nzchar(thr)) { x <- as.integer(thr); if (is.na(x) || x < 1L) stop("P2_THREADS must be a positive integer"); cfg$fit$threads_per_chain <- x }
rf <- if (length(args) >= 3) as.integer(args[2]) else 1L
rt <- if (length(args) >= 3) as.integer(args[3]) else cfg$R
stopifnot(rf >= 1L, rt <= cfg$R, rf <= rt)
out <- file.path("results", switch(mode, check = "study2_check", study2 = "study2", check2b = "study2b_check", study2b = "study2b"))
cat(sprintf("[run_study2] mode=%s reps %d..%d fit: %s -> %s\n", mode, rf, rt,
            paste(names(cfg$fit), unlist(cfg$fit), sep = "=", collapse = " "), out))
mods <- compile_models("stan", m3_file = "m3_hier_r1_rs.stan")
run_pilot(cfg, out, rf, rt, mods)
if (mode %in% c("check", "check2b")) {
  d <- do.call(rbind, lapply(list.files(out, full.names = TRUE, pattern = "csv$"), read.csv))
  cat("\nTechnical check: pipeline OK if no 'fit_failed' rows and every scheme has files.\n")
  print(table(d$arm[!duplicated(d[, c("arm", "rep")])])); print(table(d$estimand == "fit_failed"))
  print(aggregate(n_signals ~ arm, d[!duplicated(d[, c("arm", "rep")]), ], mean))
  print(unique(d$error[nzchar(d$error)]))
}
