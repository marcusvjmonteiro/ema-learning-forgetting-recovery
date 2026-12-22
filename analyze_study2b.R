# Study 2b (second cell, exploratory, outside the registration): analysis and the reading declared in
# estudo2/celula2_exploratoria.md, section 4. Usage: Rscript analyze_study2b.R [results_dir]  (default results/study2b)
# Uses the Study 2 analysis functions unchanged (R/study2_analysis.R); only the two schemes fixed and random exist here.
source(file.path("R", "study2_config.R")); source(file.path("R", "study2b_config.R")); source(file.path("R", "study2_analysis.R"))
dir_ <- if (length(commandArgs(TRUE)) >= 1) commandArgs(TRUE)[1] else file.path("results", "study2b")
d <- load_study2(dir_); ft <- fit_table(d)
cat(sprintf("Study 2b files: %d (scheme x replication)\n", nrow(ft)))
cnt <- table(factor(ft$scheme, levels = c("fixed", "random"))); print(cnt)
if (any(cnt != STUDY2B$R)) cat(sprintf("WARNING: planned R = %d per scheme; counts differ (incomplete run). Do not read the results below.\n", STUDY2B$R))
pt <- performance_table(d, ft)
op <- options(width = 160)
cat("\n== Performance measures (mean, Monte Carlo SE); exploratory ==\n")
print(transform(pt, mean = round(mean, 4), mcse = round(mcse, 4)), row.names = FALSE)
cat("\n== Reading declared before the run (section 4): observed unconditional Spearman of alpha vs prediction minus offset ==\n")
rd <- do.call(rbind, lapply(c("fixed", "random"), function(s) {
  m <- get_m(pt, s, "alpha_spearman", "unconditional")
  lo <- STUDY2B_PRED[[s]] - STUDY2B_OFFSET[["hi"]] - 1.96 * m[["mcse"]]
  hi <- STUDY2B_PRED[[s]] - STUDY2B_OFFSET[["lo"]] + 1.96 * m[["mcse"]]
  data.frame(scheme = s, predicted = STUDY2B_PRED[[s]], observed = m[["mean"]], mcse = m[["mcse"]], n = m[["n"]],
             reading_lo = lo, reading_hi = hi,
             reading = if (m[["mean"]] < lo) "offset grows" else if (m[["mean"]] > hi) "offset shrinks" else "offset kept",
             gap_observed = STUDY2B_PRED[[s]] - m[["mean"]], stringsAsFactors = FALSE)
}))
print(transform(rd, predicted = round(predicted, 4), observed = round(observed, 4), mcse = round(mcse, 4),
                reading_lo = round(reading_lo, 4), reading_hi = round(reading_hi, 4), gap_observed = round(gap_observed, 4)), row.names = FALSE)
cat("\n== Secondary (exploratory): contrast random - fixed at T = 300 and gain from T = 100 (Study 2 observed: fixed 0.308, random 0.453) ==\n")
A <- get_m(pt, "random", "alpha_spearman", "unconditional"); B <- get_m(pt, "fixed", "alpha_spearman", "unconditional")
cat(sprintf("random - fixed: %.4f (MCSE %.4f); predicted by layer 2b +%.3f\n", A[["mean"]] - B[["mean"]],
            sqrt(A[["mcse"]]^2 + B[["mcse"]]^2), STUDY2B_PRED[["random"]] - STUDY2B_PRED[["fixed"]]))
cat(sprintf("gain from T = 100: fixed %+.4f (predicted +0.096), random %+.4f (predicted +0.157)\n", B[["mean"]] - 0.308, A[["mean"]] - 0.453))
options(op)
od <- dirname(dir_)
write.csv(pt, file.path(od, "study2b_performance.csv"), row.names = FALSE)
write.csv(rd, file.path(od, "study2b_reading.csv"), row.names = FALSE)
cat("\nWritten to", od, "\n")
