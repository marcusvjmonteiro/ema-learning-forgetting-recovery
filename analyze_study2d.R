# Study 2d (fourth cell, exploratory, outside the registration): analysis and the reading declared in
# estudo2/celula4_tau_alpha.md, section 4. Usage: Rscript analyze_study2c.R [results_dir]  (default results/study2d)
source(file.path("R", "study2_config.R")); source(file.path("R", "study2d_config.R")); source(file.path("R", "study2_analysis.R"))
dir_ <- if (length(commandArgs(TRUE)) >= 1) commandArgs(TRUE)[1] else file.path("results", "study2d")
S <- c("fixed", "random")
d <- load_study2(dir_); ft <- fit_table(d)
cnt <- table(factor(ft$scheme, levels = S)); print(cnt)
if (any(cnt != STUDY2D$R)) cat(sprintf("WARNING: planned R = %d per scheme; counts differ (incomplete run). Do not read the results below.\n", STUDY2D$R))
pt <- performance_table(d, ft)
op <- options(width = 160)
cat("\n== Performance measures (mean, Monte Carlo SE); exploratory ==\n")
print(transform(pt, mean = round(mean, 4), mcse = round(mcse, 4)), row.names = FALSE)
cat("\n== Reading (b): observed unconditional Spearman of alpha vs prediction minus the offsets seen so far ==\n")
rd <- do.call(rbind, lapply(S, function(s) {
  m <- get_m(pt, s, "alpha_spearman", "unconditional")
  lo <- STUDY2D_PRED[[s]] - STUDY2D_OFFSET[["hi"]] - 1.96 * m[["mcse"]]
  hi <- STUDY2D_PRED[[s]] - STUDY2D_OFFSET[["lo"]] + 1.96 * m[["mcse"]]
  data.frame(scheme = s, predicted = STUDY2D_PRED[[s]], observed = m[["mean"]], mcse = m[["mcse"]], n = m[["n"]],
             reading_lo = lo, reading_hi = hi,
             reading = if (m[["mean"]] < lo) "optimism larger than seen" else if (m[["mean"]] > hi) "optimism smaller than seen" else "optimism within what was seen",
             gap = STUDY2D_PRED[[s]] - m[["mean"]], stringsAsFactors = FALSE)
}))
print(rd, row.names = FALSE, digits = 4)
cat("\n== Secondary: order of schemes (95% Monte Carlo interval of the difference, unconditional Spearman of alpha) ==\n")
for (pr in list(c("random", "fixed"))) {
  A <- get_m(pt, pr[1], "alpha_spearman", "unconditional"); B <- get_m(pt, pr[2], "alpha_spearman", "unconditional")
  dlt <- A[["mean"]] - B[["mean"]]; se <- sqrt(A[["mcse"]]^2 + B[["mcse"]]^2); lo <- dlt - 1.96 * se; hi <- dlt + 1.96 * se
  verdict <- if (pr[1] == "eventcont") { if (hi < 0) "predicted order holds" else if (lo > 0) "order reverses" else "inconclusive" } else
    { if (lo > 0) "random above fixed" else if (hi < 0) "random below fixed" else "inconclusive" }
  cat(sprintf("%s - %s: %.4f (%.4f to %.4f) -> %s\n", pr[1], pr[2], dlt, lo, hi, verdict))
}
options(op)
od <- dirname(dir_)
write.csv(pt, file.path(od, "study2d_performance.csv"), row.names = FALSE)
write.csv(rd, file.path(od, "study2d_reading.csv"), row.names = FALSE)
cat("\n== Main reading (section 4): does the observed random scheme reach the registered 0.70? ==\n")
m <- get_m(pt, "random", "alpha_spearman", "unconditional")
cat(sprintf("random unconditional %.4f (95%% MC interval %.4f to %.4f): %s\n", m[["mean"]], m[["mean"]] - 1.96*m[["mcse"]], m[["mean"]] + 1.96*m[["mcse"]],
    if (m[["mean"]] - 1.96*m[["mcse"]] >= 0.70) "at or above 0.70" else if (m[["mean"]] + 1.96*m[["mcse"]] < 0.70) "below 0.70" else "inconclusive"))
