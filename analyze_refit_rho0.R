# Refit with rho fixed at 0 (exploratory; estudo2/reajuste_rho0.md, section 4). Usage:
#   Rscript analyze_refit_rho0.R <rho0_dir> <original_dir> <label>
#   e.g. results/rho0_study2 results/study2 study2   |   results/rho0_study2b results/study2b study2b
# Compares, replication by replication on the SAME datasets, the rho-free fit with the registered fit.
source(file.path("R", "study2_config.R")); source(file.path("R", "study2_analysis.R"))
a <- commandArgs(TRUE); stopifnot(length(a) == 3)
d0 <- load_study2(a[1]); d1 <- load_study2(a[2]); f0 <- fit_table(d0); f1 <- fit_table(d1)
f1 <- f1[paste(f1$scheme, f1$rep) %in% paste(f0$scheme, f0$rep), ]; d1 <- d1[paste(d1$scheme, d1$rep) %in% paste(f0$scheme, f0$rep), ]
print(table(f0$scheme)); print(table(f1$scheme))
pt0 <- performance_table(d0, f0); pt1 <- performance_table(d1, f1)
keep <- c("convergence_loc", "convergence_strict", "alpha_spearman", "logdelta_spearman", "alpha_nrmse")
cmp <- merge(pt0[pt0$measure %in% keep, ], pt1[pt1$measure %in% keep, ], by = c("scheme", "measure", "basis"), suffixes = c("_rho0", "_registered"))
print(cmp, row.names = FALSE, digits = 4)
cat("\n== Paired differences (rho0 - registered) on the same datasets, alpha Spearman ==\n")
pd <- do.call(rbind, lapply(unique(f0$scheme), function(s) {
  g0 <- f0[f0$scheme == s, ]; g1 <- f1[f1$scheme == s, ]; g1 <- g1[match(g0$rep, g1$rep), ]
  v0 <- rep_values(d0[d0$scheme == s, ], g0, "alpha_spearman"); v1 <- rep_values(d1[d1$scheme == s, ], g1, "alpha_spearman")
  u0 <- ifelse(g0$converged_loc & is.finite(v0), v0, 0); u1 <- ifelse(g1$converged_loc & is.finite(v1), v1, 0)
  both <- g0$converged_loc & g1$converged_loc
  x <- mc_mean(u0 - u1); y <- mc_mean((v0 - v1)[both])
  data.frame(scheme = s, uncond_diff = x[["mean"]], uncond_mcse = x[["mcse"]], cond_both_diff = y[["mean"]], cond_both_mcse = y[["mcse"]],
             n_both = y[["n"]], conv_loc_rho0 = mean(g0$converged_loc), conv_loc_registered = mean(g1$converged_loc))
}))
print(pd, row.names = FALSE, digits = 4)
od <- dirname(a[1]); write.csv(cmp, file.path(od, paste0("rho0_", a[3], "_compare.csv")), row.names = FALSE)
write.csv(pd, file.path(od, paste0("rho0_", a[3], "_paired.csv")), row.names = FALSE)
