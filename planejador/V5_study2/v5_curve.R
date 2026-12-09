.libPaths(c("<lib with emaconsequence 0.1.0.9000>", .libPaths())); suppressPackageStartupMessages(library(emaconsequence))
p <- m3_elicit(p0 = plogis(-0.5), p1 = plogis(0.5), half_life = log(2) / 0.5, kappa = 0.7)
B <- c(100, 150, 200, 300, 400, 600)
r <- do.call(rbind, lapply(c("fixed","random","eventcont"), function(k) {
  b <- prompts_needed(ema_schedule_paper(k, 100), p, budgets = B, n_persons = 1000, seed = 20261209)
  cbind(scheme = k, b$curve[, c("budget","prompts","spearman_alpha","spearman_logdelta")])
}))
print(r, row.names = FALSE); write.csv(r, "orc/v5_curve.csv", row.names = FALSE)
