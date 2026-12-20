suppressPackageStartupMessages(library(emaconsequence))
p <- m3_elicit(p0 = plogis(0.5), p1 = plogis(2.0), half_life = log(2)/0.25, kappa = 0.7)
B <- c(100, 300)
r <- do.call(rbind, lapply(c("fixed","random","eventcont"), function(k) {
  b <- prompts_needed(ema_schedule_paper(k, 100), p, budgets = B, n_persons = 1000, seed = 20261219)
  cbind(scheme = k, b$curve[, c("budget","prompts","spearman_alpha","spearman_logdelta")])
}))
print(r, row.names = FALSE); write.csv(r, "cel3_curve.csv", row.names = FALSE)
s <- list(fixed = ema_schedule_paper("fixed",100), random = ema_schedule_paper("random",100), eventcont = ema_schedule_paper("eventcont",100))
cmp <- compare_schedules(s, p, n_hist = 400, n_boot = 100, grid_n = 1, seed = 20261219)
print(cmp$table[, intersect(names(cmp$table), c("schedule","prompts","se_alpha","se_alpha_tau","W","CV","cor","rel_se_alpha"))])
sessionInfo()$otherPkgs$emaconsequence$Version
