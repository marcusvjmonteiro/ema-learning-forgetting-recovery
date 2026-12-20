# Exploratory sensitivity (v2, 2026-12-19): layer 2b predicted Spearman of alpha and log delta
# as a function of the between-person SDs, at the pilot parameter point (beta -0.5, alpha 1,
# delta*dt 0.5, kappa 0.7, tau_beta 0.2, rho 0). Upper guide: ignores non-convergence.
suppressPackageStartupMessages(library(emaconsequence))
base <- m3_elicit(p0 = plogis(-0.5), p1 = plogis(0.5), half_life = log(2)/0.5, kappa = 0.7)
grid <- expand.grid(tau_alpha = c(0.25, 0.5, 0.75, 1.0), tau_logdelta = c(0.25, 0.5, 1.0))
sch <- list(fixed = c(100, 300), random = c(100, 300), twolag = c(61, 183), eventcont = c(61, 183))
out <- list()
for (g in seq_len(nrow(grid))) for (s in names(sch)) {
  p <- base; p$tau_alpha <- grid$tau_alpha[g]; p$tau_logdelta <- grid$tau_logdelta[g]
  b <- prompts_needed(ema_schedule_paper(s, sch[[s]][1]), p, budgets = sch[[s]], n_persons = 2000, seed = 20261220)
  cc <- b$curve; cc$scheme <- s; cc$tau_alpha <- grid$tau_alpha[g]; cc$tau_logdelta <- grid$tau_logdelta[g]
  out[[length(out) + 1]] <- cc
}
res <- do.call(rbind, out)
res$size <- ifelse(res$budget %in% c(100, 61), "~100", "~300")
write.csv(res[, c("tau_alpha","tau_logdelta","scheme","size","budget","prompts","R_alpha","spearman_alpha","R_logdelta","spearman_logdelta")],
          "sens_tau.csv", row.names = FALSE)
cat("pkg", as.character(packageVersion("emaconsequence")), "seed 20261220 n_persons 2000\n")
