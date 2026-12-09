# V5 (specification E1 / roadmap E7c): layer-2b prediction for the Study 2 cell, to be compared with the observed Spearman of alpha.
.libPaths(c("<lib with emaconsequence 0.1.0.9000>", .libPaths())); suppressPackageStartupMessages(library(emaconsequence))
p <- m3_elicit(p0 = plogis(-0.5), p1 = plogis(0.5), half_life = log(2) / 0.5, kappa = 0.7)   # Study 2 truth (tau 0.2/0.25/0.5 defaults, rho 0); dt = 1 time unit
print(p)
sc <- list(fixed = c("fixed", 100), random = c("random", 100), twolag = c("twolag", 61), eventcont = c("eventcont", 61))
out <- do.call(rbind, lapply(names(sc), function(k) {
  s <- ema_schedule_paper(sc[[k]][1], as.numeric(sc[[k]][2]))
  b <- prompts_needed(s, p, budgets = as.numeric(sc[[k]][2]), n_persons = 2000, seed = 20261209)
  cbind(scheme = k, b$curve)
}))
print(out, row.names = FALSE)
write.csv(out, "planejador/V5_study2/v5_predictions.csv", row.names = FALSE)
