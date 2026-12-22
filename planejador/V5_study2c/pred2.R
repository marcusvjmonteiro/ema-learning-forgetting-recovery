suppressPackageStartupMessages(library(emaconsequence))
p <- m3_elicit(p0 = plogis(0.5), p1 = plogis(2.0), half_life = log(2)/0.25, kappa = 0.7)
b <- prompts_needed(ema_schedule_paper("eventcont", 100), p, budgets = c(50, 51, 150, 152), n_persons = 1000, seed = 20261219)
print(b$curve[, c("budget","prompts","spearman_alpha","spearman_logdelta")], row.names = FALSE)
