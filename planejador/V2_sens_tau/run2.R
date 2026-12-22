# v2 tutorial: same as the vignette example plus random timing (with and without probe), the schedules the paper's
# checks cover best. Exploratory, for Table 8 of manuscript v2.
library(emaconsequence)
set.seed(1)
p <- m3_elicit(p0 = 0.30, p1 = c(0.45, 0.65), half_life = c(1, 6), kappa = 0.7)
s <- list(
  fixed        = ema_schedule(14, 5, type = "fixed", opportunity = 0.6),
  stratified   = ema_schedule(14, 5, type = "stratified", opportunity = 0.6),
  probe        = ema_schedule(14, 5, type = "stratified", probe_lag = 0.25, opportunity = 0.6),
  random       = ema_schedule(14, 5, type = "random", opportunity = 0.6),
  random_probe = ema_schedule(14, 5, type = "random", probe_lag = 0.25, opportunity = 0.6)
)
cmp <- compare_schedules(s, p, n_hist = 100, n_boot = 100, grid_n = 2); print(cmp)
print(cmp$orderings)
saveRDS(cmp, "cmp2.rds")
