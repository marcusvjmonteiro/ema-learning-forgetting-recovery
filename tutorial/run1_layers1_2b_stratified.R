library(emaconsequence)
set.seed(1)
p <- m3_elicit(p0 = 0.30, p1 = c(0.45, 0.65), half_life = c(1, 6), kappa = 0.7)
print(p)
s <- list(
  fixed      = ema_schedule(14, 5, type = "fixed", opportunity = 0.6),
  stratified = ema_schedule(14, 5, type = "stratified", opportunity = 0.6),
  probe      = ema_schedule(14, 5, type = "stratified", probe_lag = 0.25, opportunity = 0.6)
)
t0 <- Sys.time()
ck <- check_design(s, p, n_hist = 60, grid_n = 2); print(ck)
cmp <- compare_schedules(s, p, n_hist = 100, n_boot = 100, grid_n = 2); print(cmp)
print(cmp$orderings)
b <- prompts_needed(s$probe, p, budgets = c(14, 28, 56), n_persons = 150, grid_n = 2); print(b)
cat("elapsed", format(Sys.time() - t0), "\n")
saveRDS(list(ck=ck,cmp=cmp,b=b), "out.rds")
