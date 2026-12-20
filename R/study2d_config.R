# Study 2d configuration (fourth cell, exploratory, outside the OSF registration; specification
# estudo2/celula4_tau_alpha.md, written 2026-12-19 before any replication of this cell is fitted).
# Same generator, truth, fit and code as Study 2, except the between-person SD of alpha: tau_alpha = 0.5 (Study 2: 0.25).
if (!exists("STUDY2")) source(file.path("R", "study2_config.R"))
STUDY2D <- modifyList(STUDY2, list(master_seed = 20261221L, R = 25L, tau_alpha = 0.5))
STUDY2D$arms <- list(
  fixed  = list(cell_id = 51L, schemes = "fixed",  T = 100L),
  random = list(cell_id = 52L, schemes = "random", T = 100L))
STUDY2D_CHECK <- modifyList(STUDY2D, list(N = 30L, R = 2L,
  fit = list(chains = 2L, iter_warmup = 300L, iter_sampling = 300L, adapt_delta = 0.9)))
STUDY2D_CHECK$arms <- list(fixed = list(cell_id = 151L, schemes = "fixed", T = 40L),
                           random = list(cell_id = 152L, schemes = "random", T = 40L))
# Layer 2b predictions locked before the run (planejador/V2_sens_tau/sens_tau.csv: tau_alpha 0.5, tau_logdelta 0.5, ~100 prompts)
STUDY2D_PRED <- c(fixed = 0.602, random = 0.725)
STUDY2D_OFFSET <- c(lo = 0.02, hi = 0.16)
