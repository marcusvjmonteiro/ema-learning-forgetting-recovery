# Study 2c configuration (third cell, exploratory, outside the OSF registration; specification
# estudo2/celula3_exploratoria.md, written 2026-12-19 before any replication of this cell is fitted).
# Same generator, fit and code as Study 2 (R/ other than the config files, stan/m3_hier_r1_rs.stan identical to
# tag study2-v1); the generating values move to a high-load point inside the C13g grid (setting 17):
# beta 0.5, alpha 1.5, delta*dt 0.25, kappa 0.7 (load index 4.2). Spreads and rho as in Study 2.
if (!exists("STUDY2")) source(file.path("R", "study2_config.R"))

STUDY2C <- modifyList(STUDY2, list(master_seed = 20261220L, R = 25L,
                                   mu_alpha = 1.5, delta_dt = 0.25, beta = 0.5))
STUDY2C$arms <- list(
  fixed     = list(cell_id = 41L, schemes = "fixed",     T = 100L),
  random    = list(cell_id = 42L, schemes = "random",    T = 100L),
  eventcont = list(cell_id = 43L, schemes = "eventcont", T = 51L)   # about 100.5 prompts per person (layer 2b)
)

STUDY2C_CHECK <- modifyList(STUDY2C, list(N = 30L, R = 2L,
  fit = list(chains = 2L, iter_warmup = 300L, iter_sampling = 300L, adapt_delta = 0.9)))
STUDY2C_CHECK$arms <- list(
  fixed     = list(cell_id = 141L, schemes = "fixed",     T = 40L),
  random    = list(cell_id = 142L, schemes = "random",    T = 40L),
  eventcont = list(cell_id = 143L, schemes = "eventcont", T = 21L))

# Predictions locked before the run (specification section 3; planejador/V5_study2c/cel3_curve.csv, seed 20261219,
# emaconsequence 0.1.0) and the offsets seen so far (0.02 to 0.16, unconditional basis); used only by analyze_study2c.R.
STUDY2C_PRED <- c(fixed = 0.290, random = 0.318, eventcont = 0.269)
STUDY2C_OFFSET <- c(lo = 0.02, hi = 0.16)
