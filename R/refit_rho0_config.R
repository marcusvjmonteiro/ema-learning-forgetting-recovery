# Refit with rho fixed at 0 (exploratory, manuscript v2; specification estudo2/reajuste_rho0.md, written 2026-12-19
# before any refit). SAME datasets as Studies 2 and 2b: same master seeds and cell_ids, so simulate_panel()
# regenerates the identical panels and rep_seed() gives the identical sampler seed. Only the Stan model changes
# (stan/m3_hier_r1_rs_rho0.stan) and rho drops out of the population parameters checked for convergence.
if (!exists("STUDY2")) source(file.path("R", "study2_config.R"))
if (!exists("STUDY2B")) source(file.path("R", "study2b_config.R"))

RHO0_S2 <- modifyList(STUDY2, list(R = 50L))              # primary: replications 1-50 of fixed and random
RHO0_S2$arms <- STUDY2$arms[c("fixed", "random")]
RHO0_S2B <- STUDY2B                                       # secondary: all 25 replications of fixed and random at T = 300
RHO0_CHECK <- modifyList(STUDY2_CHECK, list(R = 2L))
RHO0_CHECK$arms <- STUDY2_CHECK$arms[c("fixed", "random")]
