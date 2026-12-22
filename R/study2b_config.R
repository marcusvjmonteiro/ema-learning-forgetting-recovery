# Study 2b configuration (second cell, exploratory, outside the OSF registration; specification
# estudo2/celula2_exploratoria.md, committed before any replication of this cell is fitted).
# Same generator, truth, fit and code as Study 2 (R/ other than this file, stan/ identical to tag study2-v1);
# only the number of regular prompts per person changes (T = 300) and two schemes are run.
# Arm names are the scheme names (as in Study 2) so that the Study 2 analysis functions apply unchanged;
# the two cells are told apart by the results directory (results/study2b) and by cell_id.
source_study2_config <- !exists("STUDY2")
if (source_study2_config) source(file.path("R", "study2_config.R"))

STUDY2B <- modifyList(STUDY2, list(master_seed = 20261210L, R = 25L))
STUDY2B$arms <- list(
  fixed  = list(cell_id = 31L, schemes = "fixed",  T = 300L),
  random = list(cell_id = 32L, schemes = "random", T = 300L)
)

# Technical check of the pipeline: 2 replications per scheme, N = 30, reduced T, short chains (not analysed).
STUDY2B_CHECK <- modifyList(STUDY2B, list(N = 30L, R = 2L,
  fit = list(chains = 2L, iter_warmup = 300L, iter_sampling = 300L, adapt_delta = 0.9)))
STUDY2B_CHECK$arms <- list(
  fixed  = list(cell_id = 131L, schemes = "fixed",  T = 80L),
  random = list(cell_id = 132L, schemes = "random", T = 80L))

# Layer 2b predictions fixed before the run (planejador/V5_study2/v5_curve.csv, specification section 3) and the
# offsets seen at T = 100 (0.03 to 0.09 on the unconditional basis); used only by analyze_study2b.R to print the reading.
STUDY2B_PRED <- c(fixed = 0.4715, random = 0.6444)
STUDY2B_OFFSET <- c(lo = 0.03, hi = 0.09)
