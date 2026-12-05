# M3 sampling-efficiency variants on the benchmark data (arm1 reps 1-3, arm2 reps 1-3; seeds as in R/pilot.R).
# Usage: Rscript efficiency/run_m3.R <variant> [arm1:1,arm2:3,...]
# Results: results/efficiency/fits/<variant>__<arm>_rep<k>.csv (one row per population parameter). Idempotent.
source(file.path("efficiency", "common.R"))
args <- commandArgs(trailingOnly = TRUE)
variant <- args[1]
sets <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else c(paste0("arm2:", 1:3), paste0("arm1:", 1:3))


V <- list(
  # (a) registered pilot settings (R/pilot_config.R): 4 chains, 1000 + 1000, adapt_delta 0.95, max_treedepth 10
  baseline   = list(file = "m3_hier_r1.stan"),
  # (b)
  ad99_td12  = list(file = "m3_hier_r1.stan", adapt_delta = 0.99, max_treedepth = 12L),
  # (c)
  iter2000   = list(file = "m3_hier_r1.stan", iter_warmup = 2000L, iter_sampling = 2000L),
  # (e) sampling-efficiency changes that leave model and priors unchanged
  init05     = list(file = "m3_hier_r1.stan", init = 0.5),                 # inits uniform(-0.5, 0.5) on unconstrained scale
  dense      = list(file = "m3_hier_r1.stan", metric = "dense_e"),
  chol       = list(file = "m3_hier_r1_chol.stan"),                       # (tau_logdelta, rho) -> Cholesky row, Jacobian kept
  chol_dense = list(file = "m3_hier_r1_chol.stan", metric = "dense_e"),
  chol_iter2000 = list(file = "m3_hier_r1_chol.stan", iter_warmup = 2000L, iter_sampling = 2000L),
  # (d) reduce_sum over persons, 4 chains x 1 thread (only layout nproc = 4 allows with 4 chains)
  rs_4x1     = list(file = "m3_hier_r1_rs.stan", threads = 1L, data = list(grainsize = 10L)),
  #     scaling of the per-gradient cost: 1 chain (no R-hat; timing only) with 1, 2, 4 threads; and 2 chains x 2 threads
  ref_1x1    = list(file = "m3_hier_r1.stan", chains = 1L),
  rs_1x1     = list(file = "m3_hier_r1_rs.stan", threads = 1L, chains = 1L, data = list(grainsize = 10L)),
  rs_1x2     = list(file = "m3_hier_r1_rs.stan", threads = 2L, chains = 1L, data = list(grainsize = 10L)),
  rs_1x4     = list(file = "m3_hier_r1_rs.stan", threads = 4L, chains = 1L, data = list(grainsize = 10L)),
  rs_2x2     = list(file = "m3_hier_r1_rs.stan", threads = 2L, chains = 2L, data = list(grainsize = 10L)),
  # compile-flag variant: same model, CmdStan rebuilt with -march=native and STAN_NO_RANGE_CHECKS (see efficiency/flags.R)
  native     = list(file = "m3_hier_r1.stan", cpp = list(STAN_NO_RANGE_CHECKS = "true", CXXFLAGS_OPTIM = "-O3 -march=native -mtune=native"), suffix = "_native")
)
v <- V[[variant]]; if (is.null(v)) stop("unknown variant: ", variant)
cpp <- v$cpp %||% list()
if (!is.null(v$threads)) cpp$stan_threads <- TRUE
mod <- compile_variant(v$file, cpp, suffix = paste0("_", variant))
for (s in sets) {
  ar <- strsplit(s, ":")[[1]]
  d <- bench_data(ar[1], as.integer(ar[2]))
  data <- d$sd_m3; if (!is.null(v$data)) data <- c(data, v$data)
  extra <- list()
  if (!is.null(v$init)) extra$init <- v$init
  if (!is.null(v$metric)) extra$metric <- v$metric
  if (!is.null(v$threads)) extra$threads_per_chain <- v$threads
  do.call(run_variant, c(list(variant = variant, mod = mod, d = d, data = data,
                              chains = v$chains %||% 4L, parallel_chains = v$chains %||% 4L,
                              iter_warmup = v$iter_warmup %||% 1000L, iter_sampling = v$iter_sampling %||% 1000L,
                              adapt_delta = v$adapt_delta %||% 0.95, max_treedepth = v$max_treedepth %||% 10L), extra))
}
