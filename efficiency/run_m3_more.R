# Extra variants chosen after the first results (separate file so that run_m3.R is not edited while it runs).
# Usage: Rscript efficiency/run_m3_more.R <variant> [arm2:1,...]
source(file.path("efficiency", "common.R"))
args <- commandArgs(trailingOnly = TRUE); variant <- args[1]
sets <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else paste0("arm2:", 1:3)
V <- list(
  # warmup is ~half the cost and 1000 warmup iterations already adapt well: spend the extra budget on sampling only
  is2000        = list(iter_sampling = 2000L),
  init05_is2000 = list(iter_sampling = 2000L, init = 0.5)
)
v <- V[[variant]]; if (is.null(v)) stop("unknown variant: ", variant)
mod <- compile_variant("m3_hier_r1.stan", suffix = paste0("_", variant))
for (s in sets) {
  ar <- strsplit(s, ":")[[1]]; d <- bench_data(ar[1], as.integer(ar[2]))
  extra <- if (!is.null(v$init)) list(init = v$init) else list()
  do.call(run_variant, c(list(variant = variant, mod = mod, d = d, iter_sampling = v$iter_sampling), extra))
}
