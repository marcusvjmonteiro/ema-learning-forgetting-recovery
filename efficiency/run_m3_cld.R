# Centred-log-delta variant (stan/m3_hier_r1_cld.stan), registered pilot sampler settings unless a budget is given.
# Usage: Rscript efficiency/run_m3_cld.R <variant: cld | cld_is2000> [arm2:1,...]
source(file.path("efficiency", "common.R"))
args <- commandArgs(trailingOnly = TRUE); variant <- args[1]
sets <- if (length(args) >= 2) strsplit(args[2], ",")[[1]] else paste0("arm2:", 1:3)
iter_s <- if (variant == "cld_is2000") 2000L else 1000L
mod <- compile_variant("m3_hier_r1_cld.stan", suffix = paste0("_", variant))
for (s in sets) { ar <- strsplit(s, ":")[[1]]; d <- bench_data(ar[1], as.integer(ar[2]))
  run_variant(variant, mod, d, iter_sampling = iter_s) }
