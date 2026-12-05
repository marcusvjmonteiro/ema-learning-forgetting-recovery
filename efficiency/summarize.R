# Builds the markdown tables of docs/efficiency_report.md from results/efficiency/fits/*.csv.
# Usage: Rscript efficiency/summarize.R  -> results/efficiency/tables.md (+ summary.csv)
fs <- list.files(file.path("results", "efficiency", "fits"), pattern = "csv$", full.names = TRUE)
d <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE))
LOC <- c("mu_beta", "mu_alpha", "mu_logdelta")
PARS <- c(LOC, "tau_beta", "tau_alpha", "tau_logdelta", "rho")
d$ds <- sprintf("%s r%d %s", d$arm, d$rep, d$scheme)
d$ok <- d$rhat <= 1.01 & d$ess_bulk >= 400 & d$ess_tail >= 400
order_v <- c("baseline", "ad99_td12", "iter2000", "init05", "dense", "chol", "chol_dense", "chol_iter2000", "rs_4x1", "native")
vs <- c(intersect(order_v, unique(d$variant)), setdiff(unique(d$variant), order_v))
out <- character()
md_table <- function(df) {
  c(paste0("| ", paste(names(df), collapse = " | "), " |"), paste0("|", paste(rep("---", ncol(df)), collapse = "|"), "|"),
    apply(df, 1, function(r) paste0("| ", paste(r, collapse = " | "), " |")))
}

# 1. Fit-level summary
fit <- d[!duplicated(d[, c("variant", "arm", "rep")]), ]
fit$min_ess_all <- tapply(d$ess_bulk, paste(d$variant, d$arm, d$rep), min)[paste(fit$variant, fit$arm, fit$rep)]
fit$min_ess_loc <- with(d[d$par %in% LOC, ], tapply(pmin(ess_bulk, ess_tail), paste(variant, arm, rep), min))[paste(fit$variant, fit$arm, fit$rep)]
fit$worst <- sapply(seq_len(nrow(fit)), function(i) { x <- d[d$variant == fit$variant[i] & d$arm == fit$arm[i] & d$rep == fit$rep[i], ]; x$par[which.min(x$ess_bulk)] })
fit <- fit[order(match(fit$variant, vs), fit$arm != "arm2", fit$rep), ]
s1 <- data.frame(variant = fit$variant, data = fit$ds, `wall min` = sprintf("%.1f", fit$wall_s / 60),
                 `strict` = ifelse(fit$converged, "yes", "no"), `Amend.1 (loc)` = ifelse(fit$converged_loc, "yes", "no"),
                 `min bulk ESS (par)` = sprintf("%.0f (%s)", fit$min_ess_all, fit$worst),
                 `min ESS loc` = sprintf("%.0f", fit$min_ess_loc),
                 `div` = fit$n_div, `td sat` = sprintf("%d/%d", fit$n_td_sat, fit$max_treedepth),
                 `mean depth` = sprintf("%.1f", fit$mean_treedepth), `leapfrog/iter` = sprintf("%.0f", fit$mean_leapfrog),
                 `ms/leapfrog` = sprintf("%.2f", fit$ms_per_leapfrog), check.names = FALSE)
out <- c(out, "### Fit-level summary", "", md_table(s1), "")

# 2. Per-variant aggregate: mean wall time, convergence counts, min-ESS-per-minute (efficiency) under both rules
agg <- do.call(rbind, lapply(vs, function(v) { x <- fit[fit$variant == v, ]
  data.frame(variant = v, fits = nrow(x), `mean wall min` = sprintf("%.1f", mean(x$wall_s) / 60),
             `arm2 mean min` = sprintf("%.1f", mean(x$wall_s[x$arm == "arm2"]) / 60),
             `arm1 mean min` = if (any(x$arm == "arm1")) sprintf("%.1f", mean(x$wall_s[x$arm == "arm1"]) / 60) else "-",
             `strict conv` = sprintf("%d/%d", sum(x$converged), nrow(x)), `Amend.1 conv` = sprintf("%d/%d", sum(x$converged_loc), nrow(x)),
             `median min-ESS(all)/min` = sprintf("%.0f", median(x$min_ess_all / (x$wall_s / 60))),
             `median min-ESS(loc)/min` = sprintf("%.0f", median(x$min_ess_loc / (x$wall_s / 60))),
             `div total` = sum(x$n_div), check.names = FALSE) }))
out <- c(out, "### Per-variant aggregate", "", md_table(agg), "")

# 3. Per-parameter tables: R-hat / bulk ESS / tail ESS; '*' marks a parameter failing R-hat <= 1.01 or ESS >= 400
for (v in vs) {
  x <- d[d$variant == v, ]; dss <- unique(fit$ds[fit$variant == v])
  tab <- data.frame(parameter = PARS, rule = ifelse(PARS %in% LOC, "both", "strict only"))
  for (ds in dss) tab[[ds]] <- vapply(PARS, function(p) { r <- x[x$ds == ds & x$par == p, ]
    sprintf("%.3f / %.0f / %.0f%s", r$rhat, r$ess_bulk, r$ess_tail, if (r$ok) "" else " *") }, "")
  out <- c(out, sprintf("#### %s: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)", v), "", md_table(tab), "")
}
# 4. Posterior means agree across variants (sanity: same posterior)
pm <- reshape(d[, c("variant", "ds", "par", "mean")], idvar = c("ds", "par"), timevar = "variant", direction = "wide")
names(pm) <- sub("^mean\\.", "", names(pm))
pm <- pm[order(pm$ds, match(pm$par, PARS)), c("ds", "par", intersect(vs, names(pm)))]
pm[, -(1:2)] <- lapply(pm[, -(1:2)], function(z) sprintf("%.3f", z))
out <- c(out, "### Posterior means by variant (same posterior expected up to Monte Carlo error)", "", md_table(pm), "")
writeLines(out, file.path("results", "efficiency", "tables.md"))
write.csv(fit, file.path("results", "efficiency", "summary.csv"), row.names = FALSE)
cat(out[seq_len(min(length(out), 60))], sep = "\n")
