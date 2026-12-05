# Applies the registered go/no-go criteria (OSF section 8) to results/pilot. Thresholds from R/pilot_config.R (CRIT).
# A criterion is met only if the Monte Carlo interval (1.96 MCSE) lies on the good side of the threshold.
source(file.path("R", "pilot_config.R"))
dir_ <- if (length(commandArgs(TRUE)) >= 1) commandArgs(TRUE)[1] else file.path("results", "pilot")
d <- do.call(rbind, lapply(list.files(dir_, full.names = TRUE, pattern = "csv$"), read.csv, stringsAsFactors = FALSE))
cat(sprintf("Files: %d replications-arms; rows: %d\n", length(unique(paste(d$arm, d$rep))), nrow(d)))
mc <- function(x) { x <- x[is.finite(x)]; c(mean = mean(x), mcse = sd(x) / sqrt(length(x)), n = length(x)) }
mcp <- function(p, n) c(mean = p, mcse = sqrt(p * (1 - p) / n), n = n)
res <- list()
add <- function(id, desc, value, mcse, ok, note = "") res[[length(res) + 1]] <<- data.frame(criterion = id, description = desc,
  value = round(value, 4), mcse = round(mcse, 4), met = ok, note = note, stringsAsFactors = FALSE)

fits <- d[!duplicated(d[, c("arm", "rep", "method")]), c("arm", "rep", "method", "converged", "converged_loc", "runtime_s", "scheme", "n_signals", "n_occ")]
cat("\nConvergence by arm and method (strict = all population parameters, secondary; loc = mu_beta, mu_alpha, mu_logdelta, Amendment 1):\n"); print(aggregate(cbind(converged, converged_loc) ~ arm + method, fits, mean))
cat("\nMean occurrences per person (arm):\n"); print(aggregate(n_occ ~ arm, fits[!duplicated(fits[, c("arm", "rep")]), ], mean))
cat("\nMean signals per person (arm, scheme):\n"); print(aggregate(n_signals ~ arm + scheme, fits[!duplicated(fits[, c("arm", "rep")]), ], mean))

m3 <- d[d$arm == "arm2" & d$method == "M3", ]
conv <- fits[fits$arm == "arm2" & fits$method == "M3", ]
okrep <- conv$rep[conv$converged_loc]
pr <- mcp(mean(conv$converged_loc), nrow(conv))
add("3", "arm 2 M3 convergence (location parameters, Amendment 1) >= 95%", pr["mean"], pr["mcse"], pr["mean"] - 1.96 * pr["mcse"] >= CRIT$conv_min)

pop <- function(est, subset) { x <- m3[m3$estimand == est & m3$rep %in% subset, ]; x }
for (basis in c("conditional", "unconditional")) {
  sub <- if (basis == "conditional") okrep else conv$rep
  ld <- pop("mu_logdelta", sub); ma <- pop("mu_alpha", sub)
  b1 <- mc(ld$estimate - ld$truth); b2 <- mc((ma$estimate - ma$truth) / abs(ma$truth))
  add(paste0("1a (", basis, ")"), "abs bias of mu_logdelta <= 0.10", b1["mean"], b1["mcse"], abs(b1["mean"]) + 1.96 * b1["mcse"] <= CRIT$bias_logdelta)
  add(paste0("1b (", basis, ")"), "rel bias of mu_alpha <= 10%", b2["mean"], b2["mcse"], abs(b2["mean"]) + 1.96 * b2["mcse"] <= CRIT$relbias_alpha)
  for (est in c("mu_alpha", "mu_logdelta")) {
    x <- pop(est, sub); p <- mcp(mean(x$covered, na.rm = TRUE), sum(!is.na(x$covered)))
    if (basis == "unconditional") { # failure counts as non-coverage
      p <- mcp(sum(x$covered, na.rm = TRUE) / nrow(conv), nrow(conv))
    }
    add(paste0("2 ", est, " (", basis, ")"), "95% coverage in [0.90, 0.98]", p["mean"], p["mcse"],
        p["mean"] - 1.96 * p["mcse"] >= CRIT$cover_lo && p["mean"] + 1.96 * p["mcse"] <= CRIT$cover_hi)
  }
}
for (nm in c("alpha", "logdelta")) {
  s <- m3[m3$estimand == paste0(nm, "_spearman") & m3$rep %in% okrep, ]; v <- mc(s$estimate)
  add(paste0("4 ", nm, " Spearman"), "mean individual Spearman >= 0.70", v["mean"], v["mcse"], v["mean"] - 1.96 * v["mcse"] >= CRIT$spearman_min)
  s <- m3[m3$estimand == paste0(nm, "_ind_coverage") & m3$rep %in% okrep, ]; v <- mc(s$estimate)
  add(paste0("4 ", nm, " indiv. coverage"), "mean individual coverage in [0.90, 0.98]", v["mean"], v["mcse"],
      v["mean"] - 1.96 * v["mcse"] >= CRIT$cover_lo && v["mean"] + 1.96 * v["mcse"] <= CRIT$cover_hi)
}
# criterion 5: contrast between arms, matched by replication index
sdl <- function(arm) { x <- d[d$arm == arm & d$method == "M3" & d$estimand == "mu_logdelta", c("rep", "se")]; setNames(x$se, x$rep) }
s1 <- sdl("arm1"); s2 <- sdl("arm2"); reps <- intersect(names(s1), names(s2)); ratio <- s1[reps] / s2[reps]
p <- mcp(mean(ratio >= CRIT$sd_ratio_min), length(ratio))
add("5a", "share of reps with SD ratio (arm1/arm2) >= 2 is >= 90%", p["mean"], p["mcse"], p["mean"] - 1.96 * p["mcse"] >= CRIT$sd_ratio_share,
    sprintf("median ratio %.2f", median(ratio)))
rc <- d[d$arm == "arm1" & d$method == "M3" & d$estimand == "ridge_cor_mu", ]; v <- mc(rc$estimate)
add("5b", "posterior cor(mu_alpha, mu_logdelta) in arm 1 >= 0.5", v["mean"], v["mcse"], v["mean"] - 1.96 * v["mcse"] >= CRIT$ridge_cor_min)
c1 <- d[d$arm == "arm1" & d$method == "C1" & d$estimand == "lag1_effect", ]; v <- mc((c1$estimate - c1$truth) / c1$truth)
add("5c", "C1 recovers Delta(u1): |rel bias| <= 10%", v["mean"], v["mcse"], abs(v["mean"]) + 1.96 * v["mcse"] <= CRIT$c1_relbias)

out <- do.call(rbind, res); print(out, row.names = FALSE)
met <- function(pattern) all(out$met[grepl(pattern, out$criterion)])
c123 <- all(out$met[out$criterion %in% c("3") | grepl("^1[ab] \\(conditional\\)|^2 .*\\(conditional\\)", out$criterion)])
c4 <- all(out$met[grepl("^4", out$criterion)]); c5 <- all(out$met[grepl("^5", out$criterion)])
cat(sprintf("\nCriteria 1-3 (conditional): %s | 4: %s | 5: %s\n", c123, c4, c5))
decision <- if (c123 && c4 && c5) "GO-COMPLETE" else if (c123 && c5) "GO-POPULATION" else "NO-GO / PIVOT"
cat("DECISION (as registered):", decision, "\n")
write.csv(out, file.path(dirname(dir_), "pilot_criteria.csv"), row.names = FALSE)
