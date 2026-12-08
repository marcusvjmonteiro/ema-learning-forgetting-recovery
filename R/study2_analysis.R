# Study 2 analysis functions (pre-registration estudo2/preregistro_estudo2.md, sections 6-7).
# Pure functions on the tidy replication rows written by R/pilot.R (one CSV per scheme x replication).
# Frozen at tag study2-v1 with the rest of the code, before any Study 2 replication is fitted.
#
# Operational choices fixed here, before any result (they fill details the registration leaves implicit):
#  (a) Convergence = location rule of Amendment 1 (`converged_loc`); the strict rule is reported as secondary.
#  (b) "Unconditional" individual measures (section 6): every replication counts; a replication whose fit did
#      not converge or failed to run contributes Spearman 0 and individual coverage 0 ("no estimate and
#      non-coverage"). These are the measures of H1, H2 and H4.
#  (c) Population coverage, unconditional: non-convergence counts as non-coverage. Bias, posterior SD, nRMSE,
#      shrinkage and the ridge correlation have no "zero" value, so their second basis is "all fits with an
#      estimate" (converged or not, excluding execution errors), labelled `all_fits`.
#  (d) H3 compares the posterior correlation of (mu_alpha, mu_logdelta) on converged fits (conditional),
#      because the posterior of a non-converged fit does not describe the posterior; the all_fits version is
#      reported beside it without a test decision.
#  (e) Monte Carlo SE: SD / sqrt(n) for means over replications; sqrt(p(1-p)/n) for proportions.
#  (f) Decision (section 7): difference +/- 1.96 * sqrt(MCSE1^2 + MCSE2^2) wholly on the predicted side of zero =
#      supported; wholly on the other side = refuted; otherwise inconclusive. H4: supported if the upper end of
#      the 95% Monte Carlo interval of the unconditional mean Spearman of alpha is below 0.70 in all four
#      schemes; refuted for a scheme if its lower end is at or above 0.70; otherwise inconclusive.

S2_SCHEMES <- c("fixed", "random", "twolag", "eventcont")

load_study2 <- function(dir_) {
  fs <- list.files(dir_, full.names = TRUE, pattern = "^(fixed|random|twolag|eventcont)_rep[0-9]{3}\\.csv$")
  if (!length(fs)) stop("no Study 2 replication files in ", dir_)
  d <- do.call(rbind, lapply(fs, read.csv, stringsAsFactors = FALSE))
  d <- d[d$method == "M3", ]
  d$scheme <- d$arm
  d
}

# One row per (scheme, rep): convergence flags and whether the fit ran.
fit_table <- function(d) {
  f <- d[!duplicated(d[, c("scheme", "rep")]), c("scheme", "rep", "converged", "converged_loc", "n_signals", "n_occ", "runtime_s", "error")]
  failed <- unique(d[d$estimand == "fit_failed", c("scheme", "rep")])
  f$ran <- !paste(f$scheme, f$rep) %in% paste(failed$scheme, failed$rep)
  f$converged <- as.logical(f$converged) & f$ran
  f$converged_loc <- as.logical(f$converged_loc) & f$ran
  f[order(match(f$scheme, S2_SCHEMES), f$rep), ]
}

mc_mean <- function(x) { x <- x[is.finite(x)]; n <- length(x)
  c(mean = if (n) mean(x) else NA_real_, mcse = if (n > 1) sd(x) / sqrt(n) else NA_real_, n = n) }
mc_prop <- function(x) { x <- as.logical(x); n <- length(x); p <- mean(x)
  c(mean = p, mcse = sqrt(p * (1 - p) / n), n = n) }

# Per-replication value of one estimand column (estimate, se or covered), aligned to the fit table.
rep_values <- function(d, ft, estimand, col = "estimate") {
  x <- d[d$estimand == estimand, c("scheme", "rep", col)]
  key <- paste(ft$scheme, ft$rep)
  v <- x[[col]][match(key, paste(x$scheme, x$rep))]
  as.numeric(v)
}

# Long table of performance measures: scheme x measure x basis.
performance_table <- function(d, ft = fit_table(d)) {
  out <- list()
  add <- function(scheme, measure, basis, v) out[[length(out) + 1]] <<-
    data.frame(scheme = scheme, measure = measure, basis = basis, mean = unname(v["mean"]),
               mcse = unname(v["mcse"]), n = unname(v["n"]), stringsAsFactors = FALSE)
  for (s in S2_SCHEMES) {
    i <- ft$scheme == s
    if (!any(i)) next
    f <- ft[i, ]; ok <- f$converged_loc; ran <- f$ran
    add(s, "convergence_loc", "all_reps", mc_prop(ok))
    add(s, "convergence_strict", "all_reps", mc_prop(f$converged))
    add(s, "execution_error", "all_reps", mc_prop(!ran))
    add(s, "signals_per_person", "all_reps", mc_mean(f$n_signals))
    add(s, "occurrences_per_person", "all_reps", mc_mean(f$n_occ))
    dd <- d[d$scheme == s, ]
    # individual: Spearman and individual coverage (zero-imputed unconditional basis, rule b)
    for (nm in c("alpha", "logdelta")) for (m in c("spearman", "ind_coverage")) {
      v <- rep_values(dd, f, paste0(nm, "_", m))
      add(s, paste0(nm, "_", m), "conditional", mc_mean(v[ok]))
      add(s, paste0(nm, "_", m), "unconditional", mc_mean(ifelse(ok & is.finite(v), v, 0)))
    }
    for (nm in c("alpha", "logdelta")) for (m in c("nrmse", "shrinkage")) {
      v <- rep_values(dd, f, paste0(nm, "_", m))
      add(s, paste0(nm, "_", m), "conditional", mc_mean(v[ok]))
      add(s, paste0(nm, "_", m), "all_fits", mc_mean(v[ran]))
    }
    # population: bias, coverage, posterior SD
    for (par in c("mu_alpha", "mu_logdelta")) {
      est <- rep_values(dd, f, par); tru <- rep_values(dd, f, par, "truth")
      cov <- rep_values(dd, f, par, "covered"); psd <- rep_values(dd, f, par, "se")
      add(s, paste0(par, "_bias"), "conditional", mc_mean((est - tru)[ok]))
      add(s, paste0(par, "_bias"), "all_fits", mc_mean((est - tru)[ran]))
      add(s, paste0(par, "_coverage"), "conditional", mc_prop(cov[ok] == 1))
      add(s, paste0(par, "_coverage"), "unconditional", mc_prop(ok & is.finite(cov) & cov == 1))
      add(s, paste0(par, "_posterior_sd"), "conditional", mc_mean(psd[ok]))
      add(s, paste0(par, "_posterior_sd"), "all_fits", mc_mean(psd[ran]))
    }
    for (m in c("ridge_cor_mu", "ridge_mean_person_cor")) {
      v <- rep_values(dd, f, m)
      add(s, m, "conditional", mc_mean(v[ok]))
      add(s, m, "all_fits", mc_mean(v[ran]))
    }
  }
  do.call(rbind, out)
}

get_m <- function(pt, scheme, measure, basis) {
  r <- pt[pt$scheme == scheme & pt$measure == measure & pt$basis == basis, ]
  if (nrow(r) != 1) return(c(mean = NA_real_, mcse = NA_real_, n = 0))
  c(mean = r$mean, mcse = r$mcse, n = r$n)
}

# Directional contrast a - b; direction "+" means predicted a > b.
contrast <- function(pt, a, b, measure, basis, direction = "+", z = 1.96) {
  A <- get_m(pt, a, measure, basis); B <- get_m(pt, b, measure, basis)
  dif <- A["mean"] - B["mean"]; se <- sqrt(A["mcse"]^2 + B["mcse"]^2)
  lo <- dif - z * se; hi <- dif + z * se
  sgn <- if (direction == "+") 1 else -1
  dec <- if (!is.finite(lo) || !is.finite(hi)) "not evaluable" else
    if (sgn * lo > 0 && sgn * hi > 0) "supported" else if (sgn * lo < 0 && sgn * hi < 0) "refuted" else "inconclusive"
  data.frame(contrast = paste(a, "-", b), measure = measure, basis = basis, predicted = if (sgn > 0) "> 0" else "< 0",
             difference = unname(dif), mcse = unname(se), lo = unname(lo), hi = unname(hi), decision = dec,
             stringsAsFactors = FALSE)
}

hypotheses <- function(pt, crit = list(z = 1.96, spearman_ceiling = 0.70)) {
  z <- crit$z
  h <- rbind(
    cbind(hypothesis = "H1", contrast(pt, "random", "fixed", "alpha_spearman", "unconditional", "+", z)),
    cbind(hypothesis = "H2", contrast(pt, "eventcont", "fixed", "alpha_spearman", "unconditional", "+", z)),
    cbind(hypothesis = "H3", contrast(pt, "random", "fixed", "ridge_cor_mu", "conditional", "-", z)))
  h4 <- do.call(rbind, lapply(S2_SCHEMES, function(s) {
    v <- get_m(pt, s, "alpha_spearman", "unconditional")
    lo <- v["mean"] - z * v["mcse"]; hi <- v["mean"] + z * v["mcse"]
    dec <- if (!is.finite(hi)) "not evaluable" else if (hi < crit$spearman_ceiling) "supported" else
      if (lo >= crit$spearman_ceiling) "refuted" else "inconclusive"
    data.frame(hypothesis = "H4", contrast = paste(s, "vs 0.70"), measure = "alpha_spearman", basis = "unconditional",
               predicted = "< 0.70", difference = unname(v["mean"]) - crit$spearman_ceiling, mcse = unname(v["mcse"]),
               lo = unname(lo), hi = unname(hi), decision = dec, stringsAsFactors = FALSE)
  }))
  overall <- if (all(h4$decision == "supported")) "supported" else if (any(h4$decision == "refuted")) "refuted" else
    if (any(h4$decision == "not evaluable")) "not evaluable" else "inconclusive"
  h4 <- rbind(h4, data.frame(hypothesis = "H4", contrast = "all four schemes", measure = "alpha_spearman",
                             basis = "unconditional", predicted = "< 0.70 in all", difference = NA, mcse = NA, lo = NA,
                             hi = NA, decision = overall, stringsAsFactors = FALSE))
  rbind(h, h4)
}

# Exploratory (section 7, no test decision): all other pairwise contrasts; rank agreement with the expected information.
exploratory_contrasts <- function(pt) {
  pairs <- combn(S2_SCHEMES, 2, simplify = FALSE)
  out <- list()
  for (p in pairs) for (m in c("alpha_spearman", "logdelta_spearman")) out[[length(out) + 1]] <- contrast(pt, p[2], p[1], m, "unconditional", "+")
  for (p in pairs) out[[length(out) + 1]] <- contrast(pt, p[2], p[1], "ridge_cor_mu", "conditional", "-")
  x <- do.call(rbind, out); x$decision <- NULL; x$predicted <- NULL
  x
}

rank_agreement <- function(pt, info_csv) {
  inf <- read.csv(info_csv, stringsAsFactors = FALSE)
  inf <- inf[inf$scheme %in% S2_SCHEMES, ]
  sp <- vapply(inf$scheme, function(s) get_m(pt, s, "alpha_spearman", "unconditional")["mean"], numeric(1))
  data.frame(scheme = inf$scheme, asymptotic_se_alpha = inf$se_alpha, observed_spearman_alpha = unname(sp),
             rank_se = rank(inf$se_alpha), rank_spearman_desc = rank(-sp),
             spearman_rank_agreement = suppressWarnings(cor(-inf$se_alpha, sp, method = "spearman")),
             stringsAsFactors = FALSE)
}
