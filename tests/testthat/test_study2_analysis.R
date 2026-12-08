# Study 2 analysis script on synthetic replication rows with known answers (no Stan needed).
source(file.path("..", "..", "R", "study2_analysis.R"))

fake_rows <- function(scheme, rep, sp_alpha, ridge, conv = TRUE, failed = FALSE, cov_mu = 1) {
  base <- data.frame(cell_id = 1L, arm = scheme, rep = rep, seed = 1L, scheme = scheme, N = 100L, n_signals = 100, n_occ = 40,
                     method = "M3", stringsAsFactors = FALSE)
  mk <- function(level, estimand, truth = NA, estimate = NA, se = NA, covered = NA)
    cbind(base, data.frame(level = level, estimand = estimand, truth = truth, estimate = estimate, se = se, lo = NA, hi = NA,
                           covered = covered, extra = NA, stringsAsFactors = FALSE))
  r <- if (failed) mk("fit", "fit_failed") else rbind(
    mk("population", "mu_alpha", 1, 1.05, 0.2, cov_mu), mk("population", "mu_logdelta", log(0.5), log(0.5) + 0.02, 0.3, cov_mu),
    mk("individual", "alpha_spearman", estimate = sp_alpha), mk("individual", "logdelta_spearman", estimate = 0.6),
    mk("individual", "alpha_ind_coverage", estimate = 0.95), mk("individual", "logdelta_ind_coverage", estimate = 0.94),
    mk("individual", "alpha_nrmse", estimate = 0.9), mk("individual", "logdelta_nrmse", estimate = 0.8),
    mk("individual", "alpha_shrinkage", estimate = 0.4), mk("individual", "logdelta_shrinkage", estimate = 0.5),
    mk("ridge", "ridge_cor_mu", estimate = ridge), mk("ridge", "ridge_mean_person_cor", estimate = 0.3))
  r$converged <- conv && !failed; r$converged_loc <- conv && !failed; r$runtime_s <- 1
  r$error <- if (failed) "boom" else ""
  r
}

build <- function(spec, R = 100, seed = 1) {
  set.seed(seed)
  do.call(rbind, lapply(names(spec), function(s) do.call(rbind, lapply(seq_len(R), function(i) {
    p <- spec[[s]]
    fake_rows(s, i, p$sp + rnorm(1, 0, 0.05), p$ridge + rnorm(1, 0, 0.05),
              conv = i > round(R * p$fail), failed = i <= round(R * p$err))
  }))))
}

test_that("H1-H4 decisions follow the registered rule", {
  d <- build(list(fixed = list(sp = 0.30, ridge = 0.85, fail = 0.1, err = 0), random = list(sp = 0.45, ridge = 0.70, fail = 0.1, err = 0),
                  twolag = list(sp = 0.40, ridge = 0.88, fail = 0.05, err = 0), eventcont = list(sp = 0.30, ridge = 0.80, fail = 0.1, err = 0)))
  d$scheme <- d$arm
  pt <- performance_table(d); h <- hypotheses(pt)
  expect_equal(h$decision[h$hypothesis == "H1"], "supported")
  expect_equal(h$decision[h$hypothesis == "H2"], "inconclusive")
  expect_equal(h$decision[h$hypothesis == "H3"], "supported")
  expect_equal(h$decision[h$hypothesis == "H4" & h$contrast == "all four schemes"], "supported")
  # unconditional Spearman = conditional * convergence rate (non-converged counted as 0)
  c_ <- get_m(pt, "fixed", "alpha_spearman", "conditional"); u_ <- get_m(pt, "fixed", "alpha_spearman", "unconditional")
  expect_equal(unname(u_["mean"]), unname(c_["mean"]) * 0.9, tolerance = 1e-10)
  expect_equal(unname(get_m(pt, "fixed", "convergence_loc", "all_reps")["mean"]), 0.9)
})

test_that("refuted directions, execution errors and H4 refutation", {
  d <- build(list(fixed = list(sp = 0.80, ridge = 0.50, fail = 0, err = 0), random = list(sp = 0.60, ridge = 0.80, fail = 0, err = 0),
                  twolag = list(sp = 0.85, ridge = 0.5, fail = 0, err = 0), eventcont = list(sp = 0.80, ridge = 0.5, fail = 0, err = 0.5)))
  d$scheme <- d$arm
  ft <- fit_table(d); expect_equal(sum(!ft$ran), 50); expect_false(any(ft$converged_loc[!ft$ran]))
  pt <- performance_table(d, ft); h <- hypotheses(pt)
  expect_equal(h$decision[h$hypothesis == "H1"], "refuted")
  expect_equal(h$decision[h$hypothesis == "H2"], "refuted")      # half the eventcont fits failed: unconditional ~0.40
  expect_equal(h$decision[h$hypothesis == "H3"], "refuted")
  expect_equal(h$decision[h$hypothesis == "H4" & h$contrast == "all four schemes"], "refuted")
  expect_equal(unname(get_m(pt, "eventcont", "execution_error", "all_reps")["mean"]), 0.5)
  expect_equal(unname(get_m(pt, "eventcont", "mu_alpha_coverage", "unconditional")["mean"]), 0.5)
})

test_that("rank agreement reads the expected-information table", {
  d <- build(list(fixed = list(sp = 0.2, ridge = 0.8, fail = 0, err = 0), random = list(sp = 0.4, ridge = 0.7, fail = 0, err = 0),
                  twolag = list(sp = 0.3, ridge = 0.8, fail = 0, err = 0), eventcont = list(sp = 0.5, ridge = 0.7, fail = 0, err = 0)), R = 20)
  d$scheme <- d$arm
  ra <- rank_agreement(performance_table(d), file.path("..", "..", "estudo2", "fisher_info_results.csv"))
  expect_equal(nrow(ra), 4); expect_equal(ra$spearman_rank_agreement[1], 1)
})
