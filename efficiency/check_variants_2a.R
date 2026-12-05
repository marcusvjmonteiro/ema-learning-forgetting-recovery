# Validation of Stan variants (rule 2 of the efficiency sprint).
# (2a)  exactly the registered test (tests/testthat/test_stan_m3.R, 2a): ll_total from generated quantities == closed-form
#       sum of Prop. 3.1 at fixed parameters, tolerance 1e-5 (6 significant digits in the CmdStan CSV).
# (2a') the registered test checks only the generated-quantities loop, not the model block that the sampler uses.
#       2a' checks the MODEL BLOCK: CmdStan `method=log_prob` gives lp(theta) with prior_only = 0 and = 1 at the same
#       theta; the priors and Jacobians are identical in both, so the difference is the model-block log-likelihood,
#       compared with the same closed-form sum (double precision, tolerance 1e-8 relative).
#       Also compares the gradient of lp on the unconstrained scale with the reference model where the parameter
#       space is the same.
# Usage: Rscript efficiency/check_variants_2a.R   (writes results/efficiency/check_2a.csv)
source(file.path("efficiency", "common.R"))
library(jsonlite)

pan <- simulate_panel(31, 7, 0, N = 5, T = 40, dt = 1, scheme = "twolag", mu_alpha = 0.9, delta_dt = 0.3)
pri <- default_priors(1, 0.3)
sd_base <- build_stan_data_m3(pan, pri, compute_loglik = 1L)
set.seed(5)
init <- list(mu_beta = -0.4, mu_alpha = 0.8, mu_logdelta = log(0.3), tau_beta = 0.3, tau_alpha = 0.3,
             tau_logdelta = 0.4, rho = 0.3, z_beta = rnorm(5), z_alpha = rnorm(5), z_delta = rnorm(5))
a <- init$mu_alpha + init$tau_alpha * init$z_alpha
ld <- init$mu_logdelta + init$tau_logdelta * (init$rho * init$z_alpha + sqrt(1 - init$rho^2) * init$z_delta)
b <- init$mu_beta + init$tau_beta * init$z_beta
pp <- prep_panel(pan); ll_closed <- 0
for (i in seq_len(5)) {
  d <- pp$panel[pp$pid == i, ]; ev <- d$y == 1
  L <- logit_direct_sum(b[i], a[i], exp(ld[i]), d$time[ev], d$mark[ev], d$time)
  ll_closed <- ll_closed + sum(d$y * L - log1p(exp(L)))
}

# CmdStan standalone log_prob at constrained parameter values; returns lp and gradient (unconstrained scale).
cmdstan_log_prob <- function(mod, data, pars, jacobian = TRUE, threads = 1L) {
  dir <- tempfile("lp"); dir.create(dir)
  write_stan_json(data, file.path(dir, "data.json")); write_stan_json(pars, file.path(dir, "pars.json"))
  out <- file.path(dir, "lp.csv")
  r <- processx::run(mod$exe_file(), c("method=log_prob", paste0("constrained_params=", file.path(dir, "pars.json")),
                                         paste0("jacobian=", as.integer(jacobian)), "data", paste0("file=", file.path(dir, "data.json")),
                                         "output", paste0("file=", out), "sig_figs=18", paste0("num_threads=", threads)), error_on_status = FALSE)
  if (r$status != 0) stop("log_prob failed: ", r$stderr, r$stdout)
  x <- read.csv(out, comment.char = "#")
  list(lp = x$lp__[1], grad = as.numeric(x[1, -1]))
}

check_one <- function(name, file, extra_data = list(), map_init = identity, cpp_options = list()) {
  mod <- compile_variant(file, cpp_options, suffix = paste0("_", name))
  sd1 <- c(sd_base, extra_data)
  ini <- map_init(init)
  thr <- if (isTRUE(cpp_options$stan_threads)) 2L else NULL
  fit <- mod$sample(data = sd1, fixed_param = TRUE, init = list(ini), chains = 1, iter_sampling = 1,
                    iter_warmup = 0, refresh = 0, show_messages = FALSE, sig_figs = 18, threads_per_chain = thr)
  ll_gq <- as.numeric(fit$draws("ll_total", format = "draws_matrix"))
  sd0 <- sd1; sd0$prior_only <- 1L
  nt <- if (is.null(thr)) 1L else thr
  l1 <- cmdstan_log_prob(mod, sd1, ini, threads = nt); l0 <- cmdstan_log_prob(mod, sd0, ini, threads = nt)
  ll_model <- l1$lp - l0$lp
  list(row = data.frame(variant = name, file = file, ll_closed = ll_closed, ll_gq = ll_gq, ll_model = ll_model,
                        rel_err_2a = abs(ll_gq - ll_closed) / abs(ll_closed),
                        rel_err_2a_model = abs(ll_model - ll_closed) / abs(ll_closed),
                        pass_2a = isTRUE(all.equal(ll_gq, ll_closed, tolerance = 1e-5)),
                        pass_2a_model = abs(ll_model - ll_closed) / abs(ll_closed) < 1e-8,
                        lp_full = l1$lp, stringsAsFactors = FALSE),
       grad = l1$grad)
}

to_chol <- function(x) { x$l21 <- x$tau_logdelta * x$rho; x$l22 <- x$tau_logdelta * sqrt(1 - x$rho^2)
  x$tau_logdelta <- NULL; x$rho <- NULL; x }

res <- list()
res$ref <- check_one("reference", "m3_hier_r1.stan")
if (file.exists("stan/m3_hier_r1_rs.stan")) {
  res$rs <- check_one("reduce_sum", "m3_hier_r1_rs.stan", list(grainsize = 1L))
  res$rs_thr <- check_one("reduce_sum_threads", "m3_hier_r1_rs.stan", list(grainsize = 1L), cpp_options = list(stan_threads = TRUE))
}
if (file.exists("stan/m3_hier_r1_chol.stan")) res$chol <- check_one("chol_tau_rho", "m3_hier_r1_chol.stan", map_init = to_chol)
to_cld <- function(x) { x$logdelta_p <- x$mu_logdelta + x$tau_logdelta * (x$rho * x$z_alpha + sqrt(1 - x$rho^2) * x$z_delta)
  x$z_delta <- NULL; x }
if (file.exists("stan/m3_hier_r1_cld.stan")) res$cld <- check_one("centred_logdelta", "m3_hier_r1_cld.stan", map_init = to_cld)
if (file.exists("stan/m3_hier_r1_fast.stan")) res$fast <- check_one("fast", "m3_hier_r1_fast.stan")

tab <- do.call(rbind, lapply(res, `[[`, "row"))
# Gradient agreement with the reference where the unconstrained parameter space is identical
tab$max_abs_grad_diff_vs_ref <- vapply(res, function(r) if (length(r$grad) == length(res$ref$grad)) max(abs(r$grad - res$ref$grad)) else NA_real_, 0)
tab$lp_diff_vs_ref <- tab$lp_full - res$ref$row$lp_full
tab$max_abs_grad_diff_vs_ref[tab$variant %in% c("chol_tau_rho", "centred_logdelta")] <- NA  # different unconstrained space: not comparable
tab$lp_diff_vs_ref[tab$variant %in% c("chol_tau_rho", "centred_logdelta")] <- NA
print(tab, digits = 12, row.names = FALSE)
write.csv(tab, file.path(EFF_DIR, "check_2a.csv"), row.names = FALSE)

# Prior check for the reparametrised variants: with prior_only = 1 the prior of (tau_logdelta, rho, log delta_1) must be
# the registered one. 4 chains x 20000 draws from each model; quantiles and two-sample KS (thinned by 10).
prior_variants <- list(chol_tau_rho = "m3_hier_r1_chol.stan", centred_logdelta = "m3_hier_r1_cld.stan")
prior_variants <- prior_variants[file.exists(file.path("stan", unlist(prior_variants)))]
if (length(prior_variants)) {
  sdp <- sd_base; sdp$prior_only <- 1L; sdp$compute_loglik <- 0L
  vars <- c("tau_logdelta", "rho", "logdelta_p[1]")
  draw_prior <- function(file, name) {
    m <- compile_variant(file, suffix = paste0("_", name))
    f <- m$sample(data = sdp, chains = 4, parallel_chains = 4, iter_warmup = 2000, iter_sampling = 20000, seed = 11,
                  refresh = 0, show_messages = FALSE, adapt_delta = 0.99)
    list(d = posterior::as_draws_df(f$draws(vars)), div = sum(f$diagnostic_summary(quiet = TRUE)$num_divergent))
  }
  pr <- draw_prior("m3_hier_r1.stan", "reference")
  thin <- function(x) x[seq(1, length(x), by = 10)]
  q <- c(0.05, 0.25, 0.5, 0.75, 0.95)
  ptab <- do.call(rbind, lapply(names(prior_variants), function(nm) {
    pc <- draw_prior(prior_variants[[nm]], nm)
    do.call(rbind, lapply(vars, function(v) data.frame(variant = nm, par = v, q = q, reference = quantile(pr$d[[v]], q),
      variant_q = quantile(pc$d[[v]], q), ks_p = suppressWarnings(ks.test(thin(pr$d[[v]]), thin(pc$d[[v]]))$p.value),
      div_ref = pr$div, div_variant = pc$div, row.names = NULL)))
  }))
  # analytic reference: tau ~ half-N(0, 1); rho ~ N(0, 0.5) truncated to (-1, 1)
  ptab$analytic <- ifelse(ptab$par == "tau_logdelta", qnorm(0.5 + ptab$q / 2, 0, sd_base$prior_tau_logdelta_sd),
                   ifelse(ptab$par == "rho", qnorm(pnorm(-1, 0, 0.5) + ptab$q * (pnorm(1, 0, 0.5) - pnorm(-1, 0, 0.5)), 0, 0.5), NA))
  print(ptab, digits = 4, row.names = FALSE)
  write.csv(ptab, file.path(EFF_DIR, "check_prior_variants.csv"), row.names = FALSE)
}
