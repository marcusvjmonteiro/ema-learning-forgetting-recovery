# Equivalence of stan/m3_hier_r1_rs.stan (reduce_sum, dt_eff) and stan/m3_hier_r1.stan (reference). Not part of the pilot.
# Usage: Rscript tools/equivalence_rs.R      -> prints markdown tables and writes results/equivalence_rs_tables.md
# (1) lp__ and gradient from CmdStan `method=log_prob` at identical fixed parameters (same data), with/without Jacobian,
#     prior_only 0/1 (their difference isolates the likelihood), rs with 1 and 3 threads.
# (2) posterior means, same data and seed (mini-size panels, all four schemes): difference in units of the combined MCSE.
for (f in c("m3_generator.R", "stan_data.R", "fit_models.R", "pilot_config.R", "pilot.R")) source(file.path("R", f))
suppressPackageStartupMessages({ library(cmdstanr); library(posterior); library(jsonlite) })
ref <- compile_models("stan", "m3_hier_r1.stan")$m3
rs  <- compile_models("stan", "m3_hier_r1_rs.stan")$m3
out <- character()
say <- function(...) { x <- paste0(...); cat(x, "\n"); out <<- c(out, x) }

# ---- data: mini-size panels, one per arm/scheme -------------------------------------------------------------------
mk <- function(arm_name, rep) { arm <- MINI$arms[[arm_name]]; sm <- sim_arm(MINI, arm, rep)
  list(name = sprintf("%s rep%d (%s)", arm_name, rep, sm$scheme), seed = rep_seed(MINI, arm$cell_id, rep),
       sd = build_stan_data_m3(sm$panel, default_priors(MINI$dt, MINI$prior_dt_guess))) }
datasets <- list(mk("arm1", 1), mk("arm2", 1), mk("arm2", 2), mk("arm2", 3))

# ---- (1) log_prob --------------------------------------------------------------------------------------------------
lp_run <- function(mod, data, pars, jac, threads = 1L) {
  d <- tempfile("lp"); dir.create(d)
  write_stan_json(data, file.path(d, "data.json")); write_stan_json(pars, file.path(d, "pars.json"))
  o <- file.path(d, "lp.csv")
  r <- processx::run(mod$exe_file(), c("method=log_prob", paste0("constrained_params=", file.path(d, "pars.json")),
        paste0("jacobian=", jac), "data", paste0("file=", file.path(d, "data.json")), "output", paste0("file=", o),
        "sig_figs=18", paste0("num_threads=", threads)), error_on_status = FALSE)
  if (r$status != 0) stop("log_prob failed: ", r$stderr, r$stdout)
  x <- read.csv(o, comment.char = "#"); list(lp = x$lp__[1], grad = as.numeric(x[1, -1]))
}
set.seed(20261206)
draw_pars <- function(N, extreme = FALSE) { s <- if (extreme) 2 else 1
  list(mu_beta = rnorm(1, 0, s), mu_alpha = rnorm(1, 0, s), mu_logdelta = rnorm(1, -0.7, s), tau_beta = rexp(1, 2) * s,
       tau_alpha = rexp(1, 2) * s, tau_logdelta = rexp(1, 1) * s, rho = runif(1, -0.9, 0.9),
       z_beta = rnorm(N), z_alpha = rnorm(N), z_delta = rnorm(N)) }
rows <- list()
for (di in seq_along(datasets)) {
  d <- datasets[[di]]; N <- d$sd$N
  for (k in 1:6) {
    pars <- draw_pars(N, extreme = k > 4)
    for (po in 0:1) for (jac in 0:1) {
      dd <- d$sd; dd$prior_only <- po; dd$grainsize <- 10L
      a <- lp_run(ref, dd, pars, jac); b1 <- lp_run(rs, dd, pars, jac, 1L); b3 <- lp_run(rs, dd, pars, jac, 3L)
      rows[[length(rows) + 1]] <- data.frame(data = d$name, point = k, prior_only = po, jacobian = jac, lp_ref = a$lp, lp_rs1 = b1$lp, lp_rs3 = b3$lp,
        rel_lp_rs1 = abs(b1$lp - a$lp) / max(1, abs(a$lp)), rel_lp_rs3 = abs(b3$lp - a$lp) / max(1, abs(a$lp)),
        max_grad_rs1 = max(abs(b1$grad - a$grad) / pmax(1, abs(a$grad))), max_grad_rs3 = max(abs(b3$grad - a$grad) / pmax(1, abs(a$grad))))
    }
  }
}
L <- do.call(rbind, rows)
# likelihood only: lp(prior_only = 0) - lp(prior_only = 1), jacobian = 1
w <- merge(L[L$prior_only == 0 & L$jacobian == 1, c("data", "point", "lp_ref", "lp_rs1", "lp_rs3")],
           L[L$prior_only == 1 & L$jacobian == 1, c("data", "point", "lp_ref", "lp_rs1", "lp_rs3")], by = c("data", "point"), suffixes = c("", "_p"))
w$ll_ref <- w$lp_ref - w$lp_ref_p; w$ll_rs1 <- w$lp_rs1 - w$lp_rs1_p; w$ll_rs3 <- w$lp_rs3 - w$lp_rs3_p
w$rel_ll <- pmax(abs(w$ll_rs1 - w$ll_ref), abs(w$ll_rs3 - w$ll_ref)) / abs(w$ll_ref)
say("### (1) log_prob at identical fixed parameters (", nrow(L), " evaluations: ", length(datasets), " datasets x 6 points x prior_only{0,1} x jacobian{0,1})")
say("")
say("| quantity | max over all evaluations |")
say("|---|---|")
say(sprintf("| relative error of lp__ (rs, 1 thread, vs reference) | %.2e |", max(L$rel_lp_rs1)))
say(sprintf("| relative error of lp__ (rs, 3 threads, vs reference) | %.2e |", max(L$rel_lp_rs3)))
say(sprintf("| relative error of the likelihood alone, lp(prior_only=0) - lp(prior_only=1), rs 1 and 3 threads | %.2e |", max(w$rel_ll)))
say(sprintf("| max relative error of the gradient w.r.t. the unconstrained parameters (rs, 1 thread) | %.2e |", max(L$max_grad_rs1)))
say(sprintf("| max relative error of the gradient (rs, 3 threads) | %.2e |", max(L$max_grad_rs3)))
say(sprintf("| prior-only evaluations: |lp_rs - lp_ref| (must be exactly the same density) | %.2e |", max(abs(L$lp_rs1 - L$lp_ref)[L$prior_only == 1])))
say("")
ex <- w[which.max(w$rel_ll), ]
say(sprintf("Example (worst case of the likelihood): %s, point %d: ll_ref = %.12f, ll_rs = %.12f", ex$data, ex$point, ex$ll_ref, ex$ll_rs1))
say("")
ok_lp <- max(L$rel_lp_rs1, L$rel_lp_rs3, w$rel_ll) < 1e-10 && max(L$max_grad_rs1, L$max_grad_rs3) < 1e-8
say("**log_prob equivalence (tolerance: lp 1e-10 relative, gradient 1e-8 relative): ", if (ok_lp) "PASS" else "FAIL", "**")
say("")

# ---- (2) posterior means -------------------------------------------------------------------------------------------
# A: rs vs ref, seed s1.  B: rs vs ref, seed s2.  C (null control): ref(s1) vs ref(s2), i.e. the same model against itself with
# a different seed. If A and B are no larger than C, the differences are Monte Carlo noise (mcse_mean can be optimistic for
# the weakly identified tau_logdelta and rho, so the control is the honest yardstick).
say("### (2) posterior means (4 chains, 1000 warmup + 2000 sampling, adapt_delta 0.95, init 0.5)")
say("")
fitm <- function(mod, d, seed, rsflag) { sdx <- d$sd; if (rsflag) sdx$grainsize <- 10L
  t0 <- Sys.time(); f <- fit_model(mod, sdx, chains = 4, iter_warmup = 1000, iter_sampling = 2000, seed = seed, adapt_delta = 0.95,
                                   threads_per_chain = if (rsflag) 1L else NULL)
  list(s = f$summary(POP_PARS, "mean", "sd", "mcse_mean"), t = as.numeric(difftime(Sys.time(), t0, units = "secs"))) }
zcmp <- function(a, b, d, tag) data.frame(set = tag, data = d$name, par = a$s$variable, mean_a = a$s$mean, mean_b = b$s$mean, sd_post = a$s$sd,
  mcse_a = a$s$mcse_mean, mcse_b = b$s$mcse_mean, z = (b$s$mean - a$s$mean) / sqrt(a$s$mcse_mean^2 + b$s$mcse_mean^2))
res <- list(); times <- list()
for (d in datasets) {
  s1 <- d$seed; s2 <- as.integer((d$seed + 1000L) %% 2147483647L)
  r1 <- fitm(ref, d, s1, FALSE); b1 <- fitm(rs, d, s1, TRUE); r2 <- fitm(ref, d, s2, FALSE); b2 <- fitm(rs, d, s2, TRUE)
  times[[d$name]] <- c(ref = mean(c(r1$t, r2$t)), rs = mean(c(b1$t, b2$t)))
  res[[length(res) + 1]] <- zcmp(r1, b1, d, "A rs-ref seed1"); res[[length(res) + 1]] <- zcmp(r2, b2, d, "B rs-ref seed2")
  res[[length(res) + 1]] <- zcmp(r1, r2, d, "C ref-ref (null)")
}
R <- do.call(rbind, res)
say("| set | data | parameter | mean (first) | mean (second) | posterior SD | MCSE first | MCSE second | (second - first) / combined MCSE |")
say("|---|---|---|---|---|---|---|---|---|")
for (i in seq_len(nrow(R))) say(sprintf("| %s | %s | %s | %.4f | %.4f | %.4f | %.4f | %.4f | %+.2f |", R$set[i], R$data[i], R$par[i], R$mean_a[i], R$mean_b[i], R$sd_post[i], R$mcse_a[i], R$mcse_b[i], R$z[i]))
say("")
summ <- do.call(rbind, lapply(split(R, R$set), function(x) data.frame(set = x$set[1], n = nrow(x), max_abs_z = max(abs(x$z)), mean_z2 = mean(x$z^2),
  share_abs_z_lt3 = mean(abs(x$z) < 3), max_diff_over_sd = max(abs(x$mean_b - x$mean_a) / x$sd_post))))
say("| set | comparisons | max abs z | mean z^2 (1 = pure MC noise, if MCSE is right) | share abs z < 3 | max abs diff / posterior SD |")
say("|---|---|---|---|---|---|")
for (i in seq_len(nrow(summ))) say(sprintf("| %s | %d | %.2f | %.2f | %.0f%% | %.3f |", summ$set[i], summ$n[i], summ$max_abs_z[i], summ$mean_z2[i], 100 * summ$share_abs_z_lt3[i], summ$max_diff_over_sd[i]))
say("")
say("Wall time (s), 4 chains, mini-size data (not representative of pilot size), mean of the two seeds: ", paste(sprintf("%s: ref %.0f / rs %.0f", names(times), sapply(times, `[`, 1), sapply(times, `[`, 2)), collapse = "; "))
AB <- summ[summ$set %in% c("A rs-ref seed1", "B rs-ref seed2"), ]; C <- summ[summ$set == "C ref-ref (null)", ]
# criterion fixed in advance of reading C: rs-vs-ref is no worse than the null (mean z^2 <= 1.5 x null's, floor 1), and no |z| > 5
ok_post <- all(AB$mean_z2 <= 1.5 * max(1, C$mean_z2)) && all(AB$max_abs_z < 5) && all(AB$max_diff_over_sd < 0.25)
say("")
say("**posterior-mean equivalence (rs-vs-ref mean z^2 <= 1.5 x max(1, null mean z^2); no |z| >= 5; max |diff| < 0.25 posterior SD): ", if (ok_post) "PASS" else "FAIL", "**")
dir.create("results", showWarnings = FALSE)
writeLines(out, file.path("results", "equivalence_rs_tables.md"))
saveRDS(list(L = L, w = w, R = R, summ = summ, times = times), file.path("results", "equivalence_rs.rds"))
quit(status = if (ok_lp && ok_post) 0 else 1)
