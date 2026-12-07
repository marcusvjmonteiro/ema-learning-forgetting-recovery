# EXPLORATÓRIO — diagnóstico do piloto 1 (não altera R/, stan/, run_pilot.R, analyze_pilot.R nem CSVs).
# Regra converged_loc reimplementada de forma IDÊNTICA à de fit_one (R/pilot.R, linhas do bloco "Amendment 1"):
#   all(rhat <= 1.01) && all(ess_bulk >= 400) && all(ess_tail >= 400) sobre mu_beta, mu_alpha, mu_logdelta
#   && frac_div <= 0.005, com frac_div = (soma das divergências nas 4 cadeias) / (iter_sampling * chains).
LOC_PARS <- c("mu_beta", "mu_alpha", "mu_logdelta")
POP_PARS_D <- c("mu_beta", "mu_alpha", "mu_logdelta", "tau_beta", "tau_alpha", "tau_logdelta", "rho")

converged_loc_rule <- function(summ, frac_div) {
  sl <- summ[summ$variable %in% LOC_PARS, ]
  stopifnot(nrow(sl) == 3)
  all(sl$rhat <= 1.01) && all(sl$ess_bulk >= 400) && all(sl$ess_tail >= 400) && frac_div <= 0.005
}

# Qual condição falhou, em quais parâmetros de localização
loc_failure_detail <- function(summ, frac_div) {
  sl <- summ[summ$variable %in% LOC_PARS, ]
  list(rhat_fail = sl$variable[sl$rhat > 1.01], essb_fail = sl$variable[sl$ess_bulk < 400],
       esst_fail = sl$variable[sl$ess_tail < 400], div_fail = frac_div > 0.005)
}

# Orçamento do piloto aplicado a uma CÓPIA de PILOT (PILOT em si não é tocado)
pilot_budget_cfg <- function(PILOT) {
  cfg <- PILOT
  cfg$fit <- modifyList(PILOT$fit, list(iter_warmup = 1000L, iter_sampling = 2000L, adapt_delta = 0.95, chains = 4L, threads_per_chain = 1L))
  cfg
}

# Pós-processamento de um ajuste (função separada para poder ser testada em ajuste mini; arrays desclassificados = base R puro)
postprocess <- function(fit, nd, fit_cfg) {
  summ <- as.data.frame(fit$summary(c(POP_PARS_D, "beta_p", "alpha_p", "logdelta_p"), "mean", "sd", "rhat", "ess_bulk", "ess_tail"))
  sdg <- unclass(fit$sampler_diagnostics(format = "draws_array"))   # iter x chain x var
  nch <- dim(sdg)[2]
  div <- sdg[, , "divergent__"]; td <- sdg[, , "treedepth__"]; ss <- sdg[, , "stepsize__"]; en <- sdg[, , "energy__"]
  ebfmi <- vapply(seq_len(nch), function(c) { e <- en[, c]; sum(diff(e)^2) / (length(e) - 1) / var(e) }, numeric(1))
  chain <- data.frame(chain = seq_len(nch), n_div = colSums(div), stepsize = ss[1, ], max_treedepth = apply(td, 2, max),
                      frac_td_sat = colMeans(td >= 10), mean_treedepth = colMeans(td), ebfmi = ebfmi, mean_accept = colMeans(sdg[, , "accept_stat__"]))
  frac_div <- sum(div) / nd
  dr <- unclass(fit$draws(c(POP_PARS_D, paste0("logdelta_p[", 1:10, "]")), format = "draws_array"))
  lp <- unclass(fit$draws("lp__", format = "draws_array"))
  list(summary = summ, chain = chain, frac_div = frac_div, n_div = sum(div), converged_loc = converged_loc_rule(summ, frac_div),
       detail = loc_failure_detail(summ, frac_div), max_rhat_pop = max(summ$rhat[summ$variable %in% POP_PARS_D]),
       draws = dr, divergent = div, treedepth = td, energy = en, lp = lp, budget = fit_cfg)
}

