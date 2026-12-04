# Ajuste e diagnóstico. Regra de convergência do plano (§3 M): R-hat <= 1,01; ESS bulk e cauda >= 400;
# divergências <= 0,5% das iterações. Falha = qualquer uma violada ou erro de execução.
suppressPackageStartupMessages({ library(cmdstanr); library(posterior) })

# No Windows, o make do CmdStan quebra com espaços no caminho (a pasta do projeto tem espaços).
# Por isso os .stan são copiados para uma pasta sem espaços e compilados lá; o executável não fica no repositório.
compile_models <- function(stan_dir = "stan") {
  dest <- if (.Platform$OS.type == "windows") file.path(Sys.getenv("LOCALAPPDATA"), "p2_stan") else file.path(tempdir(), "p2_stan")
  dir.create(dest, recursive = TRUE, showWarnings = FALSE)
  for (f in c("m3_hier_r1.stan", "lagged_logit_hier.stan", "ar1_dsem_hier.stan")) file.copy(file.path(stan_dir, f), file.path(dest, f), overwrite = TRUE)
  if (grepl(" ", dest)) warning("caminho de compilação com espaços: ", dest)
  list(m3 = cmdstan_model(file.path(dest, "m3_hier_r1.stan")),
       lag = cmdstan_model(file.path(dest, "lagged_logit_hier.stan")),
       ar1 = cmdstan_model(file.path(dest, "ar1_dsem_hier.stan")))
}

fit_model <- function(mod, data, chains = 4, iter_warmup = 500, iter_sampling = 500, seed = 1,
                      adapt_delta = 0.9, parallel_chains = chains, ...) {
  mod$sample(data = data, chains = chains, parallel_chains = parallel_chains, iter_warmup = iter_warmup,
             iter_sampling = iter_sampling, seed = seed, adapt_delta = adapt_delta, refresh = 0,
             show_messages = FALSE, ...)
}

convergence_report <- function(fit, pars) {
  s <- fit$summary(pars)
  ds <- fit$diagnostic_summary(quiet = TRUE)
  n_draws <- fit$metadata()$iter_sampling * fit$num_chains()
  n_div <- sum(ds$num_divergent)
  list(max_rhat = max(s$rhat, na.rm = TRUE), min_ess_bulk = min(s$ess_bulk, na.rm = TRUE),
       min_ess_tail = min(s$ess_tail, na.rm = TRUE), n_div = n_div, frac_div = n_div / n_draws,
       converged = max(s$rhat, na.rm = TRUE) <= 1.01 && min(s$ess_bulk, na.rm = TRUE) >= 400 &&
         min(s$ess_tail, na.rm = TRUE) >= 400 && n_div / n_draws <= 0.005)
}

POP_PARS <- c("mu_beta", "mu_alpha", "mu_logdelta", "tau_beta", "tau_alpha", "tau_logdelta", "rho")

# Métricas de crista (plano C2/§4.1): correlação posterior entre mu_alpha e mu_logdelta, razão
# SD posterior / SD a priori de mu_logdelta, e correlação posterior média entre alpha_i e log delta_i.
ridge_metrics <- function(fit, data) {
  d <- fit$draws(c("mu_alpha", "mu_logdelta"), format = "draws_matrix")
  out <- list(cor_mu = cor(d[, "mu_alpha"], d[, "mu_logdelta"]),
              sd_ratio_mu_logdelta = sd(d[, "mu_logdelta"]) / data$prior_mu_logdelta_sd)
  A <- fit$draws("alpha_p", format = "draws_matrix"); D <- fit$draws("logdelta_p", format = "draws_matrix")
  out$mean_person_cor <- mean(vapply(seq_len(ncol(A)), function(i) cor(A[, i], D[, i]), numeric(1)), na.rm = TRUE)
  out
}
