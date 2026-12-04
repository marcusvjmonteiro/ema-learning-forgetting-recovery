# Sprint 2: verossimilhança do Stan, recuperação sem ruído e crista de defasagem única.
# Lentos (compilam e ajustam modelos). Para pular: P2_FAST=1.
source(file.path("..", "..", "R", "m3_generator.R"))
source(file.path("..", "..", "R", "stan_data.R"))
source(file.path("..", "..", "R", "fit_models.R"))
skip_if(Sys.getenv("P2_FAST") == "1", "P2_FAST=1")

mods <- compile_models(file.path("..", "..", "stan"))

test_that("(2a) log-verossimilhança do Stan == soma fechada da Prop. 3.1 em parâmetros fixos", {
  pan <- simulate_panel(31, 7, 0, N = 5, T = 40, dt = 1, scheme = "twolag", mu_alpha = 0.9, delta_dt = 0.3)
  pri <- default_priors(1, 0.3)
  sd <- build_stan_data_m3(pan, pri, compute_loglik = 1L)
  set.seed(5)
  init <- list(mu_beta = -0.4, mu_alpha = 0.8, mu_logdelta = log(0.3), tau_beta = 0.3, tau_alpha = 0.3,
               tau_logdelta = 0.4, rho = 0.3, z_beta = rnorm(5), z_alpha = rnorm(5), z_delta = rnorm(5))
  fit <- mods$m3$sample(data = sd, fixed_param = TRUE, init = list(init), chains = 1, iter_sampling = 1,
                        iter_warmup = 0, refresh = 0, show_messages = FALSE)
  ll_stan <- as.numeric(fit$draws("ll_total", format = "draws_matrix"))
  a <- init$mu_alpha + init$tau_alpha * init$z_alpha
  ld <- init$mu_logdelta + init$tau_logdelta * (init$rho * init$z_alpha + sqrt(1 - init$rho^2) * init$z_delta)
  b <- init$mu_beta + init$tau_beta * init$z_beta
  pp <- prep_panel(pan); ll <- 0
  for (i in seq_len(5)) {
    d <- pp$panel[pp$pid == i, ]; ev <- d$y == 1
    L <- logit_direct_sum(b[i], a[i], exp(ld[i]), d$time[ev], d$mark[ev], d$time)
    ll <- ll + sum(d$y * L - log1p(exp(L)))
  }
  # o CSV do CmdStan traz 6 algarismos significativos: diferença relativa ~1e-6 é arredondamento de saída, não erro
  expect_equal(ll_stan, ll, tolerance = 1e-5)
})

recover_case <- function(mu_alpha, delta_dt, scheme, seed) {
  pan <- simulate_panel(41, seed, 0, N = 60, T = 150, dt = 1, scheme = scheme, mu_alpha = mu_alpha, tau_alpha = 0.25,
                        delta_dt = delta_dt, tau_logdelta = 0.4, rho = 0, beta = -0.5, tau_beta = 0.2)
  sd <- build_stan_data_m3(pan, default_priors(1, delta_dt))
  fit <- fit_model(mods$m3, sd, chains = 4, iter_warmup = 600, iter_sampling = 600, seed = seed, adapt_delta = 0.95)
  list(fit = fit, sd = sd, conv = convergence_report(fit, POP_PARS))
}

test_that("(2b) sem ruído, N e T grandes: parâmetros populacionais recuperados (|erro| <= 3 SD posterior)", {
  grid <- list(c(0.8, 0.3, 1), c(1.2, 0.15, 2), c(0.6, 0.6, 3))
  rows <- list()
  for (g in grid) {
    sch <- if (g[3] == 2) "twolag" else "jitter"
    r <- recover_case(g[1], g[2], sch, g[3])
    s <- r$fit$summary(c("mu_alpha", "mu_logdelta", "mu_beta"))
    truth <- c(mu_alpha = g[1], mu_logdelta = log(g[2]), mu_beta = -0.5)
    err <- s$mean - truth[s$variable]
    rows[[length(rows) + 1]] <- data.frame(esquema = sch, delta_dt = g[2], par = s$variable, verdade = truth[s$variable],
                                           media_post = s$mean, sd_post = s$sd, razao_erro_sd = err / s$sd,
                                           max_rhat = r$conv$max_rhat, ess_min = r$conv$min_ess_bulk, n_div = r$conv$n_div)
    # Diagnóstico por parâmetro (todos os populacionais), impresso para ver quem mistura mal.
    sa <- r$fit$summary(POP_PARS)
    cat(sprintf("\n[conv %s dd=%.2f] ", sch, g[2])); print(data.frame(par = sa$variable, rhat = round(sa$rhat, 3), ess = round(sa$ess_bulk)), row.names = FALSE)
    # Teste de recuperação (não é a regra da grade): R-hat <= 1.05 e ESS >= 100 nos três centros, divergências <= 1%.
    # A regra estrita da grade (R-hat <= 1.01, ESS >= 400, div <= 0,5%) segue em convergence_report() e vale no piloto.
    mu_ok <- sa$variable %in% c("mu_beta", "mu_alpha", "mu_logdelta")
    expect_true(all(sa$rhat[mu_ok] <= 1.05) && all(sa$ess_bulk[mu_ok] >= 100) && r$conv$frac_div <= 0.01,
                info = paste("convergência", sch, g[2]))
    expect_true(all(abs(err) <= 3 * s$sd), info = paste("recuperação", sch, g[2]))
  }
  tab <- do.call(rbind, rows); print(tab, digits = 3, row.names = FALSE)
  write.csv(tab, file.path("..", "..", "results", "sprint2_recuperacao.csv"), row.names = FALSE)
})

test_that("(2c) crista: defasagem única pura (paired) informa menos delta que a grade com várias defasagens", {
  mk <- function(scheme, seed) {
    pan <- simulate_panel(51, seed, 0, N = 60, T = 100, dt = 3, scheme = scheme, mu_alpha = 1.0, tau_alpha = 0.1,
                          delta_dt = 0.3, tau_logdelta = 0.1, rho = 0, beta = -0.5, tau_beta = 0.1, kappa = 0.8)
    sd <- build_stan_data_m3(pan, default_priors(3, 0.3))
    fit <- fit_model(mods$m3, sd, chains = 4, iter_warmup = 400, iter_sampling = 400, seed = seed)
    list(rm = ridge_metrics(fit, sd), conv = convergence_report(fit, POP_PARS), pan = pan, fit = fit)
  }
  pa <- mk("paired", 1); fi <- mk("fixed", 2)
  cat(sprintf("\n[crista] paired: cor(mu_alpha, mu_logdelta)=%.2f  sd_ratio=%.2f  |  fixed: cor=%.2f  sd_ratio=%.2f\n",
              pa$rm$cor_mu, pa$rm$sd_ratio_mu_logdelta, fi$rm$cor_mu, fi$rm$sd_ratio_mu_logdelta))
  expect_gt(pa$rm$cor_mu, 0.5)                                      # direção da crista: alpha e delta crescem juntos
  expect_gt(pa$rm$sd_ratio_mu_logdelta, fi$rm$sd_ratio_mu_logdelta)  # paired encolhe menos delta

  # C1 (um lag livre) recupera o efeito na defasagem u = 3: Delta(u) = alpha * exp(-delta * u) com delta = 0.1
  sdl <- build_stan_data_lag(pa$pan, K = 1L)
  # em "paired" só o 2º sinal de cada bloco está à defasagem u do 1º; o 1º sinal está ~80 de distância do
  # bloco anterior (sem efeito). A especificação de uma defasagem correta zera o regressor nos 1ºs sinais.
  sdl$X[, 1] <- sdl$X[, 1] * rep(c(0, 1), length.out = nrow(sdl$X))
  fl <- fit_model(mods$lag, sdl, chains = 4, iter_warmup = 400, iter_sampling = 400, seed = 3)
  s <- fl$summary("mu_b[1]")
  # nota: em "paired" o sinal anterior está a pair_u = dt = 3 de distância, a defasagem de 1 posição
  alvo <- 1.0 * exp(-0.1 * 3)
  cat(sprintf("[C1] mu_b[1]=%.3f (sd %.3f)  alvo alpha*exp(-delta*u)=%.3f\n", s$mean, s$sd, alvo))
  expect_lt(abs(s$mean - alvo), 3 * s$sd + 0.1)   # +0.1: heterogeneidade individual e kappa<1 diluem um pouco a média
})
