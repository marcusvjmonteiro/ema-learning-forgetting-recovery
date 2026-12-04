# Sprint 2 (C2): comparador AR(1) multinível com consequência defasada. Lento (compila e ajusta); P2_FAST=1 pula.
source(file.path("..", "..", "R", "m3_generator.R"))
source(file.path("..", "..", "R", "stan_data.R"))
source(file.path("..", "..", "R", "fit_models.R"))
skip_if(Sys.getenv("P2_FAST") == "1", "P2_FAST=1")

mods <- compile_models(file.path("..", "..", "stan"))

test_that("(2d) C2 (AR(1) multinível + consequência defasada): compila e recupera phi e g em dados do próprio C2", {
  set.seed(11); N <- 40; T <- 120
  pid <- rep(seq_len(N), each = T); a <- rnorm(N, -0.5, 0.3); phi <- rnorm(N, 0.8, 0.3); g <- rnorm(N, 0.5, 0.2)
  y <- integer(N * T); yprev <- integer(N * T); zprev <- integer(N * T)
  for (i in seq_len(N)) {
    yp <- 0L; zp <- 0L
    for (t in seq_len(T)) {
      m <- (i - 1) * T + t
      y[m] <- rbinom(1, 1, plogis(a[i] + phi[i] * yp + g[i] * zp)); yprev[m] <- yp; zprev[m] <- zp
      zp <- as.integer(y[m] == 1 && runif(1) < 0.7); yp <- y[m]
    }
  }
  sd <- list(N = N, M = N * T, pid = pid, y = y, yprev = yprev, zprev = zprev,
             prior_mu_a_mean = 0, prior_mu_a_sd = 1.5, prior_mu_slope_sd = 1.5, prior_tau_a_sd = 0.5, prior_tau_slope_sd = 0.5)
  fit <- fit_model(mods$ar1, sd, chains = 4, iter_warmup = 500, iter_sampling = 500, seed = 4, adapt_delta = 0.95)
  s <- fit$summary(c("mu_a", "mu_phi", "mu_g"))
  truth <- c(mu_a = -0.5, mu_phi = 0.8, mu_g = 0.5)
  err <- (s$mean - truth[s$variable]) / s$sd
  cat("\n[C2] "); print(data.frame(par = s$variable, verdade = truth[s$variable], media = round(s$mean, 3),
                                    sd = round(s$sd, 3), erro_sd = round(err, 2), rhat = round(s$rhat, 3)), row.names = FALSE)
  expect_true(all(s$rhat <= 1.05)); expect_true(all(abs(err) <= 3))
  # a montagem a partir de um painel do gerador também funciona e dá regressores 0/1 coerentes
  pan <- simulate_panel(61, 1, 0, N = 5, T = 30, dt = 1, scheme = "fixed", mu_alpha = 0.8, delta_dt = 0.3)
  d2 <- build_stan_data_ar1(pan)
  expect_true(all(d2$yprev %in% 0:1) && all(d2$zprev %in% 0:1) && d2$M == nrow(pan))
})
