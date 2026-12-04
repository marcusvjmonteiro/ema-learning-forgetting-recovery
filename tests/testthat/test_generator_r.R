# Sprint 1 em R: testes (a)-(f) espelhando tests/test_m3.py e o teste (g) contra o oráculo Python.
source(file.path("..", "..", "R", "m3_generator.R"))
fx <- function(f) file.path("..", "fixtures", f)

test_that("(a) sem consequência: H == 0, logit == beta, frequência = plogis(beta)", {
  for (p in list(list(beta = -0.5, alpha = 0, delta = 0.3), list(beta = 0.4, alpha = 1, delta = 0.3, kappa = 0))) {
    set.seed(2); r <- simulate_person(p, as.numeric(1:4000))
    expect_true(all(r$h == 0)); expect_equal(r$logit, rep(p$beta, 4000))
    pi <- plogis(p$beta); expect_lt(abs(mean(r$y) - pi), 4 * sqrt(pi * (1 - pi) / 4000))
  }
})

test_that("(b) decaimento exato sem novas ocorrências", {
  set.seed(3)
  times <- c(0.5, 1, 2, 5, 9)
  r <- simulate_person(list(beta = -50, alpha = 1.3, delta = 0.25), times,
                       init_events = data.frame(time = 0, mark = 1))
  expect_equal(sum(r$y), 0)
  expect_equal(r$h, 1.3 * exp(-0.25 * times), tolerance = 1e-12)
})

test_that("(c) delta grande: sem memória", {
  set.seed(4); p <- list(beta = -0.3, alpha = 1, delta = 1e3)
  r <- simulate_person(p, as.numeric(1:4000))
  expect_lt(max(abs(r$logit - p$beta)), 1e-9)
  pi <- plogis(p$beta); expect_lt(abs(mean(r$y) - pi), 4 * sqrt(pi * (1 - pi) / 4000))
})

test_that("(d) delta = 0: crescimento linear até a saturação", {
  set.seed(5)
  r <- simulate_person(list(beta = 50, alpha = 0.4, delta = 0, kappa = 1, hbar = 3), as.numeric(1:20))
  expect_true(all(r$y == 1)); expect_equal(r$h, pmin(0.4 * (0:19), 3), tolerance = 1e-12)
  r2 <- simulate_person(list(beta = 50, alpha = 0.4, delta = 0, kappa = 1), as.numeric(1:20))
  expect_equal(r2$h, 0.4 * (0:19), tolerance = 1e-12)
})

test_that("(e) identidade da Prop. 3.1 por Monte Carlo em 3 pontos", {
  pts <- list(c(1.0, 0.1, 3.0), c(0.741, 0.0, 3.0), c(1.0, 0.1, 6.0))
  set.seed(100); n <- 20000
  for (pt in pts) {
    p <- list(beta = -0.5, alpha = pt[1], delta = pt[2])
    ys <- vapply(seq_len(n), function(i)
      simulate_person(p, pt[3], init_events = data.frame(time = 0, mark = 1))$y[1], numeric(1))
    pi <- plogis(p$beta + pt[1] * exp(-pt[2] * pt[3]))
    expect_lt(abs(mean(ys) - pi), 4 * sqrt(pi * (1 - pi) / n))
  }
})

test_that("(f) reprodutibilidade por semente", {
  a <- simulate_panel(1, 0, 0, N = 5, T = 30, dt = 1, scheme = "jitter")
  b <- simulate_panel(1, 0, 0, N = 5, T = 30, dt = 1, scheme = "jitter")
  c2 <- simulate_panel(1, 0, 1, N = 5, T = 30, dt = 1, scheme = "jitter")
  expect_identical(a, b)
  expect_false(identical(a$y, c2$y) && identical(a$time, c2$time))
})

test_that("logit gravado == recursão == soma fechada (todos os esquemas)", {
  for (sch in c("fixed", "jitter", "twolag", "paired")) {
    pan <- simulate_panel(11, 1, 0, N = 6, T = 60, dt = 1, scheme = sch, mu_alpha = 0.9, delta_dt = 0.3)
    for (i in 0:5) {
      d <- pan[pan$person == i, ]; ev <- d$y == 1
      rec <- logit_from_history(d$beta_true[1], d$alpha_true[1], d$delta_true[1], d$time[ev], d$mark[ev], d$time)
      dsum <- logit_direct_sum(d$beta_true[1], d$alpha_true[1], d$delta_true[1], d$time[ev], d$mark[ev], d$time)
      expect_equal(d$logit, rec, tolerance = 1e-10); expect_equal(d$logit, dsum, tolerance = 1e-10)
    }
  }
})

test_that("esquemas de amostragem e desenho paired", {
  set.seed(7)
  expect_equal(make_times(5, 2, "fixed"), c(2, 4, 6, 8, 10))
  g <- diff(c(0, make_times(2000, 1, "jitter", 0.5)))
  expect_true(min(g) >= 0.5 - 1e-12 && max(g) <= 1.5 + 1e-12 && abs(mean(g) - 1) < 0.03)
  r <- simulate_person(list(beta = 0, alpha = 0.5, delta = 0.1), as.numeric(1:200), extra_lag = 2.5)
  reg_j <- r$time[!r$is_extra & r$y == 1]; extra <- r$time[r$is_extra]
  expect_equal(length(extra), length(reg_j)); expect_equal(sort(extra), sort(reg_j + 2.5))
  pan <- simulate_panel(12, 2, 0, N = 40, T = 40, dt = 3, scheme = "paired", mu_alpha = 1, tau_alpha = 0,
                        delta_dt = 0.3, tau_logdelta = 0.1)
  for (i in 0:39) {
    d <- pan[pan$person == i, ]
    expect_equal(nrow(d), 40)
    expect_true(all(abs(d$h[c(TRUE, FALSE)]) < 0.02))
    exp2 <- ifelse(d$y[c(TRUE, FALSE)] == 1 & d$mark[c(TRUE, FALSE)] == 1, d$alpha_true[1] * exp(-d$delta_true[1] * 3), 0)
    expect_true(all(abs(d$h[c(FALSE, TRUE)] - exp2) < 0.02))
  }
})

test_that("(g) R == oráculo Python no logit determinístico (fixtures)", {
  pr <- read.csv(fx("h_cases_params.csv")); ev <- read.csv(fx("h_cases_events.csv")); pb <- read.csv(fx("h_cases_probes.csv"))
  for (cs in pr$case) {
    p <- pr[pr$case == cs, ]; e <- ev[ev$case == cs, ]; q <- pb[pb$case == cs, ]
    got <- logit_from_history(p$beta, p$alpha, p$delta, e$time, e$mark, q$time, hbar = as.numeric(p$hbar))
    expect_equal(got, q$logit, tolerance = 1e-12, info = paste("caso", cs))
  }
})

test_that("(g) R == oráculo Python nos momentos de painéis simulados (z < 4)", {
  mm <- read.csv(fx("panel_moments.csv"))
  for (i in seq_len(nrow(mm))) {
    s <- mm[i, ]
    pan <- simulate_panel(7777, 99, 0, s$N, s$T, s$dt, s$scheme, mu_alpha = s$mu_alpha, tau_alpha = s$tau_alpha,
                          delta_dt = s$delta_dt, tau_logdelta = s$tau_logdelta, rho = s$rho, beta = s$beta,
                          tau_beta = s$tau_beta, kappa = s$kappa)
    ym <- tapply(pan$y, pan$person, mean); npb <- as.numeric(table(pan$person))
    se_y <- sd(ym) / sqrt(length(ym)); se_n <- sd(npb) / sqrt(length(npb))
    z_y <- (mean(ym) - s$mean_y) / sqrt(se_y^2 + s$se_y^2)
    expect_lt(abs(z_y), 4, label = paste("z de mean_y,", s$name))
    if (se_n + s$se_nprobes > 0) expect_lt(abs((mean(npb) - s$mean_nprobes) / sqrt(se_n^2 + s$se_nprobes^2)), 4)
    else expect_equal(mean(npb), s$mean_nprobes)
  }
})

test_that("Prop. 3.1(ii): fórmula fechada de delta e alpha com duas defasagens", {
  d <- 0.1; a <- 1.0; u1 <- 2; u2 <- 6
  D1 <- a * exp(-d * u1); D2 <- a * exp(-d * u2)
  d_hat <- -log(D2 / D1) / (u2 - u1); a_hat <- D1 * exp(d_hat * u1)
  expect_equal(d_hat, d, tolerance = 1e-12); expect_equal(a_hat, a, tolerance = 1e-12)
  # versão estatística: ocorrências isoladas observadas em duas defasagens
  set.seed(202); n <- 60000; beta <- -0.5
  est <- function(u) {
    ys <- vapply(seq_len(n), function(i) simulate_person(list(beta = beta, alpha = a, delta = d), u,
                 init_events = data.frame(time = 0, mark = 1))$y[1], numeric(1))
    p <- mean(ys); c(Delta = qlogis(p) - beta, se = 1 / sqrt(n * p * (1 - p)))
  }
  e1 <- est(u1); e2 <- est(u2)
  dh <- -log(e2["Delta"] / e1["Delta"]) / (u2 - u1)
  se_d <- sqrt((e1["se"] / e1["Delta"])^2 + (e2["se"] / e2["Delta"])^2) / (u2 - u1)
  expect_lt(abs(dh - d), 4 * se_d)
})
