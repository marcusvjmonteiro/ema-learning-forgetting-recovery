# Verifica a instalação de R, Rtools, cmdstanr e CmdStan para o P2.
# Rodar a partir da pasta scripts/:  Rscript R/00_verificar_instalacao.R
# Escreve o relatório em results/verificacao_r_cmdstan.txt (e na tela).
dir.create("results", showWarnings = FALSE)
log_path <- file.path("results", "verificacao_r_cmdstan.txt")
con <- file(log_path, open = "wt", encoding = "UTF-8")
sink(con, split = TRUE)

say <- function(...) cat(..., "\n", sep = "")
chk <- function(nome, expr) {
  r <- tryCatch({ force(expr); "OK" }, error = function(e) paste("FALHOU:", conditionMessage(e)))
  say(sprintf("%-28s %s", nome, r)); invisible(r)
}

say("== Ambiente ==")
say(R.version.string)
say("Plataforma: ", R.version$platform)
say("Data: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

say("\n== Pacotes ==")
for (p in c("cmdstanr", "posterior", "data.table", "testthat", "renv")) {
  v <- tryCatch(as.character(packageVersion(p)), error = function(e) "NÃO INSTALADO")
  say(sprintf("%-12s %s", p, v))
}

say("\n== Toolchain C++ (Rtools) ==")
chk("check_cmdstan_toolchain", cmdstanr::check_cmdstan_toolchain(fix = FALSE, quiet = FALSE))

say("\n== CmdStan ==")
chk("cmdstan_path", say("caminho: ", cmdstanr::cmdstan_path()))
chk("cmdstan_version", say("versão: ", cmdstanr::cmdstan_version()))

say("\n== Teste de compilação e amostragem (modelo bernoulli) ==")
stan_code <- "
data { int<lower=0> N; array[N] int<lower=0,upper=1> y; }
parameters { real<lower=0,upper=1> theta; }
model { theta ~ beta(1, 1); y ~ bernoulli(theta); }
"
f <- file.path(tempdir(), "bern.stan"); writeLines(stan_code, f)
t0 <- Sys.time()
chk("compilar", mod <- cmdstanr::cmdstan_model(f, quiet = TRUE))
say("tempo de compilação (s): ", round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1))
set.seed(1)
y <- rbinom(200, 1, 0.3)
chk("amostrar", fit <- mod$sample(data = list(N = 200, y = y), chains = 2, iter_warmup = 300,
                                  iter_sampling = 300, refresh = 0, seed = 1))
if (exists("fit")) {
  s <- fit$summary("theta")
  say("theta estimado: ", round(s$mean, 3), "  (esperado perto de ", round(mean(y), 3), ")")
  say("rhat: ", round(s$rhat, 3), "  ess_bulk: ", round(s$ess_bulk, 0))
}
say("\n== Fim ==")
sink(); close(con)
