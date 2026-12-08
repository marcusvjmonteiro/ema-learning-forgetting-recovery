# Roda os testes em R e grava o relatório em results/.
# Uso (a partir da pasta scripts/):
#   Rscript run_tests.R sprint1     # só o gerador (rápido, não precisa de CmdStan)
#   Rscript run_tests.R c2          # só o comparador C2 (compila e ajusta; ~5-10 min)
#   Rscript run_tests.R sprint2     # Stan: verossimilhança, recuperação, crista (compila e ajusta; ~15-40 min)
#   Rscript run_tests.R study2      # Estudo 2: gerador (random, eventcont) + script de análise (rápido, sem CmdStan)
#   Rscript run_tests.R all
# Para pular os testes lentos em qualquer modo: defina P2_FAST=1.
args <- commandArgs(trailingOnly = TRUE); modo <- if (length(args)) args[1] else "sprint1"
dir.create("results", showWarnings = FALSE)
log <- file(file.path("results", paste0("testes_r_", modo, ".txt")), open = "wt", encoding = "UTF-8")
sink(log, split = TRUE); sink(log, type = "message")
options(width = 140)
library(testthat)
cat("Modo:", modo, " Início:", format(Sys.time()), "\n"); cat(R.version.string, "\n")
filtro <- switch(modo, sprint1 = "generator_r", study2 = "generator_r|study2_analysis", sprint2 = "stan_m3", c2 = "stan_c2", all = NULL, stop("modo inválido"))
res <- test_dir("tests/testthat", filter = filtro, reporter = "summary", stop_on_failure = FALSE)
df <- as.data.frame(res)
cat("\n== Resumo ==\n"); print(df[, c("file", "test", "nb", "failed", "skipped", "error")], row.names = FALSE)
cat("Falhas:", sum(df$failed), " Erros:", sum(df$error), " Pulados:", sum(df$skipped), "\n")
cat("Fim:", format(Sys.time()), "\n")
sink(type = "message"); sink(); close(log)
