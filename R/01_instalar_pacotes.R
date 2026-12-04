# Instala pacotes de apoio, cmdstanr e o CmdStan para o P2.
# Pré-requisito: Rtools 4.5 instalado (compilador C++ do Stan).
# Rodar a partir da pasta scripts/:  Rscript R/01_instalar_pacotes.R
# Log em results/instalacao_r_cmdstan.txt. A etapa do CmdStan compila e leva ~10-30 min.
dir.create("results", showWarnings = FALSE)
con <- file(file.path("results", "instalacao_r_cmdstan.txt"), open = "wt", encoding = "UTF-8")
sink(con, split = TRUE); sink(con, type = "message")
say <- function(...) cat(..., "\n", sep = "")
say("Início: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))

# O R foi instalado em C:/Program Files (sem permissão de gravação): usar biblioteca do usuário.
lib_user <- Sys.getenv("R_LIBS_USER")
if (!nzchar(lib_user)) lib_user <- file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", "4.6")
dir.create(lib_user, recursive = TRUE, showWarnings = FALSE)
.libPaths(c(lib_user, .libPaths()))
say("Biblioteca de pacotes: ", .libPaths()[1])

options(repos = c(CRAN = "https://cloud.r-project.org"))
options(timeout = 600)

say("\n== 1. Pacotes de apoio (binários do CRAN) ==")
install.packages(c("posterior", "data.table", "testthat", "renv"), type = "binary")

say("\n== 2. cmdstanr (r-universe do projeto Stan) ==")
install.packages("cmdstanr",
                 repos = c("https://stan-dev.r-universe.dev", getOption("repos")),
                 type = "binary")

say("\n== 3. Toolchain (Rtools) ==")
ok <- tryCatch({ cmdstanr::check_cmdstan_toolchain(fix = FALSE, quiet = FALSE); TRUE },
               error = function(e) { say("TOOLCHAIN FALHOU: ", conditionMessage(e)); FALSE })

if (ok) {
  say("\n== 4. CmdStan (baixa e compila; demora) ==")
  cmdstanr::install_cmdstan(cores = 4, overwrite = FALSE)
  say("CmdStan em: ", cmdstanr::cmdstan_path())
  say("Versão: ", cmdstanr::cmdstan_version())
} else {
  say("Pulei o CmdStan: instale o Rtools 4.5 e rode este script de novo.")
}
say("\nFim: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
sink(type = "message"); sink(); close(con)
