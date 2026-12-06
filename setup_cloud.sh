#!/usr/bin/env bash
# Idempotent cloud setup for the P2 pilot (Ubuntu 24.04, root or sudo). Installs R, the R packages, cmdstanr and CmdStan
# at the versions used in docs/efficiency_report.md, compiles the models, and prints versions.
# Downloads (only standard registries): CRAN apt repo + Ubuntu archive (R), CRAN (R packages), GitHub (cmdstanr by git tag, CmdStan release).
# r-universe is deliberately NOT used.
# Usage: bash setup_cloud.sh      (from the repository root)
set -euo pipefail
R_VER=4.6.2
CMDSTAN_VER=2.40.0
CMDSTANR_VER=0.9.0
# R package versions from the efficiency_report (others: current CRAN)
PINNED='posterior=1.8.1 data.table=1.18.6.1 testthat=3.3.2 jsonlite=2.0.0 processx=3.10.0'
NCPU=$(nproc)
SUDO=""; [ "$(id -u)" -ne 0 ] && SUDO="sudo"
cd "$(dirname "$0")"
say() { echo "[setup_cloud $(date +%H:%M:%S)] $*"; }
export CMDSTANR_VER
export DEBIAN_FRONTEND=noninteractive LANG=C.UTF-8 LC_ALL=C.UTF-8

# 1. R (CRAN Ubuntu repo, same 4.6.x as the author's machine) ---------------------------------------------------------
if command -v Rscript >/dev/null && [ "$(Rscript -e 'cat(as.character(getRversion()))')" = "$R_VER" ]; then
  say "R $R_VER already installed"
else
  say "installing R $R_VER (apt: CRAN repo + Ubuntu archive)"
  CODENAME=$(. /etc/os-release; echo "$VERSION_CODENAME")
  $SUDO apt-get update -qq
  $SUDO apt-get install -y -qq --no-install-recommends ca-certificates curl gnupg git build-essential >/dev/null
  # key scoped to this one repository (signed-by), not added to apt's global trust store
  curl -fsSL https://cloud.r-project.org/bin/linux/ubuntu/marutter_pubkey.asc | gpg --dearmor | $SUDO tee /usr/share/keyrings/cran-r-archive-keyring.gpg >/dev/null
  echo "deb [signed-by=/usr/share/keyrings/cran-r-archive-keyring.gpg] https://cloud.r-project.org/bin/linux/ubuntu ${CODENAME}-cran40/" | $SUDO tee /etc/apt/sources.list.d/cran-r.list >/dev/null
  $SUDO apt-get update -qq
  $SUDO apt-get install -y -qq --no-install-recommends "r-base-core=${R_VER}-*" "r-base-dev=${R_VER}-*" "r-base=${R_VER}-*" libuv1-dev >/dev/null \
    || $SUDO apt-get install -y -qq --no-install-recommends "r-base-core=${R_VER}-*" "r-base-dev=${R_VER}-*" libuv1-dev >/dev/null
fi

# 2. R packages and cmdstanr ------------------------------------------------------------------------------------------
say "R packages"
PINNED="$PINNED" CMDSTANR_VER="$CMDSTANR_VER" NCPU="$NCPU" Rscript - <<'RSCRIPT'
options(repos = c(CRAN = "https://cloud.r-project.org"), timeout = 900, Ncpus = as.integer(Sys.getenv("NCPU")))
have <- function(p) requireNamespace(p, quietly = TRUE)
ver  <- function(p) as.character(packageVersion(p))
if (!have("remotes")) install.packages("remotes")
pins <- strsplit(strsplit(Sys.getenv("PINNED"), " ")[[1]], "=")
for (x in pins) if (!have(x[1]) || ver(x[1]) != x[2]) {
  cat("installing", x[1], x[2], "\n"); remotes::install_version(x[1], version = x[2], upgrade = "never", quiet = TRUE)
}
for (p in c("R6", "checkmate", "withr", "ps")) if (!have(p)) install.packages(p)
stopifnot(have("posterior"), have("testthat"), have("checkmate"), have("R6"), have("withr"))
RSCRIPT

# 2b. cmdstanr from GitHub (stan-dev/cmdstanr, tag v$CMDSTANR_VER; not on CRAN). Anonymous git clone, then R CMD INSTALL.
CMDSTANR_HAVE=$(Rscript -e 'cat(if (requireNamespace("cmdstanr", quietly=TRUE)) as.character(packageVersion("cmdstanr")) else "none")')
if [ "$CMDSTANR_HAVE" != "$CMDSTANR_VER" ]; then
  say "installing cmdstanr $CMDSTANR_VER from GitHub (git clone --depth 1 --branch v$CMDSTANR_VER)"
  CLONE=$(mktemp -d)
  GIT_LFS_SKIP_SMUDGE=1 git clone -q --depth 1 --branch "v$CMDSTANR_VER" https://github.com/stan-dev/cmdstanr "$CLONE/cmdstanr"
  $SUDO R CMD INSTALL --no-docs "$CLONE/cmdstanr" >/dev/null
  rm -rf "$CLONE"
fi
Rscript -e 'stopifnot(as.character(packageVersion("cmdstanr")) == Sys.getenv("CMDSTANR_VER"))'

# 3. CmdStan ----------------------------------------------------------------------------------------------------------
say "CmdStan $CMDSTAN_VER"
CMDSTAN_VER="$CMDSTAN_VER" NCPU="$NCPU" Rscript - <<'RSCRIPT'
suppressPackageStartupMessages(library(cmdstanr))
v <- Sys.getenv("CMDSTAN_VER")
d <- file.path(cmdstan_default_install_path(), paste0("cmdstan-", v))
if (!dir.exists(d)) install_cmdstan(version = v, cores = as.integer(Sys.getenv("NCPU")), quiet = TRUE) else cat("CmdStan already at", d, "\n")
set_cmdstan_path(d)
RSCRIPT

# 4. Compile the models (cached in ~/.cache/p2_stan; recompiled only if the .stan files change) ---------------------
say "compiling Stan models (native flags, M3 = m3_hier_r1_rs with STAN_THREADS)"
Rscript -e 'source("R/fit_models.R"); invisible(compile_models("stan", "m3_hier_r1_rs.stan")); invisible(compile_models("stan", "m3_hier_r1.stan")); cat("models compiled\n")'

# 5. Versions ---------------------------------------------------------------------------------------------------------
say "versions"
{
  echo "R:        $(Rscript -e 'cat(R.version.string)')"
  Rscript -e 'suppressPackageStartupMessages(library(cmdstanr)); cat("cmdstan:  ", as.character(cmdstan_version()), " (", cmdstan_path(), ")\n", sep=""); for (p in c("cmdstanr","posterior","data.table","testthat","jsonlite","processx","remotes")) cat(sprintf("%-10s %s\n", paste0(p,":"), as.character(packageVersion(p))))'
  echo "g++:      $(g++ --version | head -1)"
  echo "kernel:   $(uname -srm)"
  echo "nproc:    $NCPU"
}
