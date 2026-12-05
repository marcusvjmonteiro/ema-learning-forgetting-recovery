# ema-learning-forgetting-recovery

Code for a pre-registered simulation study: how should ecological momentary assessment (EMA) be designed to estimate learning and forgetting? The study asks when the memory-decay rate (δ) and the consequence jump (α) of a marked-intensity model of state transitions (model M3) are recoverable under EMA designs.

- Pre-registration (OSF): https://doi.org/10.17605/OSF.IO/SMZTQ (registered 2026-12-04). The full plan is in `docs/pre_registro_osf_p2.md`.
- License: code under MIT (`LICENSE`); registration materials under CC-By 4.0 on OSF.

## Layout
- `oracle_py/p2m3/`: M3 generator (regime R1) in Python, used as an oracle. Tests: `tests/test_m3.py`.
- `R/m3_generator.R`: port of the generator in R. `R/stan_data.R`, `R/fit_models.R`: data preparation and fitting (cmdstanr).
- `stan/`: `m3_hier_r1.stan` (hierarchical M3), `lagged_logit_hier.stan` (C1, C3), `ar1_dsem_hier.stan` (C2).
- `tests/`: unit tests (Python and testthat). `run_tests.R` runs them.
- `R/pilot_config.R`, `R/pilot.R`, `run_pilot.R`, `analyze_pilot.R`: pilot (Sprint 3).
- `results/`, `design/`, `figs/`: outputs (not tracked except `.gitkeep`).

## Tags
- `prereg-v1`: code as it was when the pre-registration was submitted (no pilot or grid run).
- `pilot-v1`: code frozen before running the pilot.

## Running (Windows, PowerShell, from the repository root)
Tests (already passing before registration):

    & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" run_tests.R sprint1
    & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" run_tests.R sprint2
    & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" run_tests.R c2

Pilot:

    & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" run_pilot.R mini         # 2 replications per arm, small data; checks the pipeline (~10 min)
    & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" run_pilot.R benchmark    # 3 replications per arm at pilot size; prints time estimates
    & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" run_pilot.R pilot        # 200 replications per arm; resumable
    & "C:\Program Files\R\R-4.6.2\bin\Rscript.exe" analyze_pilot.R          # applies the registered criteria 1-5

CmdStan on Windows fails when the path has spaces; the Stan files are compiled in `%LOCALAPPDATA%\p2_stan`.
