# ema-learning-forgetting-recovery

## The paper: where everything is

This repository holds the code, simulation outputs and analysis scripts of the manuscript *How strongly does a consequence act, and for how long? A design planner for person-level learning and forgetting in ecological momentary assessment, tested in preregistered and exploratory simulations* (submitted to *Behavior Research Methods*). The design planner is the R package **emaconsequence**, archived separately on Zenodo (https://doi.org/10.5281/zenodo.25028518; version 0.1.0: https://doi.org/10.5281/zenodo.25028519). The branch `submissao-brm` merges every branch on which a study was run, so that one snapshot contains all of them.

| Manuscript | Where |
| --- | --- |
| Preregistration and Amendments 1–4 (Studies 1 and 2) | `docs/pre_registro_osf_p2.md`, `OSF/emenda_0*.md`; OSF https://doi.org/10.17605/OSF.IO/SMZTQ |
| Section 2 (identification, Tables 2, grid of Section 2.4) | `analitico/` (C13, C13g, C13h, C16), `estudo2/fisher_info_schemes.py` |
| Proposition 2, general form (Supplement S1, numerical check) | `planejador/V2_sens_tau/prop2_general.py` |
| Study 1 (pilot): fits and criteria | `results/pilot/`, `results/pilot_criteria.csv`, `analyze_pilot.R`, `analise_R.out`; calibration of Amendment 2: `results/calibration_2000/` |
| Study 2 (preregistered comparison) | `estudo2/preregistro_estudo2.md`, `run_study2.R`, `results/study2/`, `analyze_study2.R` |
| Study 2b (exploratory, 300 prompts) | `estudo2/celula2_exploratoria.md`, `results/study2b/`, `analyze_study2b.R` |
| Study 2d (exploratory, SD of α 0.5) | `estudo2/celula4_tau_alpha.md`, `results/study2d/`, `analyze_study2d.R`; shard prompts `docs/prompt_shards_estudo2d.md` |
| Specified, not run (Section 8.3) | `estudo2/celula3_exploratoria.md` (Study 2c), `estudo2/reajuste_rho0.md`, `analyze_study2c.R`, `analyze_refit_rho0.R` |
| Planner against full fits (Table 6), strict convergence (23b) | `planejador/V5_study2/`, `planejador/V5_study2b/` |
| Planner specification and dated records | `planejador/E1_especificacao.md` |
| Sensitivity to the between-person spread (Section 6.4, Table 7, Figure 4) | `planejador/V2_sens_tau/sens_tau.R`, `sens_tau.csv` |
| Figures 1–4 | `planejador/V2_sens_tau/make_figs.py` (copy the per-replication CSVs of `results/study2`, `results/study2b` and `results/study2d` to `$FIG_DATA/{study2,study2b,study2d}/`) |
| Tutorial (Section 7, Supplement S7) | `tutorial/` (scripts and their printed output, emaconsequence 0.1.0, `set.seed(1)`) |
| Status of each compute shard | `results/shard_status/` |


Code for a pre-registered simulation study: how should ecological momentary assessment (EMA) be designed to estimate learning and forgetting? The study asks when the memory-decay rate (δ) and the consequence jump (α) of a marked-intensity model of state transitions (model M3) are recoverable under EMA designs.

- Pre-registration (OSF): https://doi.org/10.17605/OSF.IO/SMZTQ (registered 2026-12-04). The full plan is in `docs/pre_registro_osf_p2.md`.
- License: code under MIT (`LICENSE`); registration materials under CC-By 4.0 on OSF.

## Layout
- `oracle_py/p2m3/`: M3 generator (regime R1) in Python, used as an oracle. Tests: `tests/test_m3.py`.
- `R/m3_generator.R`: port of the generator in R. `R/stan_data.R`, `R/fit_models.R`: data preparation and fitting (cmdstanr).
- `stan/`: `m3_hier_r1.stan` (hierarchical M3), `lagged_logit_hier.stan` (C1, C3), `ar1_dsem_hier.stan` (C2).
- `tests/`: unit tests (Python and testthat). `run_tests.R` runs them.
- `R/pilot_config.R`, `R/pilot.R`, `run_pilot.R`, `analyze_pilot.R`: pilot (Sprint 3).
- `results/`: outputs; on branch `submissao-brm` the per-replication CSVs of every study are tracked (see the table above).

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
