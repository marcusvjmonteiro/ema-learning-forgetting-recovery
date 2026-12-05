# Prompt for a Claude Code cloud session (efficiency tests for the P2 pilot)

Repository: https://github.com/marcusvjmonteiro/ema-learning-forgetting-recovery (public; branch main).
Read first: README.md, docs/pre_registro_osf_p2.md (the registered plan, sections 5-9), R/pilot_config.R, R/pilot.R, run_pilot.R, analyze_pilot.R, stan/*.stan.

## Context
Pre-registered simulation study (OSF DOI 10.17605/OSF.IO/SMZTQ) on recovery of memory decay (delta) and consequence jump (alpha) of a hierarchical logistic model (M3). The code was tested on Windows only. A benchmark on the author's machine (N=100, T=100, 4 chains, 1000+1000 iterations, adapt_delta 0.95) gave: M3 ~12 min per fit in arm 1 (paired) and ~23 min in arm 2 (jitter/twolag/fixed); C1 (simple logit) ~3.5 min; projected pilot ~197 h single process. M3 in arm 2 failed the registered convergence rule in 3 of 3 fits (min bulk ESS 70-180, R-hat up to 1.05); the suspects are tau_logdelta and rho.

Amendment 1 (docs/emenda_01_2026-12-05.md) is in force: criterion 3 uses the location parameters; the strict all-parameter rule is reported as secondary. Report per-parameter ESS under both.

## Hard rules
1. The pre-registered content is fixed: thresholds (CRIT in R/pilot_config.R), the convergence rule (R-hat <= 1.01, bulk and tail ESS >= 400, divergences <= 0.5%), priors, the data-generating values in PILOT, R = 200, N = 100, T = 100. Do NOT change any of them. If you think one should change, write the argument in the report and stop; the author decides.
2. The Stan likelihood must stay mathematically identical. After any change to a .stan file, run tests/testthat/test_stan_m3.R test (2a) (log-likelihood equals the closed-form sum) and report it. Do not change the priors.
3. Tell the author about every download or install (source, size, purpose) BEFORE running it and list them all in the report. Only use CRAN, GitHub releases of stan-dev/cmdstan, and the standard package registries. If a host is blocked by the proxy, do not route around it: report it.
4. Work on a new branch `efficiency-dev`. Do not push to main and do not push tags. Do not run the pilot (`run_pilot.R pilot`) and do not create the tag pilot-v1; stop after the report.
5. Never delete results the author produced; keep outputs under results/ (git-ignored) except the report.

## Tasks
1. Environment: report nproc, RAM and any session time/process limits. Install R (>= 4.4 is fine), cmdstanr and CmdStan 2.40.0 (same as the author) and the R packages the code needs (see R/*.R). Report what was installed.
2. Sanity: run `Rscript debug_one.R` and `Rscript run_pilot.R mini` (confirm no ERROR lines; Amendment 1 added a converged_loc column), then `Rscript run_tests.R sprint1`, `sprint2` (at least test 2a) and `c2`. Report pass/fail and times.
3. Efficiency experiments on M3 with the same data as the benchmark (use run_replication-style data for arm2 reps 1-3 and arm1 reps 1-3; seeds from R/pilot.R). For each variant report wall time and, per population parameter (mu_beta, mu_alpha, mu_logdelta, tau_beta, tau_alpha, tau_logdelta, rho), R-hat, bulk ESS, tail ESS, plus divergences and treedepth saturation:
   a. baseline (current settings);
   b. adapt_delta 0.99, max_treedepth 12;
   c. 2000 + 2000 iterations;
   d. within-chain parallelism over persons with reduce_sum (only if nproc allows chains x threads);
   e. any sampling-efficiency change that leaves the model and priors unchanged (for example init values, metric, a mathematically equivalent reparametrisation of the (alpha_i, log delta_i) pair), each validated by test 2a.
   Also profile why C1 (a vectorised logit) takes minutes: data transfer, threads, compilation flags (try CXXFLAGS with -O3 -march=native via cmdstan make/local), and report the speedup.
4. Cost model: from the measurements, project the time of the registered pilot (400 arm-replications x 4 methods) on this machine and on nproc cores, with and without the best variant.
5. Write docs/efficiency_report.md (tables, answers to the questions above, what you recommend, what you did not test) and commit it and any .stan or R changes on `efficiency-dev`. Push the branch.
