# Efficiency report: M3 and comparators before the P2 pilot

Branch `efficiency-dev`, written 2026-12-05 in a Claude Code cloud session. It follows `docs/prompt_claude_code_sprint3.md` (version with Amendment 1) and was not run on the author's machine. No pre-registered content was changed. That covers the thresholds in `CRIT`, the convergence rule, the priors, the values in `PILOT`, R, N and T. The pilot was not run and no tag was created. The Stan files added here are new variants. `stan/m3_hier_r1.stan` is untouched.

## 1. Summary (answers first)

- **This machine is about 3x faster than the author's laptop.** Mean M3 fit with the pilot settings: 3.7 min in arm 1 and 6.8 min in arm 2, against 12 and 23 min reported. C1 takes 1.3 min here against 3.5 min. The projected pilot with the registered settings is **~65 h on 4 cores**, against 197 h. The cause of the platform gap was not isolated (section 6).
- **Arm 1 (paired) needs no change.** With the pilot settings M3 converged under the strict rule and under Amendment 1 in 3 of 3 fits. tau_logdelta and rho mix well there because they are essentially prior-only.
- **Arm 2 does not meet the strict rule with any variant at an affordable cost.** Only 1 of the 29 four-chain arm-2 fits passed it: `is2000`, fixed scheme. In the jitter and twolag schemes the bottleneck is rho, with bulk ESS 43-302 across all variants. In the fixed scheme rho reaches 416-641, and the bottleneck is tau_logdelta, with 38-422. In arm 2 the posterior SD of rho is 0.36-0.44, about its prior SD, so rho is weakly identified. Reaching ESS 400 for rho would take roughly 4-8x the registered sampling draws.
- **The Amendment 1 rule is not safe at the registered budget either.** The fixed-scheme benchmark replication (arm 2 rep 3) failed it with the pilot settings because of the location parameters: mu_alpha bulk ESS 303 and R-hat 1.013, mu_logdelta 259 and 1.015. It failed in all 6 variants that keep 1000 sampling iterations per chain. With 2000 sampling iterations it passed in 2 of 3 runs. The amendment says the failures were "never because of the location parameters"; that does not hold for this fit here. A third of arm 2 uses the fixed scheme, and criterion 3 needs about 97.5% observed convergence for its Monte Carlo interval to clear 95% with R = 200. The pilot could therefore fail criterion 3 for a computational reason. This is reported here, not acted on (hard rule 1); see section 8.
- **Best variant tested: `is2000`**, which is 1000 warmup + 2000 sampling iterations, with model, priors and the other settings unchanged. It met Amendment 1 in 6 of 6 fits and the strict rule in 4 of 6, the latter being all of arm 1 plus arm 2 rep 3. It costs 1.4x the baseline per M3 fit. It has the best rate of location-parameter ESS per minute: median 293 against 193 for the baseline. Over all seven parameters its rate, 131, is close to the best (`iter2000`, 143) and above the baseline (109). `iter2000` (2000 + 2000) also met Amendment 1 in 6 of 6, at 1.8x the cost, because warmup takes about half the run time.
- **These did not help:** adapt_delta 0.99 with max_treedepth 12 (2.2x the time, no ESS gain; there was never any treedepth saturation to fix), dense metric (6x slower), the Cholesky reparametrisation of (tau_logdelta, rho), and centring log delta_i. inits uniform(−0.5, 0.5) gave no clear ESS gain. They remove one failure mode: chains started at tau_logdelta ≈ 7 can get stuck (section 5.4).
- **Per-gradient speed:**
  - `-march=native` with `STAN_NO_RANGE_CHECKS`: about 14% less time per leapfrog in M3 and about 10% in C1.
  - The `reduce_sum` code: about 17-21% less time per leapfrog **even without threads**. With threads, 1 chain runs 2.2x faster on 2 threads and 3.2x on 4, relative to the reference code.
  - With 4 cores and 4 chains, parallel chains already use the whole machine. Threads only pay off when there are more cores than concurrent chains.
- **C1 is slow only because of HMC work.** Its time is 2000 iterations x ~31 leapfrog steps x ~0.9 ms per gradient over 10,000 rows. Compilation (17 s, once per session), JSON data transfer (0.02 s) and reading the CSV back (0.3 s) are negligible.
- **Validation:** all variants pass test 2a. They also pass a stronger check added here (2a′) on the `model` block, which the registered 2a does not exercise. Both reparametrisations reproduce the registered prior. That was confirmed analytically, and by prior sampling for the Cholesky variant.

## 2. Environment and installs

Machine: 4 vCPU (Intel Xeon @ 2.10 GHz), 15 GB RAM, no swap, Ubuntu 24.04.5 LTS, g++ 13.3.0, 60 GB free disk. Limits:
- `ulimit` shows no CPU-time limit and allows 64,276 user processes.
- The cgroup sets no CPU or memory cap that the container can see.
- The cloud session is reclaimed after inactivity. Background jobs started from the agent are killed after 2 h, so the long queues were detached with `setsid nohup`.
- Proxy: no host the work needed was blocked. Reached: `cloud.r-project.org`, `stan-dev.r-universe.dev`, `github.com` (cmdstan release asset), `archive.ubuntu.com`. The GitHub API was refused for repositories outside the session scope. It was not needed, because the release asset itself downloaded.

Each download or install was announced in the session before it ran. All of them are listed below.

| what | source | size | purpose |
|---|---|---|---|
| CRAN apt signing key (`marutter_pubkey.asc`) | cloud.r-project.org/bin/linux/ubuntu | 2 KB | trust the CRAN Ubuntu repository |
| `r-base-core`, `r-base-dev` 4.6.2-2.2404.0 + 21 dependency packages (gfortran, BLAS/LAPACK, tcl, libjpeg, ...) | apt: CRAN Ubuntu repo `noble-cran40` + archive.ubuntu.com | 23 .deb, 62.9 MB (incl. libuv1-dev) | R 4.6.2, the author's version |
| `libuv1-dev` 1.48.0 | apt: archive.ubuntu.com | (in the 62.9 MB) | system headers needed to build R package `fs` (dependency of testthat); the first testthat install failed without it |
| 39 R source packages: posterior 1.8.1, data.table 1.18.6.1, testthat 3.3.2, jsonlite 2.0.0, processx 3.10.0, R6, checkmate, withr, fs, pkgload and dependencies | CRAN (cloud.r-project.org), source tarballs compiled locally | 16.7 MB | packages used by R/*.R and the tests |
| cmdstanr 0.9.0 | stan-dev.r-universe.dev (same channel as `R/01_instalar_pacotes.R`; not on CRAN) | 0.8 MB | R interface to CmdStan, the author's version |
| CmdStan 2.40.0 (`cmdstan-2.40.0.tar.gz`) | GitHub release of stan-dev/cmdstan, via `cmdstanr::install_cmdstan(version = "2.40.0")` | 47 MB download, 2.1 GB built | the author's version; build took 2.4 min with 4 cores |

`renv` was not installed because no code path in the tests or the pilot uses it. Python was not used, since the oracle tests were not part of the task.

## 3. Sanity checks

| command | result | time |
|---|---|---|
| `Rscript debug_one.R` | no error (`error == ""`); 23 rows x 27 columns, `converged_loc` present | 65 s |
| `Rscript run_pilot.R mini` | 0 `ERROR` lines, 0 `fit_failed`; `converged_loc` filled for M3, C1, C2, C3 in both arms | 106 s (README estimate on Windows: ~10 min) |
| `Rscript run_tests.R sprint1` | 207 expectations, 0 failures | 104 s |
| `Rscript run_tests.R c2` | 3 expectations, 0 failures | 79 s |
| `Rscript run_tests.R sprint2` | 2a, 2b, 2c pass: 10 expectations, 0 failures | 18.2 min |

No mini-pilot fit meets either convergence rule. That is expected: 2 chains x 300 draws (600 draws) cannot reach ESS 400. The mini only checks the pipeline. The R test logs print a harmless `invalid char string in output conversion` warning because the container locale was C. Later runs used `LANG=C.UTF-8`.

**One numerical edge case in `m3_hier_r1.stan` (not a likelihood error).** During early warmup, `debug_one.R` and the fits print `bernoulli_logit_lpmf: Logit transformed probability parameter[1] is nan`. The cause is in the vectorised code: `decay = exp(-(delta_p[pid] .* dt)) .* keep`. When a warmup proposal makes `delta_p = exp(logdelta_p)` overflow to `inf`, the first row of a person has `dt = 0`, so `inf * 0 = NaN` and the mask `keep` cannot zero it. The proposal is rejected. Such proposals sit where the prior density is negligible, so the posterior is unaffected and test 2a is unaffected. The fix is trivial and keeps the likelihood identical: in `transformed data`, set `dt` to 1 at first rows, which `keep` zeroes anyway. It was not applied here, because no `.stan` change was needed for the experiments. The author decides.

## 4. Validation of the Stan variants (rule 2)

Four new files, all keeping the likelihood and priors of `m3_hier_r1.stan`:
- `m3_hier_r1_rs.stan`: within-chain parallelism with `reduce_sum` over slices of whole persons. Rows of one person are contiguous, so the recursion never crosses a slice.
- `m3_hier_r1_chol.stan`: (tau_logdelta, rho) sampled as the second row of the Cholesky factor, (l21, l22) = tau·(rho, sqrt(1−rho²)). The Jacobian sqrt(1−rho²)/tau is added so the prior on (tau_logdelta, rho) is the registered one.
- `m3_hier_r1_cld.stan`: log delta_i centred given alpha_i, with logdelta_i ~ N(mu_logdelta + tau_logdelta·rho·z_alpha_i, tau_logdelta·sqrt(1−rho²)). This is the same conditional distribution as the non-centred form.
- One more build: `m3_hier_r1_rs.stan` compiled with `STAN_THREADS`.

`efficiency/check_variants_2a.R` runs three checks:

- **(2a)** The registered test, unchanged in substance: `ll_total` from `generated quantities` equals the closed-form sum of Prop. 3.1 on the 2a data and parameters, tolerance 1e-5.
- **(2a′), added.** The registered 2a checks only the explicit loop in `generated quantities`. The sampler uses the vectorised `model` block, which 2a never touches. 2a′ uses CmdStan's standalone `method=log_prob` at the same parameter values, with `prior_only = 0` and `= 1`. Priors and Jacobians are identical in the two calls, so the difference is the model-block log-likelihood. It is compared with the closed-form sum at tolerance 1e-8 relative. Where the unconstrained space is the same as the reference, the gradient is compared too.
- **Prior check** for the reparametrised variants. Prior-only sampling (4 x 20,000 draws) of tau_logdelta, rho and log delta_1, compared with the reference model and with the analytic quantiles of half-N(0, 1) and N(0, 0.5) truncated to (−1, 1).

| build | 2a: rel. error of `ll_total` | pass | 2a′: rel. error of model-block log-lik | pass | gradient vs reference |
|---|---|---|---|---|---|
| reference `m3_hier_r1.stan` | 2.3e-15 | yes | 2.3e-15 | yes | — |
| `m3_hier_r1_rs.stan` (serial) | 2.3e-15 | yes | 2.3e-15 | yes | identical (max abs diff 0) |
| `m3_hier_r1_rs.stan` + `STAN_THREADS` (2 threads) | 2.3e-15 | yes | 1.2e-15 | yes | identical (max abs diff 0); lp differs by 2.6e-13 |
| `m3_hier_r1_chol.stan` | 2.5e-15 | yes | 2.3e-15 | yes | n/a (different unconstrained space) |
| `m3_hier_r1_cld.stan` | 2.5e-16 | yes | 2.5e-16 | yes | n/a (different unconstrained space) |

The registered test itself (`run_tests.R sprint2`, test 2a on `m3_hier_r1.stan`) also passed. `m3_hier_r1.stan` was not modified.

**The prior is unchanged in the reparametrised variants.**
- *Analytic check, both variants.* At the 2a parameter point, the full log density with Jacobians differs from the reference by exactly the log-Jacobian of the change of variables.
  - Cholesky: lp_chol − lp_ref = log 2 − log tau_logdelta = 1.6094. Observed: 1.6094.
  - Centred: lp_cld − lp_ref = −N·log(tau_logdelta·sqrt(1−rho²)) = 4.817230358049. Observed: 4.817230358049, difference 1.4e-13.
- *Prior sampling, Cholesky variant.* tau_logdelta and rho quantiles match the reference model and the analytic half-N(0, 1) and truncated N(0, 0.5): KS p = 0.51 and 0.997, 0 divergences.
- *Prior sampling, centred variant: not informative.* Without data the centred form has the classic funnel at tau_logdelta → 0. Prior-only sampling of it diverged 1389 times and under-sampled small tau, with 5% quantile 0.096 against 0.064 (KS p = 0.0002). That is a sampler failure on the prior-only target, not a different prior. The analytic check above is exact.

## 5. M3 experiments

Data were built exactly as in `run_pilot.R benchmark`: `sim_arm(PILOT, arm, rep)`, with the sampler seed `rep_seed(PILOT, cell, rep)` (`efficiency/common.R::bench_data`). The six datasets are:

| data | scheme | signals (M) | mean occurrences / person | K = 1 occurrences / person |
|---|---|---|---|---|
| arm1 rep1-3 | paired | 10,000 | 38.7-39.7 | 26.9-27.8 |
| arm2 rep1 | jitter | 10,000 | 52.3 | 36.0 |
| arm2 rep2 | twolag | 11,675 | 83.0 | 56.8 |
| arm2 rep3 | fixed | 10,000 | 52.8 | 36.5 |

Unless stated otherwise every fit uses the pilot settings: 4 chains in parallel, 1000 + 1000 iterations, adapt_delta 0.95, max_treedepth 10, CmdStan default inits. Columns:
- "strict" is the registered rule on all seven population parameters: R-hat ≤ 1.01, bulk and tail ESS ≥ 400, divergences ≤ 0.5%.
- "Amend.1" is the same rule on mu_beta, mu_alpha and mu_logdelta plus the divergence rule. It is the same formula as `R/pilot.R`.
- "ms/leapfrog" is the sampling-phase time per leapfrog step, about one gradient. It separates per-gradient cost from geometry.

Variants:

| name | change (model and priors unchanged) | prompt item |
|---|---|---|
| baseline | pilot settings | (a) |
| ad99_td12 | adapt_delta 0.99, max_treedepth 12 | (b) |
| iter2000 | 2000 + 2000 | (c) |
| is2000 | 1000 + 2000 (extra budget on sampling only) | (c), added after the first results |
| rs_* | `reduce_sum` over persons; `rs_CxT` = C chains x T threads; `ref_1x1` = reference code, 1 chain | (d) |
| init05 | inits uniform(−0.5, 0.5) on the unconstrained scale instead of (−2, 2) | (e) |
| init05_is2000 | init05 + 1000 + 2000 | (e) |
| dense | `metric = dense_e` | (e) |
| chol | Cholesky (tau_logdelta, rho), Jacobian kept | (e) |
| cld | centred log delta_i given alpha_i | (e) |
| native | same model, compiled with `-march=native -mtune=native` and `STAN_NO_RANGE_CHECKS` | compile flags |

### 5.1 Where the time goes

The cost of an M3 fit is almost entirely gradient evaluations. There was **no treedepth saturation** in any fit except two: the stuck chain of section 5.4, and the dense metric. Mean tree depth is 5.7-6.2 in arm 1, with 54-79 leapfrog steps per iteration. In arm 2 it is 6.7-7.0, with 108-128 steps. One leapfrog step costs 1.3-1.6 ms with the reference code. Arm 2 costs about twice arm 1 because of geometry, roughly twice as many leapfrog steps, and not because of a more expensive gradient. Warmup takes about as long as sampling, or longer: in arm 2 rep 1, 167 s against 161 s per chain. That is why `is2000` costs 1.4x and `iter2000` 1.8x the baseline.

### 5.2 Answers per item

- **(a) baseline.** Arm 1: 3 of 3 fits converge under both rules, minimum bulk ESS 686-987 (tau_logdelta), 3.7 min on average. Arm 2: 0 of 3 under the strict rule. Rho has bulk ESS 50 and 135, tau_logdelta 216. 2 of 3 converge under Amendment 1. The fixed scheme fails because of mu_alpha and mu_logdelta. Average 6.8 min.
- **(b) adapt_delta 0.99, max_treedepth 12.** About 2.2x the time, with 0 divergences against 1-8 in the baseline. Tree depth never reached 12, nor 10 in the baseline, so the larger cap was unused. The smaller step size only lengthened trajectories. ESS of rho and tau_logdelta did not improve: rho 101-223. Convergence was the same as the baseline (3/6 strict, 5/6 Amendment 1). Not recommended.
- **(c) 2000 + 2000.** 1.8x the time. Amendment 1 in 6 of 6 fits. The strict rule still failed in all of arm 2: rho 174-208 in jitter and twolag, tau_logdelta 316-347. Arm 2 rep 2 had 38 divergences, 0.475% of draws, just under the 0.5% limit.
- **(c′) 1000 + 2000 (`is2000`), added.** 1.4x the time. Amendment 1 in 6 of 6. Strict in 4 of 6: arm 1, plus arm 2 rep 3, where the minimum was tau_logdelta 422. Highest median rate of minimum location-parameter ESS per minute among the 4-chain variants: 293 against 193 for the baseline. Over all seven parameters it is second, at 131, after `iter2000` at 143 (Appendix A). The medians mix arms in different proportions for variants run only on arm 2, so compare only variants run on all six datasets.
- **(d) reduce_sum.** nproc = 4 allows 4 chains x 1 thread, 2 x 2, or 1 x 4 (table below). On this machine, 4 chains x 1 thread gives the most draws per core-second. With the `reduce_sum` code it is about 20% faster per leapfrog than the reference code, even serial, which is a cache-locality effect of slicing by person. Threads cut the time of one chain: 1 thread 1.10 ms per leapfrog, 2 threads 0.61, 4 threads 0.42. The reference code takes 1.32. That is useful only with more cores than chains.
- **(e) other changes with the model and priors unchanged.**
  - `init05`: no clear change in ESS. 2 of 6 strict, 5 of 6 Amendment 1, same time as the baseline. It removes the risk of section 5.4.
  - `dense` (dense_e metric): 35.6 min for arm 2 rep 1, which is 6x, with tree depth 9 and 155 saturated iterations. Rho reached 195, but per minute of computing that is worse than the baseline. Stopped after one dataset; see section 9.
  - `chol` ((tau_logdelta, rho) through the Cholesky factor): no gain where it ran normally (rho 116 against 50 in arm 2 rep 1, but tau_logdelta worse in rep 3). In arm 2 rep 2 one chain got stuck (section 5.4). 2 of 6 strict, 4 of 6 Amendment 1. Not recommended.
  - `cld` (centred log delta_i): the hypothesis was that rho mixes badly because the non-centred form forces the 100 z_delta to move with rho. It did not hold. In arm 2: rho 72-120, more divergences (7-27 per fit), tau_logdelta worse in the fixed scheme (ESS 38). In arm 1 it broke fits that converge in the baseline, with 149-359 divergences, R-hat up to 1.15, bulk ESS 18-40, and 14-16 min for two of the three fits. That is the expected funnel: in arm 1, tau_logdelta is barely informed by the data, and centring is known to fail there. Overall 0 of 6 strict, 1 of 6 Amendment 1, 716 divergences. Not recommended.
  - `native` (compile flags): about 14% less time per leapfrog. Same convergence picture as the baseline, since the Monte Carlo trajectories differ but the geometry is the same.

### 5.3 Within-chain threads (arm 2 rep 1)

| layout | code | wall (min) | ms / leapfrog | relative per-chain speed |
|---|---|---|---|---|
| 1 chain x 1 thread | reference | 5.4 | 1.32 | 1.00 |
| 1 chain x 1 thread | reduce_sum | 4.5 | 1.10 | 1.20 |
| 1 chain x 2 threads | reduce_sum | 2.0 | 0.61 | 2.16 |
| 1 chain x 4 threads | reduce_sum | 1.8 | 0.42 | 3.17 |
| 2 chains x 2 threads | reduce_sum | 2.5 | 0.62 | 2.13 per chain |
| 4 chains x 1 thread | reduce_sum | 4.7 | 1.13 | 1.27 (vs baseline 1.43 ms) |
| 4 chains x 1 thread | reference (baseline) | 5.9 | 1.43 | — |

The 1-chain runs exist only for timing; R-hat is not meaningful there. Wall times of single runs also depend on the trajectory, since leapfrog counts differ. The ms-per-leapfrog column is the comparable one.

### 5.4 A stuck chain caused by the default inits

In `chol` on arm 2 rep 2, chain 1 stayed for all 1000 sampling iterations in a region with tau_logdelta ≈ 5-9. The prior on tau_logdelta is half-N(0, 1), so that region has negligible prior mass. Step size was 3.4e-4, every iteration hit tree depth 10, and the fit took 49 min with R-hat 1.6. The other three chains were normal.

CmdStan's default inits are uniform(−2, 2) on the unconstrained scale. They can start tau_logdelta, or l22 in the `chol` variant, at up to e² ≈ 7.4. Adaptation can then fail to leave that region. The reference parametrisation has the same exposure, since tau_logdelta = exp(u). It simply did not happen with the seeds used here. With inits uniform(−0.5, 0.5), tau starts in (0.61, 1.65). The extra ESS from `init05` is not significant, but it removes this failure mode at no cost.

### 5.5 Per-parameter results: baseline and the best variant

Every variant has its own table in Appendix A. Each cell is R-hat / bulk ESS / tail ESS; `*` marks a failure of R-hat ≤ 1.01 or ESS ≥ 400. Rows with rule "both" count for Amendment 1, and all rows count for the strict rule.

**baseline: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)**

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed | arm1 r1 paired | arm1 r2 paired | arm1 r3 paired |
|---|---|---|---|---|---|---|---|
| mu_beta | both | 1.001 / 2917 / 3149 | 1.001 / 3580 / 2961 | 1.003 / 1453 / 2852 | 1.001 / 3804 / 3343 | 1.002 / 2727 / 2592 | 1.001 / 3003 / 2819 |
| mu_alpha | both | 1.006 / 713 / 1859 | 1.002 / 1504 / 2572 | 1.013 / 303 / 696 * | 1.002 / 1800 / 1922 | 1.002 / 2094 / 2278 | 1.002 / 1101 / 2224 |
| mu_logdelta | both | 1.005 / 979 / 1827 | 1.003 / 1352 / 2695 | 1.015 / 259 / 710 * | 1.001 / 1826 / 2186 | 1.003 / 2047 / 2444 | 1.003 / 1035 / 1878 |
| tau_beta | strict only | 1.002 / 1038 / 1037 | 1.009 / 937 / 1743 | 1.001 / 843 / 1123 | 1.001 / 1503 / 2078 | 1.003 / 1171 / 1309 | 1.002 / 1742 / 2022 |
| tau_alpha | strict only | 1.006 / 1349 / 1206 | 1.011 / 427 / 542 * | 1.016 / 391 / 389 * | 1.003 / 1292 / 2001 | 1.000 / 1552 / 1450 | 1.003 / 1490 / 1634 |
| tau_logdelta | strict only | 1.015 / 318 / 1075 * | 1.020 / 238 / 997 * | 1.020 / 216 / 469 * | 1.002 / 987 / 1953 | 1.001 / 686 / 605 | 1.001 / 856 / 1617 |
| rho | strict only | 1.074 / 50 / 52 * | 1.029 / 135 / 221 * | 1.006 / 416 / 998 | 1.000 / 2430 / 2113 | 1.001 / 1924 / 1660 | 1.002 / 1870 / 2248 |

**is2000: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)**

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed | arm1 r1 paired | arm1 r2 paired | arm1 r3 paired |
|---|---|---|---|---|---|---|---|
| mu_beta | both | 1.000 / 5491 / 6072 | 1.000 / 6536 / 6037 | 1.000 / 3341 / 5644 | 1.000 / 7395 / 6519 | 1.000 / 5742 / 5313 | 1.000 / 6165 / 5613 |
| mu_alpha | both | 1.004 / 1148 / 2908 | 1.001 / 3149 / 4927 | 1.005 / 606 / 1099 | 1.001 / 3800 / 4389 | 1.001 / 3975 / 4326 | 1.001 / 2397 / 3961 |
| mu_logdelta | both | 1.003 / 1805 / 3462 | 1.001 / 2762 / 4490 | 1.006 / 542 / 1036 | 1.000 / 3988 / 4623 | 1.001 / 4040 / 4838 | 1.001 / 2305 / 3966 |
| tau_beta | strict only | 1.001 / 2255 / 2478 | 1.003 / 1701 / 2865 | 1.001 / 1666 / 1516 | 1.001 / 3188 / 4883 | 1.001 / 2670 / 3031 | 1.001 / 3184 / 4150 |
| tau_alpha | strict only | 1.004 / 2794 / 2445 | 1.002 / 878 / 1043 | 1.010 / 777 / 932 | 1.000 / 2672 / 3563 | 1.000 / 3361 / 3632 | 1.001 / 3047 / 3330 |
| tau_logdelta | strict only | 1.006 / 718 / 2465 | 1.008 / 526 / 1948 | 1.005 / 422 / 844 | 1.001 / 2271 / 4134 | 1.002 / 1438 / 1407 | 1.001 / 1508 / 2622 |
| rho | strict only | 1.031 / 154 / 213 * | 1.010 / 302 / 419 * | 1.002 / 641 / 991 | 1.000 / 5070 / 4102 | 1.001 / 4001 / 3941 | 1.001 / 3432 / 3784 |

## 6. C1 profile

`efficiency/profile_c1.R`, C1 with the pilot settings (4 chains, 1000 + 1000, adapt_delta 0.95) on arm 1 rep 1 and arm 2 rep 1:

| flags | data | parallel chains | sampler wall (s) | warmup / sampling per chain (s) | ms / leapfrog | leapfrog / iter | min bulk ESS | converged |
|---|---|---|---|---|---|---|---|---|
| default (-O3, generic x86-64) | arm1 | 4 | 80.4 | 45.6 / 28.4 | 0.916 | 31.0 | 877 | yes |
| default | arm1 | 1 (sequential) | 296.6 | 46.3 / 27.6 | 0.890 | 31.0 | 877 | yes |
| default | arm2 | 4 | 83.7 | 51.7 / 27.2 | 0.877 | 31.0 | 597 | yes |
| default | arm2 | 1 (sequential) | 310.4 | 50.4 / 27.0 | 0.870 | 31.0 | 597 | yes |
| -march=native -mtune=native | arm1 | 4 | 79.2 | 45.3 / 26.4 | 0.852 | 31.0 | 969 | yes |
| -march=native -mtune=native | arm2 | 4 | 75.0 | 46.7 / 26.1 | 0.841 | 31.0 | 529 | yes |
| native + `STAN_NO_RANGE_CHECKS` | arm1 | 4 | 72.7 | 42.5 / 25.2 | 0.825 | 30.5 | 825 | yes |
| native + `STAN_NO_RANGE_CHECKS` | arm2 | 4 | 83.4 | 44.9 / 28.7 | 0.813 | 35.5 | 647 | yes |

Other components, per fit: compilation 17 s with default flags and 19-29 s with the others, once per R session, since `compile_models()` is called once in `run_pilot.R`. Writing the data JSON takes 0.006-0.024 s. Reading the CSV back for the summary and convergence report takes 0.24-0.33 s, for 17.6 MB of CSV.

What this says about the "minutes":
1. **Nearly all of it is HMC work.** Per chain: 2000 iterations × ~31 leapfrog steps (tree depth 5) × ~0.9 ms per gradient ≈ 56 s of gradients, plus adaptation. Data transfer and I/O are below 1% of the total.
2. **The per-gradient cost is high for a vectorised logit.** About 90 ns per row at M = 10,000. The likely reason is that `b[pid]` builds an M × K matrix of autodiff variables at every gradient, and `rows_dot_product` adds another M nodes. A formulation without the M × K copy (for K = 1, `b0[pid] + b[pid, 1] .* X[:, 1]`) is a reasonable next step. It was **not tested**, because it would change a `.stan` file of a comparator.
3. **Threads:** running the 4 chains in parallel instead of sequentially gives 3.7x (297 s to 80 s). The pilot code already does this (`parallel_chains = chains`).
4. **Compilation flags:** `-O3` is already CmdStan's default (`O ?= 3` in `stan_math/make/compiler_flags`), so adding it changes nothing. `-march=native -mtune=native` gives 4-7% less time per leapfrog. Adding `STAN_NO_RANGE_CHECKS` gives 7-10% in total, about a 1.1x speedup. The model's posterior is unchanged: mu_b agreed to 3 decimals. The flags were passed per model through cmdstanr `cpp_options` (`CXXFLAGS_OPTIM`, `STAN_NO_RANGE_CHECKS`), which are the make variables `make/local` would set. CmdStan's precompiled `main.o` was not rebuilt with native flags. Its share of the run time is negligible.
5. **Platform:** the same C1 fit takes 1.3 min here and about 3.5 min on the author's Windows laptop, a factor of about 2.7. For M3 the factor is 3.2-3.4. The flags explain only about 10% of that. The rest is the machine, the operating system or the toolchain (RTools/MinGW, the TBB build, antivirus scanning of the CSV output). It cannot be separated from here. Running `run_pilot.R benchmark` under WSL2 on the same laptop would separate the CPU from the Windows toolchain.

Comparators at pilot size, through the pilot engine itself (`fit_one`, `efficiency/time_comparators.R`):

| data | C1 (s) | C2 (s) | C3 (s) | all converged (strict) |
|---|---|---|---|---|
| arm1 rep1 paired | 76 | 95 | 78 | yes |
| arm2 rep1 jitter | 79 | 77 | 108 | yes |
| arm2 rep2 twolag | 84 | 118 | 91 | yes |
| arm2 rep3 fixed | 73 | 151 | 84 | C2 no (R-hat 1.012); C1, C3 yes |

## 7. Cost model

Inputs are measured means on this machine: one fit at a time, 4 chains on 4 cores. The arm-2 means average the three schemes, which rotate equally over replications. Comparator times for arm 1 come from one replication.

| per replication of both arms | baseline | `is2000` | `is2000` + native flags |
|---|---|---|---|
| M3 arm 1 | 3.69 min | 5.21 min | 4.47 min |
| M3 arm 2 | 6.84 min | 9.19 min | 7.88 min |
| C1 + C2 + C3 arm 1 | 4.15 min | 4.15 min | 3.78 min |
| C1 + C2 + C3 arm 2 | 4.80 min | 4.80 min | 4.37 min |
| **total per replication** | **19.5 min** | **23.4 min** | **20.5 min** |
| **pilot (200 replications = 400 arm-replications × 4 methods)** | **64.9 h** | **77.8 h** | **68.3 h** |

How the "native" column was derived. It applies the measured per-leapfrog savings: −14.3% for M3 (1.24 against 1.45 ms per leapfrog, mean over the 3 arm-2 datasets) and −9% for the comparators (C1 measurement). The two were not measured together with `is2000`.

On P cores: replications are independent, so the efficient layout is floor(P/4) fits at once, each with 4 parallel chains. Pilot time ≈ T₄ × 4/P. This assumes enough RAM, which is under 1 GB per fit here, and that no hyperthreads are counted as cores.

| cores | baseline | `is2000` | `is2000` + native |
|---|---|---|---|
| 4 (this machine) | 64.9 h | 77.8 h | 68.3 h |
| 8 | 32.5 h | 38.9 h | 34.2 h |
| 16 | 16.2 h | 19.5 h | 17.1 h |
| 32 | 8.1 h | 9.7 h | 8.5 h |
| 64 | 4.1 h | 4.9 h | 4.3 h |

The same pilot on the author's laptop, scaled by the measured platform factor of about 3.2: about 205 h with the baseline, consistent with the author's 197 h, and about 220 h with `is2000` + native flags. Beyond the 4 chains per fit, within-chain threads (`reduce_sum`) shorten a single fit: 2.2x on 2 threads and 3.2x on 4. They do not raise throughput when the same cores can run another replication, so for the pilot, replication-level parallelism is better.

Not included:
- A rare stuck chain. One of the 50 four-chain M3 fits here took 49 min instead of 8 (section 5.4). At that rate the pilot would see a few such fits.
- The strict rule. Making rho reach ESS 400 in arm 2 would need roughly 16,000-32,000 post-warmup draws per fit, against 4,000 registered. That is about 15-25 min per arm-2 M3 fit here and adds roughly 30-60 h to the 4-core pilot, with no guarantee.

## 8. Recommendations and points for the author

Nothing below was applied. Items 1-4 touch pilot settings or registered content, and the author decides.

1. **Raise the sampling budget, not the warmup or adapt_delta.** Use 1000 warmup + 2000 sampling iterations per chain (`is2000`), or more, for M3 in both arms. Keeping it equal in both arms keeps criterion 5a on the same footing. `PILOT$fit` is not on the list of registered content in hard rule 1, and `pilot_config.R` freezes only at the `pilot-v1` tag. Still, changing it is the author's call. Before fixing the number, check the fixed scheme on data that are **not** pilot data: another `master_seed` or another `cell_id`, so that no pilot replication is seen. In that scheme the location parameters reached bulk ESS of only 520-560 with 8,000 draws, and R-hat was 1.016 in one run. A rule calibrated for about 97.5% convergence probably needs 3000 sampling iterations per chain, about 1.7x the baseline in that arm. Reps 1-3 of the pilot seeds have already been used, by the author's benchmark and here, with the same data. Amendment 1 already discloses them.
2. **Amendment 1 rests on "never because of the location parameters".** That held on the author's machine but not here: the arm-2 fixed-scheme fit failed on mu_alpha and mu_logdelta with the pilot settings, in 6 of 6 sampler variations at 1000 sampling iterations. If the amendment is kept as written, criterion 3 may still fail for computational reasons. Recommendation 1 addresses that without touching the rule.
3. **tau_logdelta is not just weakly identified.** The amendment argues that rho is weakly identified, and its posterior SD of 0.36-0.44 against about 0.42 for the prior supports that. tau_logdelta is different: in arm 2 its posterior SD is 0.08-0.17 against a prior SD of 0.6, so it *is* informed by the data. Its ESS fails only because of slow mixing, at 216-347 with 4,000-8,000 draws. It reaches 400 with about 2x the `is2000` budget. If the grid needs tau and rho performance measures conditional on converged replications (section 7, between-person variances), the strict rule or a stated alternative will be needed there.
4. **Use narrower inits** (`init = 0.5` in `fit_model`). This avoids the stuck-chain failure mode of section 5.4, at no cost.
5. **Purely computational, no effect on the posterior:**
   - Compile with `CXXFLAGS_OPTIM = -march=native -mtune=native` and `STAN_NO_RANGE_CHECKS = true`, through `make/local` or `cpp_options`: about 10-14%.
   - Consider adopting the `reduce_sum` form of M3. It is about 20% faster per gradient even without threads, and it makes threads available on machines with more cores than chains. It passes 2a and 2a′ with an identical gradient.
   - Run replications in parallel on a larger machine. On 16 cores the pilot takes about 17-20 h.
6. **Fix the `inf * 0` edge case in `m3_hier_r1.stan`** (section 3) by setting `dt` to 1 at first rows. It is cosmetic for the posterior, but it removes the NaN messages from the logs. Run 2a and 2a′ after the change.
7. **Do not adopt** adapt_delta 0.99 with treedepth 12, the dense metric, `chol` or `cld`. None of them improved ESS per minute, and `chol` and `cld` made some fits worse.

## 9. What was not tested, and deviations from the prompt

- **Dense metric:** run on 1 of 6 datasets only. It took 35.6 min, 6x the baseline, with a lower rate of ESS per minute. The remaining 5 runs would have taken about 3 h and could not reverse that result. They were stopped deliberately.
- **Combinations not measured:** `reduce_sum` + native flags, `is2000` + native flags, and `is2000` + `reduce_sum`. Their gains are projected multiplicatively in section 7, not measured.
- **Budgets above 2000 sampling iterations** (for example 1000 + 3000 or + 4000), which recommendation 1 suggests. They were not run, so as not to tune on more pilot data. Only the 3 benchmark replications per arm were used, the same data the author's benchmark used.
- **C1/C3 code reformulated without the M × K autodiff copy.** Not tested because it changes a comparator's `.stan` file.
- **Other M3 code:** the 1/delta parametrisation, a partially centred alpha, and a Laplace or INLA-type approximation. The last is the "faster estimator" announced in Amendment 1 and is out of scope.
- **The Windows vs Linux gap:** not reproducible here; section 6 proposes the WSL2 test.
- **Python oracle tests** (`pytest`): not requested.
- **Deviations from the prompt:**
  - The prompt says to use `make/local` for the flags. The same make variables were passed per model through `cpp_options`, and CmdStan's own `main.o` was not rebuilt.
  - Several variants beyond (a)-(e) were added: `is2000`, `init05_is2000`, `cld`, and the thread scaling runs.
  - The registered test 2a was complemented by 2a′, because 2a does not test the model block.
  - The session's original branch was `claude/amazing-faraday-tb2x9w`. Work and pushes are on `efficiency-dev` as the prompt and the author asked.
  - `origin/main` (Amendment 1) was merged into `efficiency-dev`, not rebased.

## Appendix A. All tables (generated by `efficiency/summarize.R`)

Each per-parameter cell is R-hat / bulk ESS / tail ESS. `*` marks a parameter that fails R-hat ≤ 1.01 or ESS ≥ 400. Parameters with rule "both" count for the strict rule and Amendment 1; "strict only" count for the strict rule.

### Fit-level summary

| variant | data | wall min | strict | Amend.1 (loc) | min bulk ESS (par) | min ESS loc | div | td sat | mean depth | leapfrog/iter | ms/leapfrog |
|---|---|---|---|---|---|---|---|---|---|---|---|
| baseline | arm2 r1 jitter | 5.9 | no | yes | 50 (rho) | 713 |   1 | 0/10 | 6.8 | 113 | 1.43 |
| baseline | arm2 r2 twolag | 8.2 | no | yes | 135 (rho) | 1352 |   1 | 0/10 | 7.0 | 128 | 1.57 |
| baseline | arm2 r3 fixed | 6.4 | no | no | 216 (tau_logdelta) | 259 |   0 | 0/10 | 6.7 | 108 | 1.34 |
| baseline | arm1 r1 paired | 3.2 | yes | yes | 987 (tau_logdelta) | 1800 |   0 | 0/10 | 5.7 | 54 | 1.36 |
| baseline | arm1 r2 paired | 3.2 | yes | yes | 686 (tau_logdelta) | 2047 |   8 | 0/10 | 5.8 | 58 | 1.36 |
| baseline | arm1 r3 paired | 4.7 | yes | yes | 856 (tau_logdelta) | 1035 |   0 | 0/10 | 6.2 | 79 | 1.36 |
| ad99_td12 | arm2 r1 jitter | 11.8 | no | yes | 101 (rho) | 810 |   0 | 0/12 | 7.7 | 219 | 1.30 |
| ad99_td12 | arm2 r2 twolag | 20.2 | no | yes | 139 (rho) | 1138 |   0 | 0/12 | 8.0 | 280 | 1.56 |
| ad99_td12 | arm2 r3 fixed | 12.9 | no | no | 136 (tau_logdelta) | 210 |   0 | 0/12 | 7.5 | 199 | 1.41 |
| ad99_td12 | arm1 r1 paired | 6.9 | yes | yes | 1064 (tau_logdelta) | 1848 |   0 | 0/12 | 6.7 | 111 | 1.36 |
| ad99_td12 | arm1 r2 paired | 6.0 | yes | yes | 658 (tau_logdelta) | 1676 |   0 | 0/12 | 6.5 | 94 | 1.29 |
| ad99_td12 | arm1 r3 paired | 6.9 | yes | yes | 985 (tau_logdelta) | 1465 |   0 | 0/12 | 6.7 | 112 | 1.29 |
| iter2000 | arm2 r1 jitter | 12.4 | no | yes | 208 (rho) | 1071 |   2 | 0/10 | 6.7 | 109 | 1.58 |
| iter2000 | arm2 r2 twolag | 14.4 | no | yes | 174 (rho) | 719 |  38 | 0/10 | 6.8 | 117 | 1.50 |
| iter2000 | arm2 r3 fixed | 11.6 | no | yes | 347 (tau_logdelta) | 530 |   0 | 0/10 | 6.7 | 111 | 1.40 |
| iter2000 | arm1 r1 paired | 8.0 | yes | yes | 2293 (tau_logdelta) | 3172 |   0 | 0/10 | 5.8 | 68 | 1.23 |
| iter2000 | arm1 r2 paired | 5.7 | yes | yes | 1458 (tau_logdelta) | 3436 |   1 | 0/10 | 6.0 | 63 | 1.29 |
| iter2000 | arm1 r3 paired | 6.2 | yes | yes | 1676 (tau_logdelta) | 2551 |   1 | 0/10 | 6.0 | 63 | 1.31 |
| init05 | arm2 r1 jitter | 5.7 | no | yes | 119 (rho) | 742 |   1 | 0/10 | 6.5 | 97 | 1.37 |
| init05 | arm2 r2 twolag | 11.1 | no | yes | 103 (rho) | 1378 |   1 | 0/10 | 7.1 | 153 | 1.59 |
| init05 | arm2 r3 fixed | 6.6 | no | no | 180 (tau_logdelta) | 231 |   0 | 0/10 | 6.9 | 123 | 1.44 |
| init05 | arm1 r1 paired | 3.3 | yes | yes | 1205 (tau_logdelta) | 1762 |   0 | 0/10 | 5.8 | 55 | 1.34 |
| init05 | arm1 r2 paired | 3.6 | no | yes | 803 (tau_logdelta) | 1806 |   0 | 0/10 | 6.0 | 63 | 1.29 |
| init05 | arm1 r3 paired | 4.7 | yes | yes | 995 (tau_logdelta) | 1104 |   0 | 0/10 | 5.9 | 69 | 1.30 |
| dense | arm2 r1 jitter | 35.6 | no | yes | 195 (rho) | 1191 |   5 | 155/10 | 9.0 | 588 | 1.32 |
| chol | arm2 r1 jitter | 5.1 | no | yes | 116 (rho) | 759 |   1 | 0/10 | 6.2 | 83 | 1.19 |
| chol | arm2 r2 twolag | 49.4 | no | no | 7 (mu_alpha) | 7 |   3 | 1000/10 | 7.7 | 348 | 1.49 |
| chol | arm2 r3 fixed | 6.7 | no | no | 125 (tau_logdelta) | 200 |   0 | 0/10 | 6.7 | 111 | 1.22 |
| chol | arm1 r1 paired | 5.5 | yes | yes | 546 (tau_logdelta) | 1109 |   1 | 0/10 | 6.1 | 77 | 1.30 |
| chol | arm1 r2 paired | 4.8 | no | yes | 387 (tau_logdelta) | 548 |   5 | 0/10 | 6.0 | 63 | 1.29 |
| chol | arm1 r3 paired | 5.4 | yes | yes | 765 (tau_logdelta) | 1083 |   0 | 0/10 | 6.2 | 79 | 1.28 |
| rs_4x1 | arm2 r1 jitter | 4.7 | no | no | 61 (rho) | 369 |   2 | 0/10 | 6.3 | 86 | 1.13 |
| native | arm2 r1 jitter | 4.9 | no | no | 43 (rho) | 552 |   7 | 0/10 | 6.5 | 100 | 1.17 |
| native | arm2 r2 twolag | 7.2 | no | yes | 156 (rho) | 2156 |   0 | 0/10 | 6.8 | 119 | 1.39 |
| native | arm2 r3 fixed | 5.0 | no | no | 213 (tau_logdelta) | 267 |   0 | 0/10 | 6.5 | 96 | 1.16 |
| cld | arm2 r1 jitter | 4.3 | no | no | 72 (rho) | 368 |  27 | 0/10 | 5.4 | 46 | 1.49 |
| cld | arm2 r2 twolag | 7.1 | no | yes | 120 (rho) | 830 |   8 | 0/10 | 6.6 | 101 | 1.68 |
| cld | arm2 r3 fixed | 4.6 | no | no | 38 (tau_logdelta) | 66 |   7 | 0/10 | 6.1 | 73 | 1.39 |
| cld | arm1 r1 paired | 4.7 | no | no | 40 (mu_logdelta) | 40 | 166 | 0/10 | 5.9 | 65 | 1.35 |
| cld | arm1 r2 paired | 15.7 | no | no | 18 (tau_logdelta) | 34 | 149 | 0/10 | 6.6 | 174 | 1.34 |
| cld | arm1 r3 paired | 14.2 | no | no | 30 (tau_logdelta) | 47 | 359 | 1/10 | 6.7 | 187 | 1.28 |
| init05_is2000 | arm2 r1 jitter | 7.9 | no | yes | 148 (rho) | 940 |   2 | 0/10 | 6.5 | 97 | 1.27 |
| init05_is2000 | arm2 r2 twolag | 15.9 | no | yes | 220 (rho) | 3278 |   2 | 0/10 | 7.1 | 153 | 1.43 |
| init05_is2000 | arm2 r3 fixed | 8.6 | no | no | 390 (tau_logdelta) | 516 |   0 | 0/10 | 6.9 | 123 | 1.27 |
| is2000 | arm2 r1 jitter | 8.2 | no | yes | 154 (rho) | 1148 |   1 | 0/10 | 6.8 | 113 | 1.28 |
| is2000 | arm2 r2 twolag | 10.7 | no | yes | 302 (rho) | 2762 |   3 | 0/10 | 7.0 | 128 | 1.53 |
| is2000 | arm2 r3 fixed | 8.7 | yes | yes | 422 (tau_logdelta) | 542 |   0 | 0/10 | 6.7 | 108 | 1.29 |
| is2000 | arm1 r1 paired | 4.2 | yes | yes | 2271 (tau_logdelta) | 3800 |   0 | 0/10 | 5.7 | 54 | 1.25 |
| is2000 | arm1 r2 paired | 4.3 | yes | yes | 1438 (tau_logdelta) | 3975 |  21 | 0/10 | 5.8 | 58 | 1.30 |
| is2000 | arm1 r3 paired | 7.1 | yes | yes | 1508 (tau_logdelta) | 2305 |   0 | 0/10 | 6.3 | 79 | 1.24 |
| ref_1x1 | arm2 r1 jitter | 5.4 | no | no | 53 (rho) | 282 |   0 | 0/10 | 7.0 | 127 | 1.32 |
| rs_1x1 | arm2 r1 jitter | 4.5 | no | no | 30 (rho) | 207 |   0 | 0/10 | 6.9 | 123 | 1.10 |
| rs_1x2 | arm2 r1 jitter | 2.0 | no | no | 27 (rho) | 151 |   0 | 0/10 | 6.2 | 79 | 0.61 |
| rs_1x4 | arm2 r1 jitter | 1.8 | no | no | 42 (rho) | 270 |   0 | 0/10 | 6.7 | 117 | 0.42 |
| rs_2x2 | arm2 r1 jitter | 2.5 | no | no | 25 (rho) | 315 |   2 | 0/10 | 6.3 | 91 | 0.62 |

### Per-variant aggregate

| variant | fits | mean wall min | arm2 mean min | arm1 mean min | strict conv | Amend.1 conv | median min-ESS(all)/min | median min-ESS(loc)/min | div total |
|---|---|---|---|---|---|---|---|---|---|
| baseline | 6 | 5.3 | 6.8 | 3.7 | 3/6 | 5/6 | 109 | 193 |  10 |
| ad99_td12 | 6 | 10.8 | 15.0 | 6.6 | 3/6 | 5/6 | 60 | 141 |   0 |
| iter2000 | 6 | 9.7 | 12.8 | 6.6 | 3/6 | 6/6 | 143 | 242 |  42 |
| init05 | 6 | 5.8 | 7.8 | 3.9 | 2/6 | 5/6 | 120 | 182 |   2 |
| dense | 1 | 35.6 | 35.6 | - | 0/1 | 1/1 | 5 | 33 |   5 |
| chol | 6 | 12.8 | 20.4 | 5.2 | 2/6 | 4/6 | 52 | 131 |  10 |
| rs_4x1 | 1 | 4.7 | 4.7 | - | 0/1 | 0/1 | 13 | 78 |   2 |
| native | 3 | 5.7 | 5.7 | - | 0/3 | 1/3 | 22 | 113 |   7 |
| cld | 6 | 8.4 | 5.3 | 11.5 | 0/6 | 1/6 | 8 | 11 | 716 |
| init05_is2000 | 3 | 10.8 | 10.8 | - | 0/3 | 2/3 | 19 | 118 |   4 |
| is2000 | 6 | 7.2 | 9.2 | 5.2 | 4/6 | 6/6 | 131 | 293 |  25 |
| ref_1x1 | 1 | 5.4 | 5.4 | - | 0/1 | 0/1 | 10 | 52 |   0 |
| rs_1x1 | 1 | 4.5 | 4.5 | - | 0/1 | 0/1 | 7 | 46 |   0 |
| rs_1x2 | 1 | 2.0 | 2.0 | - | 0/1 | 0/1 | 14 | 77 |   0 |
| rs_1x4 | 1 | 1.8 | 1.8 | - | 0/1 | 0/1 | 23 | 151 |   0 |
| rs_2x2 | 1 | 2.5 | 2.5 | - | 0/1 | 0/1 | 10 | 128 |   2 |

#### baseline: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed | arm1 r1 paired | arm1 r2 paired | arm1 r3 paired |
|---|---|---|---|---|---|---|---|
| mu_beta | both | 1.001 / 2917 / 3149 | 1.001 / 3580 / 2961 | 1.003 / 1453 / 2852 | 1.001 / 3804 / 3343 | 1.002 / 2727 / 2592 | 1.001 / 3003 / 2819 |
| mu_alpha | both | 1.006 / 713 / 1859 | 1.002 / 1504 / 2572 | 1.013 / 303 / 696 * | 1.002 / 1800 / 1922 | 1.002 / 2094 / 2278 | 1.002 / 1101 / 2224 |
| mu_logdelta | both | 1.005 / 979 / 1827 | 1.003 / 1352 / 2695 | 1.015 / 259 / 710 * | 1.001 / 1826 / 2186 | 1.003 / 2047 / 2444 | 1.003 / 1035 / 1878 |
| tau_beta | strict only | 1.002 / 1038 / 1037 | 1.009 / 937 / 1743 | 1.001 / 843 / 1123 | 1.001 / 1503 / 2078 | 1.003 / 1171 / 1309 | 1.002 / 1742 / 2022 |
| tau_alpha | strict only | 1.006 / 1349 / 1206 | 1.011 / 427 / 542 * | 1.016 / 391 / 389 * | 1.003 / 1292 / 2001 | 1.000 / 1552 / 1450 | 1.003 / 1490 / 1634 |
| tau_logdelta | strict only | 1.015 / 318 / 1075 * | 1.020 / 238 / 997 * | 1.020 / 216 / 469 * | 1.002 / 987 / 1953 | 1.001 / 686 / 605 | 1.001 / 856 / 1617 |
| rho | strict only | 1.074 / 50 / 52 * | 1.029 / 135 / 221 * | 1.006 / 416 / 998 | 1.000 / 2430 / 2113 | 1.001 / 1924 / 1660 | 1.002 / 1870 / 2248 |

#### ad99_td12: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed | arm1 r1 paired | arm1 r2 paired | arm1 r3 paired |
|---|---|---|---|---|---|---|---|
| mu_beta | both | 1.003 / 3192 / 2794 | 1.001 / 3191 / 3200 | 1.001 / 1506 / 2911 | 1.001 / 3475 / 3078 | 1.001 / 2737 / 2789 | 1.001 / 3252 / 3108 |
| mu_alpha | both | 1.006 / 810 / 1923 | 1.004 / 1519 / 2488 | 1.017 / 211 / 461 * | 1.002 / 1865 / 2108 | 1.003 / 1811 / 2065 | 1.001 / 1492 / 2447 |
| mu_logdelta | both | 1.002 / 1237 / 2272 | 1.003 / 1138 / 1964 | 1.016 / 210 / 468 * | 1.001 / 1848 / 2074 | 1.003 / 1676 / 2419 | 1.002 / 1465 / 2568 |
| tau_beta | strict only | 1.002 / 1339 / 1904 | 1.006 / 759 / 1216 | 1.009 / 498 / 287 * | 1.001 / 2101 / 2707 | 1.005 / 1141 / 1787 | 1.002 / 1712 / 2456 |
| tau_alpha | strict only | 1.002 / 1217 / 1123 | 1.028 / 278 / 533 * | 1.017 / 220 / 275 * | 1.003 / 1639 / 1933 | 1.001 / 1441 / 1877 | 1.001 / 1719 / 2110 |
| tau_logdelta | strict only | 1.005 / 471 / 1267 | 1.016 / 298 / 1177 * | 1.022 / 136 / 254 * | 1.002 / 1064 / 1800 | 1.004 / 658 / 1201 | 1.003 / 985 / 1568 |
| rho | strict only | 1.032 / 101 / 214 * | 1.037 / 139 / 202 * | 1.012 / 223 / 425 * | 1.001 / 2513 / 2344 | 1.002 / 1408 / 1282 | 1.003 / 2279 / 1939 |

#### iter2000: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed | arm1 r1 paired | arm1 r2 paired | arm1 r3 paired |
|---|---|---|---|---|---|---|---|
| mu_beta | both | 1.000 / 6148 / 6718 | 1.001 / 6232 / 5932 | 1.001 / 3496 / 5642 | 1.000 / 5752 / 6235 | 1.000 / 6541 / 6334 | 1.000 / 6985 / 6356 |
| mu_alpha | both | 1.002 / 1071 / 3140 | 1.003 / 1235 / 719 | 1.004 / 530 / 1260 | 1.002 / 3172 / 3763 | 1.001 / 3436 / 3933 | 1.001 / 2723 / 3809 |
| mu_logdelta | both | 1.002 / 1499 / 3745 | 1.002 / 1450 / 3872 | 1.004 / 562 / 1432 | 1.001 / 3238 / 3942 | 1.001 / 3487 / 4226 | 1.001 / 2551 / 4112 |
| tau_beta | strict only | 1.003 / 2440 / 2648 | 1.002 / 1962 / 2921 | 1.002 / 1576 / 1427 | 1.000 / 3657 / 5203 | 1.001 / 3210 / 4568 | 1.001 / 3203 / 4540 |
| tau_alpha | strict only | 1.003 / 2392 / 1859 | 1.007 / 628 / 894 | 1.002 / 759 / 1066 | 1.001 / 2642 / 3689 | 1.002 / 2874 / 3517 | 1.001 / 2717 / 3360 |
| tau_logdelta | strict only | 1.002 / 739 / 1814 | 1.006 / 316 / 476 * | 1.006 / 347 / 1165 * | 1.001 / 2293 / 3568 | 1.002 / 1458 / 2034 | 1.004 / 1676 / 2782 |
| rho | strict only | 1.011 / 208 / 501 * | 1.017 / 174 / 198 * | 1.007 / 475 / 739 | 1.002 / 3997 / 2735 | 1.001 / 3849 / 3152 | 1.001 / 3393 / 3545 |

#### init05: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed | arm1 r1 paired | arm1 r2 paired | arm1 r3 paired |
|---|---|---|---|---|---|---|---|
| mu_beta | both | 1.000 / 2411 / 2730 | 1.000 / 3393 / 2795 | 1.003 / 2222 / 2775 | 1.001 / 2990 / 3026 | 1.000 / 3529 / 2987 | 1.001 / 3631 / 3231 |
| mu_alpha | both | 1.003 / 742 / 1401 | 1.005 / 1550 / 2122 | 1.016 / 243 / 418 * | 1.000 / 1762 / 1950 | 1.004 / 1806 / 2037 | 1.005 / 1183 / 1926 |
| mu_logdelta | both | 1.001 / 1167 / 1761 | 1.002 / 1378 / 2096 | 1.019 / 231 / 431 * | 1.000 / 1885 / 2283 | 1.004 / 1844 / 2274 | 1.002 / 1104 / 2073 |
| tau_beta | strict only | 1.003 / 924 / 1396 | 1.003 / 836 / 1427 | 1.007 / 1140 / 1195 | 1.001 / 2021 / 2518 | 1.013 / 867 / 1993 * | 1.003 / 1356 / 2148 |
| tau_alpha | strict only | 1.002 / 1489 / 1368 | 1.011 / 582 / 636 * | 1.016 / 412 / 378 * | 1.003 / 1392 / 2475 | 1.004 / 1832 / 2195 | 1.001 / 1488 / 1639 |
| tau_logdelta | strict only | 1.002 / 555 / 1286 | 1.019 / 216 / 609 * | 1.024 / 180 / 424 * | 1.004 / 1205 / 1869 | 1.013 / 803 / 642 * | 1.005 / 995 / 1956 |
| rho | strict only | 1.019 / 119 / 246 * | 1.049 / 103 / 202 * | 1.014 / 233 / 253 * | 1.002 / 1771 / 1641 | 1.001 / 1869 / 1919 | 1.004 / 1623 / 1493 |

#### dense: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter |
|---|---|---|
| mu_beta | both | 1.000 / 3519 / 3024 |
| mu_alpha | both | 1.007 / 1191 / 3290 |
| mu_logdelta | both | 1.004 / 2032 / 3558 |
| tau_beta | strict only | 0.999 / 2285 / 2609 |
| tau_alpha | strict only | 1.002 / 2819 / 2058 |
| tau_logdelta | strict only | 1.011 / 969 / 2201 * |
| rho | strict only | 1.041 / 195 / 454 * |

#### chol: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed | arm1 r1 paired | arm1 r2 paired | arm1 r3 paired |
|---|---|---|---|---|---|---|---|
| mu_beta | both | 1.001 / 2516 / 2692 | 1.590 / 7 / 11 * | 1.000 / 1419 / 2952 | 1.002 / 2025 / 2248 | 1.002 / 1165 / 548 | 1.001 / 3436 / 3160 |
| mu_alpha | both | 1.006 / 759 / 1786 | 1.601 / 7 / 11 * | 1.013 / 200 / 386 * | 1.007 / 1117 / 1894 | 1.001 / 1667 / 1489 | 1.007 / 1142 / 1546 |
| mu_logdelta | both | 1.004 / 1218 / 2215 | 1.125 / 21 / 634 * | 1.013 / 217 / 397 * | 1.007 / 1109 / 1794 | 1.001 / 1723 / 1701 | 1.007 / 1083 / 1870 |
| tau_beta | strict only | 1.004 / 1071 / 951 | 1.543 / 7 / 34 * | 1.003 / 644 / 444 | 1.003 / 1362 / 1998 | 1.003 / 951 / 1650 | 1.002 / 1626 / 1856 |
| tau_alpha | strict only | 1.004 / 1415 / 1301 | 1.463 / 8 / 40 * | 1.009 / 293 / 278 * | 1.004 / 976 / 1032 | 1.002 / 1647 / 2317 | 1.003 / 1501 / 1782 |
| tau_logdelta | strict only | 1.006 / 496 / 1347 | 1.553 / 7 / 15 * | 1.026 / 125 / 282 * | 1.002 / 546 / 521 | 1.008 / 387 / 302 * | 1.007 / 765 / 936 |
| rho | strict only | 1.027 / 116 / 181 * | 1.026 / 205 / 128 * | 1.029 / 136 / 134 * | 1.002 / 1976 / 1756 | 1.000 / 2465 / 1922 | 1.003 / 1274 / 2007 |

#### rs_4x1: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter |
|---|---|---|
| mu_beta | both | 1.000 / 2063 / 2632 |
| mu_alpha | both | 1.016 / 369 / 1442 * |
| mu_logdelta | both | 1.008 / 639 / 1686 |
| tau_beta | strict only | 1.004 / 751 / 521 |
| tau_alpha | strict only | 1.003 / 1197 / 1293 |
| tau_logdelta | strict only | 1.020 / 201 / 731 * |
| rho | strict only | 1.065 / 61 / 169 * |

#### native: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed |
|---|---|---|---|---|
| mu_beta | both | 1.002 / 2815 / 3124 | 1.001 / 3948 / 3420 | 1.001 / 1784 / 2421 |
| mu_alpha | both | 1.011 / 552 / 1484 * | 1.001 / 2156 / 2391 | 1.010 / 267 / 516 * |
| mu_logdelta | both | 1.006 / 954 / 2089 | 1.001 / 2405 / 2939 | 1.009 / 273 / 500 * |
| tau_beta | strict only | 1.002 / 1010 / 832 | 1.004 / 1045 / 1653 | 1.001 / 1159 / 1327 |
| tau_alpha | strict only | 1.003 / 1033 / 787 | 1.004 / 491 / 609 | 1.006 / 402 / 713 |
| tau_logdelta | strict only | 1.022 / 296 / 1078 * | 1.011 / 303 / 1202 * | 1.013 / 213 / 450 * |
| rho | strict only | 1.074 / 43 / 188 * | 1.017 / 156 / 308 * | 1.006 / 303 / 392 * |

#### cld: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed | arm1 r1 paired | arm1 r2 paired | arm1 r3 paired |
|---|---|---|---|---|---|---|---|
| mu_beta | both | 1.002 / 1202 / 2254 | 1.001 / 1851 / 2899 | 1.010 / 592 / 1970 | 1.004 / 1108 / 1738 | 1.006 / 823 / 2311 | 1.025 / 1072 / 2674 * |
| mu_alpha | both | 1.015 / 368 / 485 * | 1.002 / 830 / 1522 | 1.047 / 68 / 157 * | 1.083 / 51 / 233 * | 1.087 / 34 / 44 * | 1.070 / 61 / 197 * |
| mu_logdelta | both | 1.011 / 428 / 847 * | 1.007 / 871 / 1849 | 1.052 / 66 / 193 * | 1.097 / 40 / 87 * | 1.093 / 34 / 50 * | 1.074 / 56 / 47 * |
| tau_beta | strict only | 1.005 / 914 / 1168 | 1.001 / 753 / 1189 | 1.007 / 735 / 505 | 1.005 / 1002 / 2087 | 1.001 / 1307 / 1995 | 1.055 / 70 / 152 * |
| tau_alpha | strict only | 1.011 / 434 / 510 * | 1.033 / 136 / 316 * | 1.024 / 296 / 327 * | 1.006 / 585 / 744 | 1.002 / 708 / 1077 | 1.032 / 212 / 139 * |
| tau_logdelta | strict only | 1.012 / 406 / 821 * | 1.003 / 421 / 812 | 1.093 / 38 / 102 * | 1.069 / 40 / 69 * | 1.153 / 18 / 13 * | 1.121 / 30 / 76 * |
| rho | strict only | 1.071 / 72 / 181 * | 1.029 / 120 / 60 * | 1.047 / 98 / 202 * | 1.022 / 201 / 365 * | 1.015 / 212 / 80 * | 1.042 / 95 / 403 * |

#### init05_is2000: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed |
|---|---|---|---|---|
| mu_beta | both | 1.000 / 4607 / 5742 | 1.000 / 6997 / 6032 | 1.003 / 3456 / 5967 |
| mu_alpha | both | 1.004 / 940 / 3106 | 1.002 / 3379 / 4807 | 1.012 / 516 / 760 * |
| mu_logdelta | both | 1.002 / 1439 / 3922 | 1.001 / 3278 / 4829 | 1.011 / 553 / 955 * |
| tau_beta | strict only | 1.002 / 1903 / 1860 | 1.001 / 1729 / 2781 | 1.004 / 1797 / 1481 |
| tau_alpha | strict only | 1.001 / 2392 / 2932 | 1.006 / 1110 / 973 | 1.005 / 791 / 893 |
| tau_logdelta | strict only | 1.002 / 797 / 1517 | 1.011 / 448 / 1344 * | 1.016 / 390 / 673 * |
| rho | strict only | 1.021 / 148 / 498 * | 1.022 / 220 / 564 * | 1.009 / 497 / 615 |

#### is2000: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter | arm2 r2 twolag | arm2 r3 fixed | arm1 r1 paired | arm1 r2 paired | arm1 r3 paired |
|---|---|---|---|---|---|---|---|
| mu_beta | both | 1.000 / 5491 / 6072 | 1.000 / 6536 / 6037 | 1.000 / 3341 / 5644 | 1.000 / 7395 / 6519 | 1.000 / 5742 / 5313 | 1.000 / 6165 / 5613 |
| mu_alpha | both | 1.004 / 1148 / 2908 | 1.001 / 3149 / 4927 | 1.005 / 606 / 1099 | 1.001 / 3800 / 4389 | 1.001 / 3975 / 4326 | 1.001 / 2397 / 3961 |
| mu_logdelta | both | 1.003 / 1805 / 3462 | 1.001 / 2762 / 4490 | 1.006 / 542 / 1036 | 1.000 / 3988 / 4623 | 1.001 / 4040 / 4838 | 1.001 / 2305 / 3966 |
| tau_beta | strict only | 1.001 / 2255 / 2478 | 1.003 / 1701 / 2865 | 1.001 / 1666 / 1516 | 1.001 / 3188 / 4883 | 1.001 / 2670 / 3031 | 1.001 / 3184 / 4150 |
| tau_alpha | strict only | 1.004 / 2794 / 2445 | 1.002 / 878 / 1043 | 1.010 / 777 / 932 | 1.000 / 2672 / 3563 | 1.000 / 3361 / 3632 | 1.001 / 3047 / 3330 |
| tau_logdelta | strict only | 1.006 / 718 / 2465 | 1.008 / 526 / 1948 | 1.005 / 422 / 844 | 1.001 / 2271 / 4134 | 1.002 / 1438 / 1407 | 1.001 / 1508 / 2622 |
| rho | strict only | 1.031 / 154 / 213 * | 1.010 / 302 / 419 * | 1.002 / 641 / 991 | 1.000 / 5070 / 4102 | 1.001 / 4001 / 3941 | 1.001 / 3432 / 3784 |

#### ref_1x1: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter |
|---|---|---|
| mu_beta | both | 1.003 / 796 / 667 |
| mu_alpha | both | 1.003 / 282 / 590 * |
| mu_logdelta | both | 0.999 / 341 / 404 * |
| tau_beta | strict only | 1.005 / 359 / 348 * |
| tau_alpha | strict only | 0.999 / 373 / 396 * |
| tau_logdelta | strict only | 1.012 / 161 / 392 * |
| rho | strict only | 1.021 / 53 / 40 * |

#### rs_1x1: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter |
|---|---|---|
| mu_beta | both | 1.000 / 694 / 645 |
| mu_alpha | both | 1.005 / 207 / 601 * |
| mu_logdelta | both | 1.006 / 287 / 499 * |
| tau_beta | strict only | 1.008 / 108 / 38 * |
| tau_alpha | strict only | 0.999 / 343 / 358 * |
| tau_logdelta | strict only | 1.000 / 104 / 388 * |
| rho | strict only | 1.014 / 30 / 46 * |

#### rs_1x2: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter |
|---|---|---|
| mu_beta | both | 1.002 / 450 / 636 |
| mu_alpha | both | 1.002 / 189 / 425 * |
| mu_logdelta | both | 1.008 / 151 / 196 * |
| tau_beta | strict only | 1.005 / 124 / 99 * |
| tau_alpha | strict only | 1.004 / 183 / 128 * |
| tau_logdelta | strict only | 1.002 / 187 / 639 * |
| rho | strict only | 1.017 / 27 / 54 * |

#### rs_1x4: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter |
|---|---|---|
| mu_beta | both | 1.000 / 849 / 739 |
| mu_alpha | both | 1.000 / 270 / 662 * |
| mu_logdelta | both | 1.003 / 473 / 681 |
| tau_beta | strict only | 1.004 / 354 / 496 * |
| tau_alpha | strict only | 1.001 / 566 / 437 |
| tau_logdelta | strict only | 1.002 / 149 / 432 * |
| rho | strict only | 1.006 / 42 / 96 * |

#### rs_2x2: R-hat / bulk ESS / tail ESS (* fails R-hat <= 1.01 or ESS >= 400)

| parameter | rule | arm2 r1 jitter |
|---|---|---|
| mu_beta | both | 1.002 / 1458 / 1703 |
| mu_alpha | both | 1.013 / 315 / 730 * |
| mu_logdelta | both | 1.006 / 480 / 855 |
| tau_beta | strict only | 1.006 / 561 / 1015 |
| tau_alpha | strict only | 1.003 / 442 / 268 * |
| tau_logdelta | strict only | 1.020 / 188 / 425 * |
| rho | strict only | 1.088 / 25 / 103 * |

### Posterior means by variant (same posterior expected up to Monte Carlo error)

| ds | par | baseline | ad99_td12 | iter2000 | init05 | dense | chol | rs_4x1 | native | cld | init05_is2000 | is2000 | ref_1x1 | rs_1x1 | rs_1x2 | rs_1x4 | rs_2x2 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| arm1 r1 paired | mu_beta | -0.516 | -0.515 | -0.514 | -0.515 | NA | -0.516 | NA | NA | -0.514 | NA | -0.516 | NA | NA | NA | NA | NA |
| arm1 r1 paired | mu_alpha | 1.502 | 1.435 | 1.477 | 1.465 | NA | 1.468 | NA | NA | 1.406 | NA | 1.486 | NA | NA | NA | NA | NA |
| arm1 r1 paired | mu_logdelta | -0.388 | -0.436 | -0.402 | -0.407 | NA | -0.414 | NA | NA | -0.504 | NA | -0.396 | NA | NA | NA | NA | NA |
| arm1 r1 paired | tau_beta | 0.222 | 0.221 | 0.222 | 0.221 | NA | 0.221 | NA | NA | 0.220 | NA | 0.222 | NA | NA | NA | NA | NA |
| arm1 r1 paired | tau_alpha | 0.305 | 0.297 | 0.301 | 0.312 | NA | 0.310 | NA | NA | 0.292 | NA | 0.306 | NA | NA | NA | NA | NA |
| arm1 r1 paired | tau_logdelta | 0.313 | 0.303 | 0.300 | 0.304 | NA | 0.300 | NA | NA | 0.361 | NA | 0.306 | NA | NA | NA | NA | NA |
| arm1 r1 paired | rho | 0.065 | 0.056 | 0.065 | 0.067 | NA | 0.048 | NA | NA | 0.055 | NA | 0.065 | NA | NA | NA | NA | NA |
| arm1 r2 paired | mu_beta | -0.533 | -0.532 | -0.533 | -0.533 | NA | -0.535 | NA | NA | -0.532 | NA | -0.533 | NA | NA | NA | NA | NA |
| arm1 r2 paired | mu_alpha | 1.413 | 1.404 | 1.391 | 1.389 | NA | 1.408 | NA | NA | 1.516 | NA | 1.411 | NA | NA | NA | NA | NA |
| arm1 r2 paired | mu_logdelta | -0.445 | -0.453 | -0.461 | -0.470 | NA | -0.462 | NA | NA | -0.334 | NA | -0.451 | NA | NA | NA | NA | NA |
| arm1 r2 paired | tau_beta | 0.236 | 0.237 | 0.236 | 0.236 | NA | 0.236 | NA | NA | 0.236 | NA | 0.237 | NA | NA | NA | NA | NA |
| arm1 r2 paired | tau_alpha | 0.288 | 0.282 | 0.288 | 0.284 | NA | 0.283 | NA | NA | 0.288 | NA | 0.286 | NA | NA | NA | NA | NA |
| arm1 r2 paired | tau_logdelta | 0.348 | 0.355 | 0.345 | 0.345 | NA | 0.352 | NA | NA | 0.395 | NA | 0.349 | NA | NA | NA | NA | NA |
| arm1 r2 paired | rho | 0.051 | 0.060 | 0.056 | 0.057 | NA | 0.059 | NA | NA | 0.066 | NA | 0.057 | NA | NA | NA | NA | NA |
| arm1 r3 paired | mu_beta | -0.530 | -0.529 | -0.529 | -0.528 | NA | -0.529 | NA | NA | -0.531 | NA | -0.530 | NA | NA | NA | NA | NA |
| arm1 r3 paired | mu_alpha | 1.263 | 1.301 | 1.271 | 1.271 | NA | 1.282 | NA | NA | 1.301 | NA | 1.263 | NA | NA | NA | NA | NA |
| arm1 r3 paired | mu_logdelta | -0.222 | -0.182 | -0.218 | -0.199 | NA | -0.205 | NA | NA | -0.173 | NA | -0.221 | NA | NA | NA | NA | NA |
| arm1 r3 paired | tau_beta | 0.199 | 0.199 | 0.198 | 0.201 | NA | 0.198 | NA | NA | 0.199 | NA | 0.199 | NA | NA | NA | NA | NA |
| arm1 r3 paired | tau_alpha | 0.347 | 0.348 | 0.343 | 0.336 | NA | 0.340 | NA | NA | 0.345 | NA | 0.347 | NA | NA | NA | NA | NA |
| arm1 r3 paired | tau_logdelta | 0.451 | 0.441 | 0.445 | 0.447 | NA | 0.433 | NA | NA | 0.460 | NA | 0.452 | NA | NA | NA | NA | NA |
| arm1 r3 paired | rho | 0.006 | 0.018 | 0.011 | 0.015 | NA | -0.003 | NA | NA | 0.054 | NA | 0.007 | NA | NA | NA | NA | NA |
| arm2 r1 jitter | mu_beta | -0.491 | -0.489 | -0.490 | -0.490 | -0.490 | -0.490 | -0.491 | -0.490 | -0.491 | -0.490 | -0.490 | -0.491 | -0.491 | -0.491 | -0.491 | -0.488 |
| arm2 r1 jitter | mu_alpha | 0.973 | 0.968 | 0.972 | 0.970 | 0.971 | 0.964 | 0.964 | 0.976 | 0.966 | 0.973 | 0.973 | 0.966 | 0.952 | 0.961 | 0.969 | 0.979 |
| arm2 r1 jitter | mu_logdelta | -0.555 | -0.558 | -0.556 | -0.556 | -0.555 | -0.560 | -0.565 | -0.555 | -0.562 | -0.554 | -0.554 | -0.565 | -0.576 | -0.572 | -0.558 | -0.546 |
| arm2 r1 jitter | tau_beta | 0.205 | 0.209 | 0.209 | 0.207 | 0.208 | 0.207 | 0.207 | 0.207 | 0.211 | 0.207 | 0.207 | 0.205 | 0.201 | 0.202 | 0.208 | 0.210 |
| arm2 r1 jitter | tau_alpha | 0.131 | 0.135 | 0.130 | 0.129 | 0.130 | 0.126 | 0.136 | 0.131 | 0.125 | 0.130 | 0.130 | 0.126 | 0.141 | 0.137 | 0.127 | 0.131 |
| arm2 r1 jitter | tau_logdelta | 0.649 | 0.640 | 0.644 | 0.649 | 0.647 | 0.640 | 0.637 | 0.651 | 0.639 | 0.649 | 0.648 | 0.641 | 0.626 | 0.629 | 0.646 | 0.649 |
| arm2 r1 jitter | rho | 0.129 | 0.088 | 0.102 | 0.074 | 0.084 | 0.036 | 0.047 | 0.155 | 0.081 | 0.114 | 0.111 | 0.087 | -0.033 | -0.031 | 0.102 | 0.109 |
| arm2 r2 twolag | mu_beta | -0.560 | -0.561 | -0.560 | -0.559 | NA | -0.641 | NA | -0.561 | -0.561 | -0.560 | -0.561 | NA | NA | NA | NA | NA |
| arm2 r2 twolag | mu_alpha | 1.031 | 1.028 | 1.035 | 1.035 | NA | 1.142 | NA | 1.029 | 1.030 | 1.033 | 1.031 | NA | NA | NA | NA | NA |
| arm2 r2 twolag | mu_logdelta | -0.737 | -0.741 | -0.737 | -0.734 | NA | -0.718 | NA | -0.741 | -0.742 | -0.737 | -0.739 | NA | NA | NA | NA | NA |
| arm2 r2 twolag | tau_beta | 0.136 | 0.134 | 0.138 | 0.134 | NA | 0.105 | NA | 0.139 | 0.136 | 0.135 | 0.134 | NA | NA | NA | NA | NA |
| arm2 r2 twolag | tau_alpha | 0.222 | 0.211 | 0.218 | 0.214 | NA | 0.168 | NA | 0.219 | 0.215 | 0.218 | 0.219 | NA | NA | NA | NA | NA |
| arm2 r2 twolag | tau_logdelta | 0.519 | 0.508 | 0.524 | 0.530 | NA | 0.388 | NA | 0.511 | 0.519 | 0.522 | 0.517 | NA | NA | NA | NA | NA |
| arm2 r2 twolag | rho | -0.054 | -0.115 | -0.015 | -0.025 | NA | -0.038 | NA | -0.086 | -0.059 | -0.047 | -0.061 | NA | NA | NA | NA | NA |
| arm2 r3 fixed | mu_beta | -0.478 | -0.477 | -0.477 | -0.479 | NA | -0.477 | NA | -0.476 | -0.480 | -0.478 | -0.479 | NA | NA | NA | NA | NA |
| arm2 r3 fixed | mu_alpha | 0.725 | 0.722 | 0.737 | 0.720 | NA | 0.733 | NA | 0.721 | 0.706 | 0.725 | 0.720 | NA | NA | NA | NA | NA |
| arm2 r3 fixed | mu_logdelta | -0.866 | -0.865 | -0.848 | -0.874 | NA | -0.858 | NA | -0.868 | -0.900 | -0.866 | -0.875 | NA | NA | NA | NA | NA |
| arm2 r3 fixed | tau_beta | 0.226 | 0.227 | 0.226 | 0.224 | NA | 0.226 | NA | 0.228 | 0.226 | 0.225 | 0.225 | NA | NA | NA | NA | NA |
| arm2 r3 fixed | tau_alpha | 0.316 | 0.320 | 0.308 | 0.318 | NA | 0.317 | NA | 0.320 | 0.332 | 0.317 | 0.322 | NA | NA | NA | NA | NA |
| arm2 r3 fixed | tau_logdelta | 0.458 | 0.462 | 0.479 | 0.453 | NA | 0.475 | NA | 0.457 | 0.432 | 0.460 | 0.450 | NA | NA | NA | NA | NA |
| arm2 r3 fixed | rho | -0.175 | -0.190 | -0.152 | -0.189 | NA | -0.130 | NA | -0.177 | -0.205 | -0.180 | -0.190 | NA | NA | NA | NA | NA |

## Appendix B. Reproduction

All scripts are in `efficiency/`. Outputs go to `results/efficiency/`, which is git-ignored.

    Rscript efficiency/check_variants_2a.R          # 2a, 2a', prior checks
    Rscript efficiency/run_m3.R <variant> [arm2:1,arm1:3,...]
    Rscript efficiency/run_m3_more.R <is2000|init05_is2000> [...]
    Rscript efficiency/run_m3_cld.R cld [...]
    Rscript efficiency/profile_c1.R
    Rscript efficiency/time_comparators.R
    Rscript efficiency/summarize.R                  # tables of Appendix A
