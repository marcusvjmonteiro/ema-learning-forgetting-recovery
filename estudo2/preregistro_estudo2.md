# Pre-registration, Study 2: how much does each EMA sampling scheme tell us about a person's consequence jump (α) and memory decay (δ)? A simulation study

Status: DRAFT for author review, 2026-12-08. Added to OSF registration 10.17605/OSF.IO/SMZTQ as RQ4 by Amendment 4 (update of the registration with justification). No Study 2 replication has been fitted. The only computation run for Study 2 is the expected-information evaluation of section 3.4, which fits no model.

## 1. Registration type and relation to Study 1
Simulation study, pre-registered in the ADEMP structure (Morris, White & Crowther, 2019; Siepe et al., 2024, doi:10.1037/met0000695).

Study 1 is the pilot of registration 10.17605/OSF.IO/SMZTQ, with Amendments 1 to 3; Amendment 4 adds Study 2 to the same registration. Its pilot is the registered result (NO-GO / pivot; Amendment 3). Amendment 3 states that no second pilot and no full grid of Study 1 will be run; that decision stands for the pilot. Study 2 is not a second pilot of Study 1 and not its grid: it asks a different question (which sampling schemes carry information about α and δ separately), includes two schemes Study 1 never ran (random signalling and event-contingent probing), has its own hypotheses and its own seeds, and cannot change any result or decision of Study 1. The reasons for opening it, and the fact that it was designed after the Study 1 results were known, are stated in Amendment 4 and repeated in section 10.

## 2. Background and aims
Model and notation as in Study 1, section 2 (regime R1). At each signal the person chooses the target transition (y = 1) with log-odds β_p + Σ_k α_p·exp(−δ_p·(t − τ_k)), the sum over earlier target occurrences with consequence mark K = 1. With one lag only α·exp(−δu) is identified; distinct lags identify α and δ (Proposition 3.1 of the companion manuscript).

Study 1 found, in the cell N = 100, T = 100, that individual α was poorly recovered (Spearman 0.355) and that the posterior of (μ_α, μ_logδ) lay on a ridge (correlation about 0.85 with one lag, 0.73 to 0.76 with lag diversity), with the location-rule convergence of the lag-diversity arm at 0.875. The exploratory diagnostic located the failure on that ridge, not in a single fixable setting. Study 1 used the non-centered parameterization throughout, so the ridge is not an artefact of centering.

The design literature for exponential-decay responses gives the reason to expect large differences between schemes: for a·exp(−bt), the locally optimal design for the parameters puts its support at t = 0 and t ≈ 1.28/b (Dette, Melas & Pepelyshev, 2006, doi:10.1007/s10463-006-0031-2), so observations close to the event and at about 1.3 decay-times carry most of the information. EMA schemes differ in where they place lags relative to these points.

Aims.
1. Compare, at a fixed number of signals per person, four schemes (fixed, random, two-lag, event-contingent) on recovery of α_p and δ_p per person and on the conditioning of the population ridge.
2. Test whether the expected Fisher information of each scheme, computed before any fit (section 3.4), predicts the ordering of recovery across schemes.
3. Report convergence of the estimator per scheme as an outcome, not as a gate.

## 3. Data-generating mechanisms (D)
### 3.1 Fixed across all conditions
Regime R1 exactly as in Study 1 (generator `R/m3_generator.R`, strict visibility, three states, one plastic target edge, marks K ∈ {0, 1}, κ(1) = 0.7). Generating values as in the Study 1 pilot: N = 100; μ_α = 1.0, τ_α = 0.25; δ·Δt = 0.5 (μ_logδ = log 0.5 with Δt = 1), τ_logδ = 0.5; ρ = 0; β = −0.5, τ_β = 0.2. No misclassification, no missing data.

### 3.2 Schemes (the single manipulated factor)
Number of signals per person matched at about 100 across schemes.
- **fixed**: signals at Δt, 2Δt, …, 100Δt (T = 100).
- **random**: 100 signals with independent exponential gaps of mean Δt (homogeneous Poisson signalling). New in Study 2.
- **twolag**: regular signals at Δt, …, T_reg·Δt plus one extra probe 2.5·Δt after each target occurrence at a regular signal (as in Study 1). T_reg = 61.
- **eventcont** (event-contingent): regular signals at Δt, …, T_reg·Δt plus one extra probe 0.2·Δt after each target occurrence at a regular signal, standing for a report shortly after the event. T_reg = 61. New in Study 2.

T_reg = 61 is the smallest regular length whose mean number of signals per person is at least 100 at the generating values, found by the generator-only calibration in `estudo2/fisher_info_schemes.py` (function `calibrate_T`; seeds 20261208 and 777 gave 61 and 60; 61 is fixed). In Study 1 the two-lag scheme used T = 70; Study 2 uses 61 so that the schemes are matched on signals, and the difference is reported.

### 3.3 Not varied
N, T, δ·Δt, τ, ρ, κ, noise and missingness. Study 2 is one cell. Nothing is claimed outside it.

### 3.4 Expected information, computed before registration (no model fitted)
`estudo2/fisher_info_schemes.py` (SHA-256 b414bfad286aee94f6a36963a53e37de35609a0d72aa0026ccff371670dcde70) evaluates the expected per-person Fisher information for (β, α, log δ) at the population-mean values, averaged over 1,500 simulated histories per scheme (seed 20261208; seed 777 agrees to the second decimal). Output (`estudo2/fisher_info_results.csv`):

| Scheme | Signals | Asymptotic SE of α | SE of log δ | Correlation α–log δ |
|---|---|---|---|---|
| fixed | 100.0 | 1.047 | 1.031 | 0.873 |
| random | 100.0 | 0.531 | 0.623 | 0.744 |
| twolag | 101.3 | 0.641 | 0.615 | 0.885 |
| eventcont | 101.1 | 0.513 | 0.503 | 0.832 |
| jitter (Study 1 only; not run in Study 2) | 100.0 | 0.915 | 0.931 | 0.850 |

These are asymptotic, per person, ignore the prior and the hierarchical pooling, and are used only to fix the direction of the hypotheses in section 7. For reference, the descriptive ordering of convergence failures in Study 1 (twolag 6% < jitter 13% < fixed 18%) follows the ordering of SE(α) in this table; that ordering was known before this computation.

## 4. Estimands (E)
Per person: α_p, log δ_p. Population: μ_α, μ_logδ, τ_α, τ_logδ, ρ; and the posterior correlation of (μ_α, μ_logδ) as a measure of the ridge.

## 5. Methods (M)
One estimator: M3, the hierarchical Bayesian model of Study 1, non-centered parameterization, same priors (Study 1, section 5, with the μ_logδ prior centred on δ·Δt guess 0.5), Stan program `stan/m3_hier_r1_rs.stan` (the `reduce_sum` form of Amendment 2), 4 chains, warmup 1000, sampling 2000, adapt_delta 0.95. No comparators (C1 to C3 answered Study 1's question and are not needed here).

Code. The schemes random and eventcont are added to the R generator and to the Python oracle, with unit tests (signal times, matching of signal counts, R–Python agreement of logits). No other line of the generator, the Stan program or the priors changes. The code is frozen under a git tag `study2-v1` and its commit hash is recorded in a dated note on this registration before any replication is fitted. A technical check on 2 replications per scheme with reduced N and T (as the Study 1 mini-pilot) is allowed only to test the pipeline; its fits are not analysed and not reported as results.

Convergence (as Study 1 after Amendment 1): a fit converges if, for μ_β, μ_α and μ_logδ, R-hat ≤ 1.01, bulk and tail ESS ≥ 400, and divergent transitions ≤ 0.5% of iterations, with no execution error. The strict rule (all seven population parameters) is reported as secondary.

## 6. Performance measures (P)
Per scheme, each with its Monte Carlo SE:
- Convergence rate (location rule; strict rule secondary).
- Individual level: Spearman correlation between true and posterior-mean α_p and log δ_p (computed per replication, then averaged); mean individual 95% interval coverage; normalized RMSE; shrinkage ratio.
- Population level: bias and 95% coverage of μ_α and μ_logδ; posterior SD of μ_logδ; posterior correlation of (μ_α, μ_logδ).
All measures are reported both conditional on converged fits and unconditionally (a non-converged fit counts as no estimate and non-coverage). The confirmatory tests of section 7 use the unconditional individual measures, so that a scheme cannot look better by failing more often.

Replications: R = 100 per scheme, independent datasets per scheme, one stream per (scheme, replication) from master seed 20261208. With R = 100 the Monte Carlo SE of a mean Spearman correlation is about 0.01 (Study 1: 0.005 to 0.010 with R = 200), small against the differences predicted in section 3.4. R is not increased after results are seen.

## 7. Hypotheses (confirmatory) and how they are tested
Each hypothesis is a directional contrast of the mean over replications of a measure between two schemes; it is supported if the 95% Monte Carlo interval of the difference (difference ± 1.96·√(MCSE₁² + MCSE₂²)) lies wholly on the predicted side of zero, refuted if it lies wholly on the other side, and inconclusive otherwise. No correction for multiplicity is applied; the four contrasts are reported together, all of them.
- **H1** (random signalling beats a fixed grid): Spearman of individual α is higher under random than under fixed.
- **H2** (event-contingent probing beats a fixed grid): Spearman of individual α is higher under eventcont than under fixed.
- **H3** (lag dispersion flattens the ridge): the posterior correlation of (μ_α, μ_logδ) is lower under random than under fixed.
- **H4** (information is not enough at T = 100): under every scheme the unconditional mean Spearman of individual α is below 0.70, the threshold of Study 1, section 7. Supported if the upper end of the 95% Monte Carlo interval is below 0.70 for all four schemes.

Exploratory, reported without a test decision: all other pairwise contrasts (including eventcont versus random and twolag versus fixed), measures for log δ, population bias and coverage, and the rank agreement across schemes between asymptotic SE(α) of section 3.4 and the observed Spearman of α.

## 8. What would change the conclusions
If H1 and H2 are refuted, the information computation does not predict finite-sample recovery under M3, and the paper says so. If H4 is refuted for some scheme, that scheme is reported as recovering individual α at T = 100, against the expectation of section 3.4. Convergence rates are reported for every scheme whatever they are; no scheme is excluded for failing to converge.

## 9. Computation, reproducibility and data
Same software as Study 1 (R 4.6.2, cmdstanr 0.9.0, CmdStan 2.40.0, renv lockfile), same execution in shards on cloud sessions. 400 fits; at the Study 1 benchmark of 12 to 23 minutes per M3 fit this is about 100 to 150 hours. Outputs, seeds and code deposited on GitHub (https://github.com/marcusvjmonteiro/ema-learning-forgetting-recovery) and OSF, with a Zenodo DOI at publication.

## 10. Disclosure: designed after Study 1
Study 2 was planned on 2026-12-08, after the Study 1 pilot was run, analysed (registered result, Amendment 3) and diagnosed (exploratory). Two things motivated it and are dated before this registration: the literature review of the project (version 1.3, 2026-12-08), which identified the comparison of sampling schemes for per-person α and δ with a binary outcome as the open question; and the expected-information computation of section 3.4. The choice of the cell (the Study 1 pilot cell) was made knowing that Study 1 failed there; it is kept on purpose, so that the two studies are comparable, and it means Study 2 is not a test in a cell chosen to make recovery easy. Deviations from this protocol are recorded in dated amendments and results of added analyses are labelled exploratory.

## 11. Authorship and use of AI
As Study 1, section 11.
