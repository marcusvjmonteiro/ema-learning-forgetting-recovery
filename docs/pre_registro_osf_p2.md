# Pre-registration: parameter recovery of memory decay (δ) and consequence jump (α) in a marked-intensity model of state transitions under EMA designs

Status: DRAFT for author review. Registered before any pilot or grid simulation is run (see section 12 for what was run during code development).

## 1. Title and registration type
Simulation study, pre-registered following the ADEMP structure (Morris, White & Crowther, 2019) and the template of Siepe et al. (2024, Psychological Methods, doi:10.1037/met0000695).

## 2. Background and aims
Model M3 describes transitions between states with a latent, exponentially decaying memory per transition edge: the intensity of choosing j from state i is q_ij(C_t)·exp(H_ij(t−)); H decays at rate δ and jumps by α(K) at each occurrence of the edge with consequence mark K. In the discrete visit-by-visit form with a non-plastic reference alternative, the log-odds of choosing j at time t is β + Σ_m α(K_m)·exp(−δ(t−τ_m)) (Proposition 3.1 of the companion conceptual manuscript, Proposta 1, cited as preprint or manuscript under review). A single lag identifies only α·exp(−δu); two distinct lags identify δ and α.

Aims.
1. Determine under which ecological-momentary-assessment (EMA) designs δ and α are recoverable (i) in the population (means and between-person variances) and (ii) per person.
2. Show when a one-lag model cannot separate δ from α and what the design needs to separate them.
3. Translate the results into a design-recommendation table (minimum T, diversity of lags, minimum number of recorded consequences, tolerance to noise and missing data) by δ·Δt.

The conceptual propositions belong to the companion manuscript and are not claimed as contributions of this study; the contributions are the simulation evidence, the design recommendations and the code.

## 3. Data-generating mechanisms (D)
Main regime R1: discrete, visit by visit. At each signal the person is in state i and chooses j (Bernoulli, y = 1) with logit L = β_p + H_p, where H_p is the sum of α_p·exp(−δ_p·Δ) over earlier occurrences of the target edge with mark K = 1, visible only if strictly earlier than the signal (strict-visibility convention). Three states, one plastic target edge, one non-plastic reference alternative; marks K ∈ {0, 1}, κ(1) = 0.7 unless stated. Extension R2 (continuous process observed only at signals, aliasing): a small number of stress-test cells, dropped if cost is prohibitive. The recommendation is stated to hold for R1.

Person-level parameters: α_p ~ N(μ_α, τ_α²); log δ_p ~ N(μ_logδ, τ_logδ²); correlation ρ; β_p ~ N(β, τ_β²). μ_logδ is set from δ·Δt (ratio of decay rate to signal spacing).

Sampling schemes (arms):
- fixed: regular grid of signals with spacing Δt. NOT a single-lag design: each choice has earlier occurrences at Δt, 2Δt, 3Δt, ….
- jitter: spacing perturbed by ±50%.
- twolag: an extra probe at τ + u₂ after occurrences at regular probes (default u₂ = 2.5·Δt).
- paired: blocks of two signals separated by u; blocks separated by a gap of 8·Δt/(δ·Δt), so carryover between blocks is negligible. This is the single-lag design of the pilot.

Grid factors (stage A, 432 cells): N ∈ {20, 50, 100}; T ∈ {35, 70, 140, 280}; δ·Δt ∈ {0.1, 0.5, 1, 2}; scheme ∈ {fixed, jitter, twolag}; expected target occurrences per person ∈ {10, 30, 100}. Stage B (nuisance factors, one at a time, in 3 anchor cells): state misclassification ε ∈ {0, 0.05, 0.15}; mark swap ∈ {0, 0.10}; τ_logδ ∈ {0.25, 0.5, 1.0}; τ_α ∈ {0.25, 0.5}; ρ ∈ {0, 0.5}; MCAR 0/20/40%; one MNAR scenario. Stage C (misspecification, 3 anchor cells): two-timescale decay fitted with one δ; omitted repetition/habit; ignored latent context. The three anchors (easy, borderline, hard) are chosen after the pilot and the choice rule is written into the analysis log before the grid starts. Levels are a starting point; they will be reconciled with published EMA design ranges (Wrzus & Neubauer, 2023; Jones et al., 2018/2019), not yet read in full.

## 4. Estimands (E)
Per person: δ_p (and half-life ln2/δ_p), α_p, Δ_p(u) = α_p·exp(−δ_p·u). Population: μ_α, μ_logδ, τ_α, τ_logδ, ρ(α, log δ). For the one-lag comparator: E[Δ_p(u₁)], which a one-lag model can recover.

## 5. Methods (M)
Main estimator: hierarchical Bayesian model in Stan (cmdstanr), exact likelihood conditional on the labelled history (no latent-path filter in R1), non-centered parameterization; recursion H_m = (H_{m−1} + α·zprev_m)·exp(−δ·dt_m). Priors (default for the pilot): μ_β, μ_α ~ N(0, 1.5²); μ_logδ ~ N(log(δ·Δt guess / Δt), 1.5²); τ_β, τ_α ~ half-N(0, 0.5²); τ_logδ ~ half-N(0, 1²); ρ ~ N(0, 0.5²) truncated to (−1, 1). A prior-sensitivity analysis in one anchor cell uses tighter and wider priors.

Comparators: C1 one-lag multilevel logit (recovers Δ(u₁)); C2 multilevel logistic AR(1) of the outcome with the lagged consequence as covariate (what a DSEM/mlVAR reader would fit; produces neither δ nor α); C3 distributed-lag logit with L = 1, 2, 3 free lags.

Convergence and failure (fixed now): a replication fails if any of R-hat > 1.01; bulk or tail ESS < 400; divergent transitions > 0.5% of iterations; or an execution error. Performance is reported (a) conditional on converged replications and (b) unconditionally (failure counts as non-coverage and no estimate). No replication is dropped silently; a cell with failure rate > 10% is labelled "not analysable for that method".

## 6. Performance measures (P)
Per estimand and cell: bias, relative bias (where |truth| ≥ 0.3), empirical SE, RMSE, 95% interval coverage, mean interval length, convergence rate; individual level: Spearman correlation, normalized RMSE, shrinkage ratio. Every measure with its Monte Carlo SE (bias: SD(θ̂)/√R; coverage: √(p(1−p)/R)).

Replications: R = 200 in the pilot (raised to 500 for any criterion whose MCSE crosses its threshold), R = 500 in the grid, R = 2,000 in the three anchors.

## 7. Definition of "recoverable" (fixed before the pilot)
- Population: |bias of log δ| ≤ 0.10; relative bias of μ_α ≤ 10% when |μ_α| ≥ 0.3; coverage of the 95% interval in [0.90, 0.98] in the pilot and [0.93, 0.97] in the grid; convergence ≥ 95%.
- Between-person variances (τ, ρ): relative bias ≤ 20%; coverage in [0.90, 0.98].
- Individual: Spearman (truth, estimate) ≥ 0.70 for α and log δ; mean individual coverage in [0.90, 0.98]; shrinkage ratio reported.
- "Recoverable per person" = population and individual criteria both met; "recoverable only in the population" = population criteria only. A criterion is met only if the Monte Carlo interval lies on the good side of the threshold.

## 8. Pilot and go/no-go
Pilot: N = 100, T = 100, frequent consequences (at least 30 recorded target occurrences per person on average; if the generator cannot reach this with T = 100, T is raised and the change is recorded), low noise, R = 200. Two arms matched on number of signals per person (not on T; the paired design spans more calendar time, which is reported): arm 1 = paired (single lag); arm 2 = lag diversity (fixed, jitter, twolag). Each arm fitted with M3, C1, C2 and C3.

Go-complete (arm 2): (1) |bias log δ| ≤ 0.10 and relative bias of μ_α ≤ 10%; (2) coverage of μ_α and μ_logδ in [0.90, 0.98]; (3) convergence ≥ 95%; (4) individual Spearman ≥ 0.70 for α and log δ with mean individual coverage in [0.90, 0.98]; (5) hook, by contrast between arms: (a) ratio of the posterior SD of μ_logδ in arm 1 to that in arm 2 (same N, number of signals, prior) ≥ 2 in at least 90% of replications; (b) posterior correlation of μ_α and μ_logδ in arm 1 ≥ 0.5; (c) C1 recovers Δ(u₁) with relative bias ≤ 10%.
Go-population: criteria 1–3 and 5 met, 4 not met.
No-go / pivot: population not recovered in arm 2, or criterion 5 fails (if the one-lag arm also recovers δ, the hook does not exist and the paper is reframed). In that case the fallback is a non-identification and necessary-conditions paper.
Thresholds are not edited after the pilot is run. The factor 2 in 5(a) is a proposal made after development tests (section 12) and is not validated for the two-lag arm.

## 9. Computation, reproducibility and data
R 4.6.2, cmdstanr 0.9.0, CmdStan 2.40.0, renv lockfile; Python oracle (numpy) for the generator. One master seed; one independent stream per (cell, replication); seeds stored in the output. Single script `run_all` with pilot and full modes, per-cell checkpointing, idempotent reruns, tidy output (cell, replication, seed, method, regime, factors, estimand, level, truth, estimate, SE, interval, convergence diagnostics, runtime). Code, design grid and results will be deposited on OSF and GitHub with a Zenodo DOI. Estimated cost (before any benchmark): about 240,000 fits for the full grid; fit time not yet measured.

## 10. Deviations
Any change after registration (levels, thresholds, estimators, additional scenarios) is logged with date and reason in a dated amendment, and results from added analyses are labelled exploratory.

## 11. Authorship and use of AI
Study planned and conducted by the registering author. A language model (Claude, Anthropic) assisted with planning documents, code writing and code testing; all code and every proof are checked by the author. Co-authorship of an external researcher is open and, if it happens, will be recorded here with the date of entry.

## 12. Development tests run before registration (disclosure)
Code was developed and verified before this registration. No pilot or grid simulation has been run. Verification runs: unit tests of the generator in Python and R (identities of Proposition 3.1, reproducibility, agreement between R and Python); check that the Stan log-likelihood equals the closed-form sum; one single-replication fit for each of three parameter settings (jitter, δ·Δt = 0.3 and 0.6; twolag, δ·Δt = 0.15) with N = 60, T = 150; one single-replication comparison of paired versus fixed designs (N = 60, T = 100) showing posterior SD ratio of μ_logδ over its prior SD of 0.40 (paired) and 0.06 (fixed), correlation of μ_α and μ_logδ of 0.84 and 0.86; one recovery check of C2 on data simulated from C2 itself. These runs checked the code and informed the redefinition of criterion 5 (section 8); they are not performance results and are not used to set any threshold except the proposal for 5(a).

## 13. Known limitations stated in advance
- Recommendation is for R1; the proof of Theorem 3(d) of the companion manuscript with δ > 0 is only for continuous-time state paths.
- The ridge of α and δ is flat only where carryover from old occurrences is negligible; near δ = 0 it is truncated.
- Noise and missing marks (stage B) require marginalization over latent marks; this extension is the riskiest part and may be restricted to anchor cells or replaced by a Laplace approximation (TMB).
- The novelty claim is limited to: joint recoverability of δ and α in transition-intensity models with consequence marks under EMA designs, and the resulting design rule. Closely related work (e.g., state-space models of learning and forgetting rates, parameter recovery in reinforcement learning) is acknowledged and its full-text review is pending.
