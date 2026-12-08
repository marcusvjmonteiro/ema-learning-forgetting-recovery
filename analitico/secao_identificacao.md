# Draft section: Model, identification and design (Block C: C13–C16)

Status: draft 2026-12-08, written while the Study 2 shards run and before any Study 2 output is read. Every
number comes from `analitico/out/` and the scripts named beside it. Sections labelled *exploratory* are not part
of registration SMZTQ. DOIs marked [check] are still to be confirmed before submission.

## 1. Information calculus (verified: C16)

At a signal at time t, the M3 logit is L = β + α·s0, where the sums run over earlier occurrences with mark
K = 1 at lags D_k = t − τ_k > 0:
- s0 = Σ exp(−δD_k);
- s1 = Σ D_k exp(−δD_k).

With θ = (β, α, log δ), the gradient is g = ∂L/∂θ = (1, s0, −αδ·s1). The conditional information of the signal is p(1−p)·g gᵀ.

Occurrences are the person's own choices. Under the twolag and eventcont schemes the signal times also depend on earlier responses. The design is therefore sequential, but it depends only on the observed past. The likelihood is then the product of the Bernoulli terms, and the sum of the conditional informations is the compensator of the score.

The analytic expressions were checked against the frozen oracle, with tolerances fixed and committed before computation (`C16_tolerancias.md`, commit 36caf22). All seven checks pass (`out/c16_report.csv`):

| Check | Largest error found |
|---|---|
| Gradient vs finite differences | ≤ 9·10⁻¹¹ |
| Logit vs generator | ≤ 2·10⁻¹⁵ |
| Score vs numerical gradient | ≤ 2·10⁻⁹ |
| Observed information vs numerical Hessian | ≤ 3·10⁻⁷ |

The information equality was also checked by Monte Carlo, with 4,000 histories per scheme: |z| ≤ 1.5 for all 30 elements.

The registered expected-information table (preregistration §3.4) is reproduced to within 0.5% for every scheme.

## 2. Identification

**Proposition 1 (single lag; exact non-identification).** Suppose every occurrence that a signal sees lies at the same lag u. Then L = β + n·α e^{−δu}, where n is the count of visible occurrences. The likelihood depends on (α, δ) only through α e^{−δu}, so every pair on the curve α e^{−δu} = c gives the same distribution of the data.

The rank deficiency of the information shows this directly. On every signal, g_logδ = −δu·α·g_α, so the (α, log δ) block has rank 1. Numerically, det/(product of diagonal) ≤ 3·10⁻¹⁵ (C16, T7).

This is the *paired* design of Study 1, arm 1. The fixed grid is **not** a single-lag design: occurrences accumulate at lags Δt, 2Δt, …, so its effective lags vary (CV = 0.31, table below).

**Proposition 2 (lag dispersion; local identification and the ridge).** For a signal with s0 > 0, define:
- the effective lag ū = s1/s0;
- the weight w = p(1−p)·s0².

Summed over signals, the (α, log δ) block of the information is

  B = Σ w · [[1, −αδ ū], [−αδ ū, (αδ)² ū²]], so that det B = (αδ)² W² Var_w(ū), with W = Σ w.

B is therefore non-singular, and (α, δ) locally identified (Rothenberg, 1971, doi:10.2307/1913267 [check]), if and only if the effective lag is not constant over the informative signals.

With β known, the asymptotic quantities have closed forms. Let m = E_w(ū) and CV = SD_w(ū)/m. Then:

  cor(α̂, log δ̂) = 1/√(1 + CV²),  SE(α)² = (1 + 1/CV²)/W,  SE(log δ)² = 1/((αδ)² W m² CV²).

These forms match the exact block to the fourth decimal for every scheme (`out/c13_effective_lags.csv`). The precision of α has two separate levers:
- **exposure W**: how much signal mass sits close to consequences;
- **dispersion CV**: how varied the effective lags are.

The ridge correlation depends on dispersion alone.

## 3. Lags induced by each scheme (pilot cell, ≈100 signals)

| Scheme | W | mean ū | CV(ū) | block cor | SE(α), β estimated | SE(log δ) | cor, β estimated |
|---|---|---|---|---|---|---|---|
| fixed | 10.5 | 2.24 | 0.31 | 0.955 | 1.048 | 1.031 | 0.874 |
| jitter | 11.1 | 2.16 | 0.35 | 0.944 | 0.916 | 0.934 | 0.849 |
| random | 17.1 | 1.72 | 0.52 | 0.888 | 0.527 | 0.619 | 0.742 |
| twolag | 37.5 | 2.18 | 0.26 | 0.967 | 0.639 | 0.613 | 0.884 |
| eventcont | 39.5 | 2.03 | 0.33 | 0.950 | 0.513 | 0.504 | 0.830 |

Poisson signalling wins on dispersion. The schemes with a probe after each occurrence win on exposure: their extra probe sits close to the event, so s0 is large.

Twolag buys exposure and loses dispersion. Its fixed second lag (2.5Δt) lies near the mean effective lag, so it has the lowest CV of all schemes. This is why it trails eventcont despite almost equal W.

Estimating β absorbs part of the ridge: the full 3×3 correlations are 0.74 to 0.88, against block values of 0.89 to 0.97. The ordering across schemes is unchanged.

## 4. Reference designs (C13 iv)

**Design space.** Approximate designs over *event-locked* probes. Each probe sees exactly one mark-1 occurrence at lag u ∈ (0, 30], or none (u = ∞, which informs β only).

**Optima** (`out/c13_designs.csv`), each certified by the general equivalence theorem (Kiefer & Wolfowitz, 1960, doi:10.4153/CJM-1960-030-4 [check]) on a 30,001-point grid. The c-optima are certified by Elfving's theorem (Elfving, 1952, doi:10.1214/aoms/1177729442 [check]), solved as a linear programme:

| Criterion | Support (lag u) and weights | Per-probe SE(α) | Per-probe SE(log δ) |
|---|---|---|---|
| D (β, α, log δ) | 0⁺, 1.98, ∞ with equal weights | 5.05 | 11.80 |
| Ds (α, log δ) | 0⁺, 1.98, ∞ (≈ ⅓ each) | 5.04 | 11.84 |
| c(α) | 0⁺ (½) and no occurrence (½); **singular** | 4.13 | not estimable |
| c(log δ) | 0⁺ (0.19), 1.99 (0.49), ∞ (0.32) | 6.00 | 11.06 |

How these optima relate to the classical results:
- The D-optimal interior point is ≈ 1/δ. This is the homoscedastic Box–Lucas value (Box & Lucas, 1959, doi:10.1093/biomet/46.1-2.77 [check]). At this cell p stays near 0.4 to 0.6, so the Bernoulli weights barely move it.
- The c(log δ) interior point is also ≈ 1/δ (1.99Δt). It is *not* the homoscedastic c-optimal 1.28/δ (= 2.56Δt), which confirms the literature correction recorded in the roadmap: the benchmark has to come from the M3's own FIM.
- The c(α) optimum is singular. Immediately after an occurrence the logit is β + α, whatever δ is. α can therefore be learned from probes at lag 0⁺ plus probes with no occurrence, and δ never enters.

**Efficiencies of the actual schemes per signal** (`out/c13_efficiency.csv`):

| Scheme | D | Ds | c(α) | c(log δ) |
|---|---|---|---|---|
| fixed | 1.08 | 1.13 | 0.16 | 1.15 |
| jitter | 1.20 | 1.31 | 0.20 | 1.41 |
| random | 1.89 | 2.69 | 0.61 | 3.17 |
| twolag | 1.99 | 3.17 | 0.41 | 3.21 |
| eventcont | 2.30 | 4.05 | 0.64 | 4.75 |

Efficiencies above 1 are not an error. They show that the classical single-occurrence reference is not an upper bound for the M3. With occurrences accumulating, a signal can see s0 > 1 and several lags at once, which no event-locked probe can. Only for α alone does the reference dominate every scheme, by a factor of 1.6 (eventcont) to 6.4 (fixed).

The useful benchmark is therefore the best member of a class of schedules a researcher can run. That class is a base schedule plus one probe at lag u after each occurrence at a regular signal, matched at ≈100 signals (`out/c13b_probe_lag.csv`, *exploratory*):

| Base \ probe lag u | none | 0.05 | 0.2 | 0.5 | 1.0 | 1.5 | 2.0 | 2.5 | 3.0 |
|---|---|---|---|---|---|---|---|---|---|
| fixed grid: SE(α) | 1.05 | 0.48 | 0.51 | 0.56 | 0.78 | 0.61 | 0.82 | 0.64 | 0.84 |
| Poisson: SE(α) | 0.53 | 0.37 | 0.39 | 0.41 | 0.44 | 0.46 | 0.47 | 0.47 | 0.48 |

Three design rules follow, all at this cell:
1. Probe as close to the consequence as the protocol allows. On the Poisson base, SE(α) rises steadily with u up to 3Δt and then levels off.
2. On a fixed grid, never place the probe at a multiple of Δt. At u = 1, 2, 3 the probe collides with the lattice of lags (and, at u = Δt, with the next regular signal), and SE(α) goes back to 0.78 to 0.84.
3. Combine the two levers. Poisson signalling plus a probe at 0.05Δt gives SE(α) = 0.37, against 0.51 for Study 2's eventcont and 0.53 for random.

## 5. How many signals? (C15, *exploratory*)

Two approximations at the pilot population (`out/c15_*.csv`), both ignoring uncertainty in the hyperparameters:
- (a) **Fisher SE(α)** at the population mean, without pooling.
- (b) **Laplace posterior** with known population distribution. Each simulated person contributes the information of their own history at their own parameters. The reliability is R = 1 − E[posterior var α]/τ_α², and the predicted Spearman is (6/π)·asin(√R/2).

The registered target, Spearman 0.70, corresponds to R = 0.514.

| Scheme | Predicted Spearman at ≈100 signals | Signals for Spearman 0.70 | Signals for Fisher SE(α) = τ_α |
|---|---|---|---|
| fixed | 0.37 | > 1,600 (≈ 1,900 by extrapolation) | ≈ 1,770 |
| jitter | 0.39 | ≈ 1,430 | ≈ 1,370 |
| twolag | 0.45 | ≈ 1,070 | ≈ 680 |
| eventcont | 0.50 | ≈ 620 | ≈ 450 |
| random | 0.49 | ≈ 460 | ≈ 450 |
| random + probe at 0.05Δt | 0.58 | ≈ 250 | ≈ 230 |

**Calibration against a known result.** For Study 1 arm 2 (jitter T = 100, twolag T = 70, fixed T = 100), approximation (b) predicts a mean Spearman of 0.41. The registered value was 0.355 (MCSE 0.010; Amendment 3). The approximation is optimistic by about 0.05, as expected from ignoring the hyperparameter uncertainty and the non-converged fits.

Twolag needs far more signals than its Fisher SE suggests. Its fixed second lag of 2.5Δt is well placed only for persons near the mean δ, and log δ_p varies with SD 0.5.

**Prediction for Study 2, recorded before its results are read.** At ≈100 signals, approximation (b) predicts mean Spearman of individual α of:
- 0.37 for fixed;
- 0.49 for random;
- 0.45 for twolag;
- 0.50 for eventcont.

Applying the Study 1 offset gives roughly 0.32, 0.44, 0.40 and 0.45. On this basis H1 and H2 are expected to be supported (random and eventcont above fixed by about 0.12, against MCSEs near 0.01). H4 is expected to be supported for every scheme. Eventcont versus random is expected to be a near tie.

This prediction is exploratory. It is dated by the commit that adds this file, it does not alter the registered hypotheses, and it will be reported whether or not the results agree.

## 6. Limits of the analytic argument

- All quantities are asymptotic and per person. They are evaluated at one cell: β = −0.5, α = 1, δΔt = 0.5, κ = 0.7, no saturation, no misclassification, no missing data.
- The Laplace prediction treats the population distribution as known. It ignores non-convergence and the non-normality of the posterior at T = 100.
- The efficiencies compare information per signal, not participant burden. An event-contingent probe may cost more, or be less feasible, than a scheduled one.
- Nothing here is a finite-sample result. Study 2 is the test of whether the ordering predicted by the information survives Bayesian estimation under M3.

Figure: `out/fig_identificacao.png`.
- Panel (a): predicted Spearman against signals per person.
- Panel (b): the schemes on the plane of the two levers (W, CV), with iso-SE(α) curves from Proposition 2.
