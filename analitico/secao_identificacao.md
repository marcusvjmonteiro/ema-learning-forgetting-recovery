# Draft section: Model, identification and design (Block C: C13–C16, C13g)

Status: draft 2026-12-08, written while the Study 2 shards run and before any Study 2 output is read. Every
number comes from `analitico/out/` and the scripts named beside it. Sections labelled *exploratory* are not part
of registration SMZTQ. Revised 2026-12-08 after an independent audit (`claude/p2-auditoria-bloco-c.md`).

## 1. Information calculus (verified: C16)

At a signal at time t, the M3 logit is L = β + α·s0, where the sums run over earlier occurrences with mark
K = 1 at lags D_k = t − τ_k > 0:
- s0 = Σ exp(−δD_k);
- s1 = Σ D_k exp(−δD_k).

With θ = (β, α, log δ), the gradient is g = ∂L/∂θ = (1, s0, −αδ·s1). The conditional information of the signal is p(1−p)·g gᵀ.

Occurrences are the person's own choices. Under the twolag and eventcont schemes the signal times also depend on earlier responses. The design is therefore sequential, but it depends only on the observed past. The likelihood is then the product of the Bernoulli terms, and the sum of the conditional informations is the compensator of the score.

This rests on two conditions that hold in the generator: marks are observed and κ is not in θ, and the signal times depend only on the observed past and on external randomness. The likelihood of θ is then the product of the Bernoulli terms, the score is a martingale, and Σ p(1−p)g gᵀ is its predictable quadratic variation, whose expectation is the Fisher information. Comparing schemes by the inverse of the expected information is asymptotic. At the pilot cell, the average of the per-history inverses orders the schemes the same way, with SE(α) larger by 1% to 4% (`out/c13_jensen.csv`). The Laplace approximation of §5 already uses each person's own information.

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

Assume α ≠ 0, δ > 0 and W > 0 (at least one signal with s0 > 0 and 0 < p < 1). With β known, B is non-singular if and only if Var_w(ū) > 0, that is, if the effective lag is not constant over the informative signals; (α, δ) is then locally identified at a regular point (Rothenberg, 1971, doi:10.2307/1913267). With β estimated, Var_w(ū) > 0 remains necessary but is not sufficient: local identification requires the full 3×3 information to be non-singular, which fails, for instance, if s0 is constant over the informative signals. The full matrix is non-singular for every scheme at the pilot cell (C16, T6) and in all 81 cells of §6 (`out/c13g_fullrank.csv`).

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

**Optima** (`out/c13_designs.csv`), each certified by the general equivalence theorem (Kiefer & Wolfowitz, 1960, doi:10.4153/CJM-1960-030-4) on a 30,001-point grid. The c-optima are certified by Elfving's theorem (Elfving, 1952, doi:10.1214/aoms/1177729442), solved as a linear programme:

| Criterion | Support (lag u) and weights | Per-probe SE(α) | Per-probe SE(log δ) |
|---|---|---|---|
| D (β, α, log δ) | 0⁺, 1.98, ∞ with equal weights | 5.05 | 11.80 |
| Ds (α, log δ) | 0⁺, 1.98, ∞ (≈ ⅓ each) | 5.04 | 11.84 |
| c(α) | 0⁺ (½) and no occurrence (½); **singular** | 4.13 | not estimable |
| c(log δ) | 0⁺ (0.19), 1.99 (0.49), ∞ (0.32) | 6.00 | 11.06 |

In `c13_designs.csv` the 'no occurrence' mass of c(α) sits at u ≈ 24.8 (e^{−δu} ≈ 4·10⁻⁶, equivalent to no occurrence); its SE(log δ) is numerically infinite.

How these optima relate to the classical results:
- The D-optimal interior point is ≈ 1/δ. This is the homoscedastic Box–Lucas value (Box & Lucas, 1959, doi:10.1093/biomet/46.1-2.77). At this cell p stays near 0.4 to 0.6, so the Bernoulli weights barely move it.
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

Three design rules follow at this cell. §6 states where on a wider grid each one holds:
1. Probe as close to the consequence as the protocol allows. On the Poisson base, SE(α) rises with u up to about 3Δt and then declines slightly.
2. On a fixed grid, never place the probe at a multiple of Δt. At u = 1, 2, 3 the probe collides with the lattice of lags (and, at u = Δt, with the next regular signal), and SE(α) goes back to 0.78 to 0.84 (pilot cell; §6 tests u = Δt only).
3. Combine the two levers. Poisson signalling plus a probe at 0.05Δt gives SE(α) = 0.37, against 0.51 for Study 2's eventcont and 0.53 for random.

## 5. How many signals? (C15, *exploratory*)

Two approximations at the pilot population (`out/c15_*.csv`), both ignoring uncertainty in the hyperparameters:
- (a) **Fisher SE(α)** at the population mean, without pooling.
- (b) **Laplace posterior** with known population distribution. Each simulated person contributes the information of their own history at their own parameters. The reliability is R = 1 − E[posterior var α]/τ_α², and the predicted Spearman is (6/π)·asin(√R/2).

The registered target, Spearman 0.70, corresponds to R = 0.514.

| Scheme | Predicted Spearman at ≈100 signals | Signals for Spearman 0.70 | Signals for Fisher SE(α) = τ_α |
|---|---|---|---|
| fixed | 0.37 | > 1,600 (≈ 1,960 by log-linear extrapolation) | ≈ 1,770 (extrapolated) |
| jitter | 0.39 | ≈ 1,430 | ≈ 1,370 |
| twolag | 0.45 | ≈ 1,070 | ≈ 680 |
| eventcont | 0.50 | ≈ 620 | ≈ 450 |
| random | 0.49 | ≈ 460 | ≈ 450 |
| random + probe at 0.05Δt | 0.58 | ≈ 250 | ≈ 230 |

Extrapolated values: `out/c15_extrapolated.csv`.

**Calibration against a known result.** For Study 1 arm 2 (jitter T = 100, twolag T = 70, fixed T = 100), approximation (b) predicts a mean Spearman of 0.41. The registered value was 0.355 (MCSE 0.010; Amendment 3). The approximation is optimistic by about 0.05, as expected from ignoring the hyperparameter uncertainty and the non-converged fits.

Twolag needs far more signals than its Fisher SE suggests. Our interpretation, which we did not test, is that its fixed second lag of 2.5Δt is well placed only for persons near the mean δ, and log δ_p varies with SD 0.5.

**Prediction for Study 2, recorded before its results are read.** At ≈100 signals, approximation (b) predicts mean Spearman of individual α of:
- 0.37 for fixed;
- 0.49 for random;
- 0.45 for twolag;
- 0.50 for eventcont.

Applying the Study 1 offset gives roughly 0.32, 0.44, 0.40 and 0.45. On this basis H1 and H2 are expected to be supported (random and eventcont above fixed by about 0.12, against MCSEs near 0.01). H4 is expected to be supported for every scheme. Eventcont versus random is expected to be a near tie.

This prediction is exploratory. It is dated by the commit that adds this file, it does not alter the registered hypotheses, and it will be reported whether or not the results agree.

**Addendum (2026-12-08, after an independent audit; still before any Study 2 output is read).** Three caveats, none of which changes the prediction above. (1) The 0.05 offset comes from a single calibration (Study 1 arm 2: fixed, jitter, twolag) and is applied additively to random and eventcont, which Study 1 did not include. (2) H1 and H2 are decided on the unconditional Spearman, in which a non-converged fit counts as 0, while approximation (b) assumes every fit converges; a difference in convergence between schemes is the most likely way for the prediction to fail. (3) The prediction says nothing about H3. The commit dates are declared by the author; the public timestamp is the creation of the branch `bloco-c-analitico` on GitHub at commit fef4d0a, 2026-12-08T23:28:52Z (GitHub repository activity log), which contains the prediction text unchanged since commit c55ac7f.

## 6. Region of validity (C13g, *exploratory*)

Sections 3–5 describe one cell. To find out which conclusions transport, they were recomputed on a grid of 81
cells: δΔt ∈ {0.25, 0.5, 1}, κ ∈ {0.4, 0.7, 1}, β ∈ {−1.5, −0.5, 0.5} and α ∈ {0.5, 1, 1.5}. The pilot cell is
one of them. The claims, and the criteria for holding, failing and being inconclusive in a cell, were fixed and
committed before computing (`C13g_especificacao_grade.md`, commit dd73abe). Scheme comparisons use 1,000
histories per scheme at matched signals and a bootstrap of 200 for the intervals.

Two numerical changes to the design computation were made after the first run, in sequence, and are recorded
in the specification (D1, dated, revised after the audit). The interior support was limited to δu < 9.2, and
probe lags so far out that e^{−δu} < 10⁻⁴ were pooled with "no occurrence". Without them G3 holds in 27 of 81
cells: the designs at δΔt = 0.5 keep a spurious far point and those at δΔt = 1 fail certification. With them it
holds in all 81, and with a pooling threshold of 7 as well (at 12, 78 of 81 for Ds, through a point of zero
weight; `out/c13g_d1_replay.csv`). G3 is therefore general only under the corrected computation. The
pre-specified rule is that a claim is called general only if it holds in all 81 cells; otherwise it is stated
by factor levels.

| Claim | Hold | Fail | Inconclusive |
|---|---|---|---|
| G1 closed forms of Prop. 2 equal the exact block | 81 | 0 | 0 |
| G2a random beats fixed on SE(α) | 81 | 0 | 0 |
| G2b eventcont beats fixed | 72 | 8 | 1 |
| G2c twolag beats fixed | 65 | 16 | 0 |
| G3 D- and Ds-optimal interior lag within [0.8, 1.25]/δ | 81 | 0 | 0 |
| G4 c(α) optimum singular on {0⁺, no occurrence} | 81 | 0 | 0 |
| G5 some scheme exceeds the single-occurrence reference (D-eff > 1) | 69 | 12 | 0 |
| G6a on a Poisson base, the shortest probe lag is best | 66 | 0 | 15 |
| G6b on a fixed grid, a probe at u = Δt is penalised | 78 | 1 | 2 |
| G7 Poisson + probe at 0.05Δt is the best schedule for α | 58 | 16 | 7 |

Every claim holds at the pilot cell (`out/c13g_claims.csv`, `out/c13g_cells.csv`).

**General over the grid.** Three substantive results hold in all 81 cells (G1, which also holds everywhere, is a
numerical check of an algebraic identity rather than a finding):
- Poisson signalling beats a fixed grid for α (G2a).
- The D/Ds interior support at ≈ 1/δ (G3), under the corrected design computation (D1). This holds even in cells where p is far from 0.5, so the
  Box–Lucas value is not an artefact of the pilot cell's moderate p.
- The singularity of the c(α) optimum (G4).

These are the conclusions the paper can state without qualification, within the grid.

**Conditional: the probe rules (G2b, G2c, G6, G7).** Stated by factor levels:
- At δΔt = 1, all four hold or are inconclusive in all 27 cells, with no failures.
- At δΔt = 0.5, failures occur only in the combinations κ = 0.7 with α = 1.5, and κ = 1 with α ≥ 1 (post hoc summary:
  κα ≥ 1). G2b fails in
  1 of the 27 cells, G2c and G7 in 4.
- At δΔt = 0.25, they fail broadly. G2b fails in 7 of 27 cells, G2c in 12 and G7 in 12; G6b in 1. Failures
  occur only in the combinations κ = 0.4 with α = 1.5, and κ ≥ 0.7 with α ≥ 1 (post hoc summary: κα ≥ 0.6).

As a post hoc summary of these statements (specification D2), all 41 strict failures of G2b, G2c, G6b and G7
occur where load = ακ/(δΔt) ≥ 2. In the 54 cells with load < 2, none of these four claims fails.

The converse does not hold. Of the 27 cells with load ≥ 2, G2b still holds in 18, G2c in 11 and G7 in 8. Load
< 2 is therefore a sufficient region on this grid, not a boundary. The grid does not locate the threshold: the
largest load below 2 is 1.6 and cells at exactly 2 already fail, so any cut in (1.6, 2] separates the cells
equally. The index also ignores β, although the ceiling depends on it. The pilot cell has load 1.4. Figure
`out/fig_c13g_carga.png` plots, per cell, the ratios of SE(α) at ≈100 signals against load.

**Out-of-grid check of the load summary (C13h).** Because the summary was read off the same 81 cells, we tested
it on 16 new cells drawn at random from the grid's parameter box. Each cell had load in [1, 3], with 8 cells below
2 and 8 at or above 2. Cells, seeds and the decision rule were fixed and committed before computing
(`C13h_especificacao_validacao_carga.md`). The prediction was zero strict failures of G2b, G2c, G6b and G7 at
load < 2. It was not refuted: none of the 8 low-load cells failed, including three in (1.6, 2]. Of the 8 cells
with load ≥ 2, four fail G2b, G2c and G7 together. All four have β ≥ −0.13, while the four that hold have
β ≤ −0.22. This is consistent with the ceiling mechanism below and confirms that the index omits β
(`out/c13h/`, `c13h_summary.py`).

**Mechanism: a Bernoulli ceiling that removes exposure.** With slow forgetting and a large α, memory
accumulates across occurrences. At a signal shortly after an event, p approaches 1 and p(1−p) approaches 0, so
a probe placed there carries almost no information. This is exactly where event-contingent probes put their
mass.

Proposition 2 separates the two levers. In every cell where G2b fails:
- eventcont has *less* exposure than fixed: W ratio from 0.20 to 0.79, median 0.42;
- it still has *more* lag dispersion: CV ratio from 1.06 to 2.10.

In the holding cells, the median W ratio is 3.8. The failure is a collapse of W, not of CV. One example is the
cell (β = 0.5, α = 1.5, δΔt = 0.25, κ = 0.7): mean p is 0.96 under fixed and 0.99 under eventcont, and W is 8.7
against 1.8 (`out/c13g_ceiling.csv`, `out/c13g/cell_17.json`).

The diagnosis is not a classifier. Some holding cells also have a W ratio below 1, down to 0.13, because
dispersion compensates there. Neither mean p under fixed nor load alone separates holding from failing cells
exactly.

**G5 fails in two distinct regimes.**
- The first is low load: 9 cells with load ≤ 0.7, all with β ≤ −0.5 and mostly δΔt = 1. Our interpretation,
  which we did not test, is this: with fast forgetting and few occurrences, memories rarely overlap. Schemes
  then gain little from seeing several lags at once, and the single-occurrence reference becomes a near bound.
  The best D-efficiencies there are 0.52 to 0.98.
- The second is the ceiling region: 3 cells with load ≥ 4.2, with best D-efficiencies of 0.45 to 0.79.

On this grid, G5 fails only at the extremes of load: at load ≤ 0.7 with β ≤ −0.5, or at load ≥ 4.2. In the 51
cells with 0.7 < load < 4.2 it holds everywhere; outside that range it holds in some cells too. "The classical
reference is not an upper bound" is therefore not a property of the M3 in general (post hoc summary, using the
load index of D2).

**Budgets (G8, descriptive; Laplace approximation (b)).** The Study 1 calibration offset (≈ 0.05) is not
transported to other cells, so these budgets are optimistic by an unknown amount away from the pilot cell.

Among the 54 cells with load < 2:
- Poisson + probe at 0.05Δt reaches predicted Spearman 0.70 within 1,600 signals in all 54, median ≈ 290.
- Random reaches it in 46, eventcont in 47 and fixed in 13.
- In the 21 cells of the whole grid where both reach it, fixed needs 3.8 times the signals of Poisson + probe
  (range 1.2 to 11.5).

In 4 cells (load 3.0 to 6.0) no schedule reaches 0.70 within 1,600 signals. The full ordering of schemes varies
across cells: 22 distinct orderings in 81 cells (24 when schemes that do not reach 0.70 within 1,600 signals
are treated as tied, because the tied count also separates cells by which schemes reach 0.70). The paper reports it per cell rather than as a single ranking.

**Design rules, restated conditionally.**
1. Prefer Poisson to a fixed grid. This holds over the whole grid.
2. Where the target behaviour is not near ceiling after consequences, add a probe as close to the consequence
   as the protocol allows, and on a fixed grid keep it off u = Δt (tested over the grid;
   at the pilot cell 2Δt and 3Δt are also penalised). A post hoc summary of this grid suggests
   load ακ/δΔt below about 2 (not located more precisely than (1.6, 2]; it held in 8 new cells drawn outside the grid points, C13h). A
   pilot showing post-consequence choice rates well below 1 is a plausible proxy that we did not test. Where it is near ceiling, a
   post-event probe buys little. Signals should then be spread in time (Poisson) rather than locked to events.
3. Rule 2 depends on α, κ and δ, which are unknown before the study. A design choice therefore requires a prior
   range for them, from earlier data or a pilot. The rule cannot be applied unconditionally.

**Study 2.** The Study 2 cell is the pilot cell, which lies inside the region where every claim holds. Its
registered hypotheses are therefore not affected by C13g. C13g limits how far the Study 2 result can be
generalised. It does not change what Study 2 tests.

## 7. Limits of the analytic argument

- All quantities are asymptotic and per person. They are evaluated on a grid of 81 cells, with no saturation,
  no misclassification and no missing data. The grid is a factorial over four parameters. It is not a sample
  from any population of studies, so counts of cells are descriptive.
- The Laplace prediction treats the population distribution as known. It ignores non-convergence and the
  non-normality of the posterior at T = 100. It was calibrated only at the pilot cell.
- The load index and the ceiling decomposition were found after the grid results were seen. Only the sufficiency
  of load < 2 was then tested, on 16 new cells (C13h); the threshold, the role of β and the decomposition were not.
- The efficiencies compare information per signal, not participant burden. An event-contingent probe may cost
  more, or be less feasible, than a scheduled one.
- Nothing here is a finite-sample result. Study 2 is the test of whether the ordering predicted by the
  information survives Bayesian estimation under M3, at one cell.

Figures:
- `out/fig_identificacao.png`.
  - Panel (a): predicted Spearman against signals per person.
  - Panel (b): the schemes on the plane of the two levers (W, CV), with iso-SE(α) curves from Proposition 2.
- `out/fig_c13g_carga.png`: SE(α) ratios over the 81 cells against the post hoc load index.
