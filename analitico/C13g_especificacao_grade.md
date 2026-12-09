# C13g: extension of the analytic results (C13, C15) to a region of the parameter space
# Specification written and committed BEFORE any computation on the grid

Date: 2026-12-08. Status: exploratory, not part of registration SMZTQ. Purpose: to state over which region of
the M3 parameter space the analytic claims of `secao_identificacao.md` (derived at the pilot cell only) hold,
before any Study 2 result is read. Nothing here reads Study 2 output. The grid, the claims and the criteria
below are fixed by this commit; any later change is dated, justified here and reported as a deviation. Cells
where a claim fails are reported, not dropped, and the paper's statements are restricted to where they hold.

## 1. Grid (81 cells, full factorial)
| Factor | Levels | Rationale |
|---|---|---|
| δΔt (decay per sampling interval) | 0.25, 0.5, 1.0 | slow, pilot, fast forgetting relative to the signal spacing |
| κ (P(mark K = 1 given occurrence)) | 0.4, 0.7, 1.0 | sparse to deterministic consequences |
| β (baseline log-odds) | −1.5, −0.5, 0.5 | base rates of the target choice ≈ 0.18, 0.38, 0.62 |
| α (consequence jump) | 0.5, 1.0, 1.5 | weak, pilot, strong reinforcement |

Fixed: Δt = 1; no saturation, misclassification or missing data (regime R1); twolag probe at 2.5Δt and
eventcont probe at 0.2Δt (schemes are defined in units of Δt, as a researcher would set them); between-person
SDs as registered (τ_β = 0.2, τ_α = 0.25, τ_logδ = 0.5, ρ = 0) for the Laplace part. Not covered: α < 0
(punishment), saturation, other τ (the Fisher-only budget scales as 1/τ_α²; stated, not computed).

Signal matching in every cell follows the registered rule: fixed, jitter and random use 100 signals; for
schemes with an extra probe T_reg is the smallest regular length whose mean number of signals per person is
≥ 100 (binary search on 400 generator-only histories per step).

## 2. Computations per cell
- (A) Expected information at the cell values for fixed, jitter, random, twolag, eventcont: 1,000 histories per
  scheme; 95% intervals for SE(α), SE(log δ) and cor by nonparametric bootstrap over histories (200 resamples).
- (B) Probe-lag class: base fixed or Poisson, one probe at u ∈ {0.05, 0.2, 0.5, 1.0, 1.5, 2.5} after each
  occurrence at a regular signal; 1,000 histories each; bootstrap intervals as in (A).
- (C) Reference designs over event-locked probes, u ∈ (0, 30] ∪ {∞}, grid of 6,001 points: D and Ds by the
  multiplicative algorithm followed by local polishing of the support, certified by the equivalence theorem
  (max sensitivity ≤ bound × (1 + 1e−3)); c(α) and c(log δ) by Elfving's linear programme.
- (D) Laplace reliability of individual α with between-person spread, 400 persons per budget, budgets of
  100, 400 and 1,600 signals; budget for predicted Spearman 0.70 by log-linear interpolation (reported as
  "> 1,600" if not reached).

## 3. Claims evaluated, and what counts as holding in a cell
| ID | Claim (from the pilot cell) | Holds in a cell if | Fails if | Otherwise |
|---|---|---|---|---|
| G1 | closed-form block quantities equal the exact (α, log δ) block | max relative difference ≤ 1e−8 | — | — |
| G2a | random beats fixed on SE(α) at matched signals | bootstrap 95% interval of SE_fixed − SE_random > 0 | interval < 0 | inconclusive |
| G2b | eventcont beats fixed on SE(α) | same, SE_fixed − SE_eventcont | | |
| G2c | twolag beats fixed on SE(α) | same, SE_fixed − SE_twolag | | |
| G3 | D- and Ds-optimal interior support ≈ 1/δ | u*·δ ∈ [0.8, 1.25] | outside | — |
| G4 | c(α)-optimal design is singular, on {0⁺, no occurrence} only | c-variance of that two-point design equals the Elfving optimum within 1e−3 | larger | — |
| G5 | the single-occurrence reference is not an upper bound | some scheme has D-efficiency > 1 | none | — |
| G6a | on a Poisson base, the shortest probe lag is best for α | SE(α) at u = 0.05 is the smallest of the six lags, with bootstrap interval of the difference to the next best > 0 | another lag smaller with interval excluding 0 | inconclusive |
| G6b | on a fixed grid, a probe at an integer multiple of Δt is penalised | SE(α) at u = 1.0 exceeds SE at both 0.5 and 1.5, intervals of both differences > 0 | below either with interval excluding 0 | inconclusive |
| G7 | Poisson + probe at 0.05 is the best of all evaluated schedules for α | its SE(α) is the smallest of the 5 schemes and 12 probe-lag schedules, interval of difference to the runner-up > 0 | another schedule smaller with interval excluding 0 | inconclusive |
| G8 | budget ordering for Spearman 0.70: random+probe < random ≤ eventcont < twolag < jitter ≤ fixed | descriptive only: the full ordering and the budgets are reported per cell; no hold/fail decision | | |

Reporting: for each claim, the number of cells that hold / fail / are inconclusive, and a table of failing
cells. A claim is described in the paper as general over the grid only if it holds in all 81 cells; otherwise
the text states the subregion (by factor levels) where it holds.

## 4. Seeds and code
Master seed 20261213, one stream per cell via SeedSequence([20261213, cell_index]); script
`analitico/c13g_grid.py`, aggregation `analitico/c13g_summary.py`. The Study 1 calibration offset (≈ 0.05)
applies to the pilot cell only and is not transported to other cells.

## 5. Deviations and post hoc additions (dated 2026-12-08, after computing; the sections above are unchanged)

**D1. Design computation: two post hoc numerical changes (dated 2026-12-08; revised 2026-12-08 after the
independent audit, `claude/p2-auditoria-bloco-c.md`, finding I1).** The original note described one change
and said it changed no criterion. A replay of the design computation without either change
(`analitico/c13g_d1_replay.py`, `out/c13g_d1_replay.csv`) shows that there were two, made in sequence after
the first results were seen. Both are in `designs()`; blocks A, B and D do not use it and were not rerun.

1. *Interior support limited to δu < 9.2.* Without it, G3 fails in all N2 = 27 cells with δΔt = 0.5, for D
   and for Ds: the algorithm leaves a spurious far point (uδ ≈ 14 to 30, at the u = 30 border) that the literal
   rule counts as a second interior point. With this limit alone, G3 holds in 54/81 cells (D) and 63/81 (Ds).
2. *Far lags pooled into "no occurrence".* With the limit but without pooling, G3 still fails in N1 = 27 cells
   with δΔt = 1 for D (18 for Ds), all on certification T8 (max sensitivity ≈ 1e15 against bound 3). At δu ≥ 9.2,
   e^{−δu} < 1e−4 and a probe is indistinguishable from u = ∞; the multiplicative algorithm spread that mass
   thinly over hundreds of grid points, which the support threshold of 1e−4 then dropped. `designs()` now adds
   the weight of every grid point with δu ≥ 9.2 to u = ∞.

With both changes every design is certified and G3 holds in 81/81 cells, recomputed with
`python3 -I analitico/c13g_grid.py redo_designs`, keeping the seeds. The first-run outputs were overwritten;
this note and the replay are their record.

Sensitivity to the pooling threshold: at 7 and at 9.2, G3 holds in 81/81 cells for D and Ds. At 12 it holds in
81/81 for D and 78/81 for Ds. The three failures (cells 28, 37, 46, which share one design because κ does not
enter it) come from a point of zero weight at u = 10.82 (uδ = 5.41) that stays in the support list; the
log-determinant is identical to six decimals. This is a numerical artefact, but the literal G3 rule counts it,
and the rule was not changed.

Both changes were numerical, but they were post hoc and they changed the G3 verdict from 27/81 to 81/81. G3 is
therefore reported as holding in all cells *under the corrected design computation*.

**D2. Post hoc descriptors (not in §3; reported as post hoc in the paper).** After seeing which cells fail
G2b, G2c and G7, the following were added to describe the failure region. None of them changes a verdict.
- `analitico/c13g_ceiling.py`: mean p and mean p(1−p) under the fixed scheme per cell, and the index
  load = α·κ/(δΔt).
- The combined index κα, used (2026-12-08, after the independent audit, finding I4) only to summarise the
  factor-level statements of the failures at δΔt = 0.5 and 0.25.
- The W/CV decomposition of eventcont relative to fixed (Proposition 2) in holding and failing cells.
- `analitico/fig_c13g.py` → `out/fig_c13g_carga.png`.
- `c13g_ceiling.py` extended (2026-12-08, after the independent audit, finding C2) with mean p and mean p(1−p)
  under eventcont at the cell's eventcont T_reg, separate seed stream 20261215; the fixed columns are unchanged.

The §3 rule says that a claim that does not hold everywhere is stated by factor levels. The paper does this,
and gives the load index only as a post hoc summary of those factor-level statements.

**D3 (2026-12-08, after the independent audit, finding C1). Full-rank check (post hoc, no new simulation).**
`c13g_fullrank.py` reads the committed cell files and reports the smallest eigenvalue of the full 3×3 per-signal
information per schedule (`out/c13g_fullrank.csv`). Over the 1,377 schedule-cell combinations (17 schedules × 81 cells) the smallest eigenvalue is
5.6·10⁻⁵ (cell 54, fixed) and the largest condition number 2.7·10³.
