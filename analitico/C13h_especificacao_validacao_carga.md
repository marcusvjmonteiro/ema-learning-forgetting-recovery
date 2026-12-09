# C13h: out-of-grid check of the load summary (specification, fixed before computing)

Date: 2026-12-08. Written after the independent audit of Block C (finding I3) and committed before
`analitico/c13h_validate.py` is run. No Study 2 output has been read.

## 1. Objective
Section 6 of the identification draft gives a post hoc summary of the C13g grid: with load = α·κ/(δΔt) < 2,
G2b, G2c, G6b and G7 never fail strictly. That summary was read off the same 81 cells it describes. This check
tests it on new cells that were not used to find it.

## 2. Cells
There are 16 cells, drawn with `numpy.random.default_rng(20261217)`:
- Each draw takes, in this order: δΔt ~ U[0.25, 1], κ ~ U[0.4, 1], β ~ U[−1.5, 0.5], α ~ U[0.5, 1.5].
- A draw is accepted only if its load is in [1, 3], to concentrate cells near the threshold.
- Accepted draws are kept until there are 8 with load < 2 and 8 with load ≥ 2. Draws for a group that is already
  full are discarded.
- 101 draws were needed. The parameters were listed before anything was computed.

| i | δΔt | κ | β | α | load |
|---|---|---|---|---|---|
| 0 | 0.3264 | 0.6521 | 0.3225 | 0.6421 | 1.283 |
| 1 | 0.8143 | 0.8384 | 0.4349 | 1.2794 | 1.317 |
| 2 | 0.9008 | 0.7626 | −0.9053 | 1.4395 | 1.219 |
| 3 | 0.3573 | 0.6578 | −0.3900 | 0.9299 | 1.712 |
| 4 | 0.4505 | 0.7997 | −0.9850 | 1.0398 | 1.846 |
| 5 | 0.4202 | 0.9926 | −0.7415 | 0.7472 | 1.765 |
| 6 | 0.8080 | 0.9848 | −0.8533 | 0.8523 | 1.039 |
| 7 | 0.5599 | 0.9828 | −0.3690 | 0.7841 | 1.376 |
| 8 | 0.2757 | 0.5485 | −0.7640 | 1.0781 | 2.145 |
| 9 | 0.3440 | 0.7432 | 0.3066 | 1.0796 | 2.332 |
| 10 | 0.5549 | 0.9644 | −1.4165 | 1.4211 | 2.470 |
| 11 | 0.3942 | 0.7965 | −0.0146 | 1.4725 | 2.975 |
| 12 | 0.2707 | 0.8070 | −0.1250 | 1.0015 | 2.985 |
| 13 | 0.4688 | 0.7974 | −0.2161 | 1.1978 | 2.038 |
| 14 | 0.3896 | 0.7532 | 0.2888 | 1.4968 | 2.894 |
| 15 | 0.3560 | 0.6762 | −0.8897 | 1.1653 | 2.214 |

Three of the eight low-load cells (3, 4, 5) fall in (1.5, 2], the interval that the grid does not resolve.

## 3. Computation
Per cell, the scheme blocks (fixed, jitter, random, twolag, eventcont) and the probe-lag blocks (fixed and Poisson
bases, u ∈ {0.05, 0.2, 0.5, 1, 1.5, 2.5}) are computed exactly as in `c13g_grid.run_cell`. That means the same
N_HIST, bootstrap, calibration and functions. The designs and the Laplace step are not computed. The seed per cell
is `SeedSequence([20261218, i])`. The script is `c13h_validate.py` and the aggregation `c13h_summary.py`. The
rules for G2b, G2c, G6b and G7 are copied unchanged from `c13g_summary.py`.

## 4. Prediction and decision
- Prediction: in the 8 cells with load < 2 there are zero strict failures of G2b, G2c, G6b and G7.
- Decision: any strict failure in a cell with load < 2 refutes "load < 2 is sufficient", and the text says so.
  Inconclusive verdicts are reported but do not refute.
- For the cells with load ≥ 2 nothing is predicted. They are reported descriptively.
- The threshold is not adjusted after seeing the result.

## 5. Correction (2026-12-08, made while the computation was running and before any output was read)
The largest load below 2 on the C13g grid is 1.6 (α = 1, κ = 0.4, δΔt = 0.25), not 1.5, so the interval the
grid does not resolve is (1.6, 2]. The automatic check `check_section_numbers.py` found the error. Cells 3, 4 and
5 (loads 1.712, 1.846, 1.765) are in (1.6, 2] as well. The cells, prediction and decision rule are unchanged.
