# E1: Specification of the design planner (written before any planner code)

Date: 2026-12-08. Branch `planejador`, from `bloco-c-analitico` at 5ded2ec. This file is committed before any
code under `planejador/` exists, so that the scope, the estimands, the verification tolerances and the wording of
the user-facing messages cannot be tuned to results. Any later change is dated, justified here and reported as a
deviation, as for C13g and C16.

Target paper: *Behavior Research Methods*, original article, one paper (roadmap v3.6). The planner is the
centre of the paper; Studies 1 and 2 and Block C are its validation.

---

## 1. The question the planner answers

> "I want to estimate, for each person, how strongly a consequence strengthens a behaviour (α) and how fast
> that strengthening fades (δ, reported as a half-life). With the study I am planning (people, days, prompts,
> schedule, optional event-triggered prompt), how well will I recover these person-level quantities, and which
> schedule recovers them best for the same number of prompts?"

It answers nothing else. In particular it does **not**:
- plan power for VAR, DSEM or network models. Lafit et al. (2021, *AMPPS*, 10.1177/2515245920978738;
  PowerAnalysisIL) already serve multilevel AR models, and they take the sampling protocol as fixed and
  approximately equidistant and choose the number of participants. The planner is the complement: it takes the
  question of the protocol itself (schedule, probes, days). We cite them as the model of a user-facing tool and
  as the contrast that defines our niche;
- plan power for group-level effects of an intervention on α or δ (possible later; out of scope for v1);
- estimate α and δ from real data (the Stan model in the repository does that; the planner only simulates).

### 1.1 Users and their use cases

**EMA researchers** (methods-aware, think in prompts/day, compliance, burden). Typical uses:
- U1. "Is 5 prompts/day for 14 days enough for person-level α?" → expected recovery for one design.
- U2. "Random vs fixed vs stratified-random prompting?" → schedule comparison at an equal prompt budget.
- U3. "Is an event-triggered prompt worth its burden?" → value of the probe, conditional on the ceiling check.
- U4. "How many days do I need for a target reliability?" → budget curve.

**PBT / idionomic researchers and clinicians-researchers** (think in processes, functional relations,
person-specific networks; most will not know what δΔt is). Typical uses:
- U5. "In my avoidance→relief process, can I tell a person who learns fast and forgets fast from one who learns
  slowly and keeps it?" → recovery of both α and half-life, and the α–δ ridge correlation, in plain language.
- U6. "I will run an intervention aimed at retention (δ) and another at selection (α) (P1, implication 3). Can my
  EMA design separate them at the person level?" → v1 answers the measurement half only (are α and δ
  separately recoverable per person); the intervention-effect half is out of scope and said so.

Consequence for the design: every input is elicited in the user's units (hours, probabilities, counts), every
output is reported in those units next to the model units, and every number carries its provenance label
(§6.3).

## 2. The model the planner assumes (and states to the user)

The M3, regime R1, exactly as registered (OSF SMZTQ; `R/m3_generator.R`; `stan/m3_hier_r1.stan`):

- At each answered prompt that finds the person in the choice situation (state i), the person chooses the target
  behaviour j (y = 1) or the reference alternative l (y = 0):
  logit P(y = 1) = β + Σ_k α·K_k·exp(−δ(t − τ_k)), over earlier occurrences k of j at times τ_k.
- K_k ∈ {0, 1} is the recorded consequence of occurrence k (1 = consequence present, e.g. relief),
  K ~ Bernoulli(κ). Only marked occurrences move the probability (α(0) = 0).
- Forgetting is exponential in clock time, including overnight.
- Consequence reports are recorded without error; no saturation (hbar = ∞); β constant over the study.
- Person level: α_p ~ N(μ_α, τ_α²), log δ_p ~ N(μ_logδ, τ_logδ²), corr ρ; β_p ~ N(μ_β, τ_β²).

These assumptions are printed in the planner's report header (§6.1). The planner never presents a result
without them.

**Known violations a reviewer will raise, and how v1 handles each:**

| Violation | v1 handling |
|---|---|
| Missed prompts while the person is in state i, with an unobserved occurrence of j (regime R2) | Out of scope; stated as a limit. Missingness in v1 is "the prompt finds no choice opportunity or is not answered and no behaviour occurs", i.e. thinning (§3.3). |
| Misclassified or unreported consequences | Out of scope (Study 1 piloted only error-free marks); stated. |
| Saturation, habit (perseveration), non-stationary β | Out of scope; stated, with Toyama et al. (2023) for the habit bias. |
| Overnight consolidation instead of clock-time decay | Out of scope; stated. A user can approximate it by asking for results with and without the night counted (option `night_decay`, §3.2). |
| More than one plastic transition, more than two options | Out of scope. |

## 3. Inputs

### 3.1 Parameters, elicited in the user's units (`m3_elicit()`)

| User quantity | Symbol | Conversion | Default (pilot cell) |
|---|---|---|---|
| Baseline probability of choosing j at a prompt with no recent consequence | p₀ | β = logit(p₀) | 0.38 (β = −0.5) |
| Probability of choosing j at a prompt *just after* one consequence | p₁ | α = logit(p₁) − logit(p₀) | 0.62 (α = 1.0) |
| Half-life of the effect of one consequence, hours | h | δ = ln 2 / h | depends on schedule (§3.2) |
| Proportion of occurrences of j followed by the consequence | κ | κ | 0.7 |
| Between-person spread of p₁: 90% of people between | p₁,lo, p₁,hi | τ_α = (logit p₁,hi − logit p₁,lo)/(2·1.645) at fixed p₀ | τ_α = 0.25 |
| Between-person spread of half-life: 90% of people between | h_lo, h_hi | τ_logδ = (ln h_hi − ln h_lo)/(2·1.645) | τ_logδ = 0.5 |
| Between-person spread of p₀ | p₀,lo, p₀,hi | τ_β analogous | τ_β = 0.2 |
| Correlation of learning and retention across people | ρ | ρ | 0 |

Rules:
- Each population-level quantity (p₀, p₁, h, κ) may be given as a **range** instead of a point. A range is
  evaluated on a grid (3 points per ranged quantity, log scale for h; user may set more) and every output is
  reported over the grid (§5.2). The design rule depends on these unknowns (§6 of the identification section,
  rule 3), so the planner encourages ranges: when all four are points, the report says that the comparison
  holds for those values only.
- p₁ < p₀ (consequence weakens j, α < 0) is allowed; the analytic results were checked only for α > 0, so the
  report labels it "outside the validated region" (§6.4).
- Round trip: `m3_elicit()` must invert exactly (tested, §7, V2).

**Help text for the elicitation (to be written in the vignette, checked by a non-methodologist reader before
release):** "p₁ is not the probability after a typical day; it is the probability at a prompt arriving almost
immediately after one relief episode, before any forgetting." This is the most likely elicitation error and
the help text must prevent it.

### 3.2 Schedule (`ema_schedule()`)

All times in hours. Fields: `days`, `prompts_per_day`, `window` (waking window, e.g. 09:00–21:00),
`type`, `probe_lag` (optional), `night_decay` (TRUE by default).

| `type` | Definition | Status |
|---|---|---|
| `fixed` | equally spaced prompts within the window | analytic (C13g) and finite-sample (Study 2) evidence, at the pilot cell |
| `random` | homogeneous Poisson within the window, mean gap = window/prompts_per_day; count per day fixed | as `fixed`; Study 2 uses Poisson without a window |
| `stratified` | window split into prompts_per_day equal blocks, one prompt uniform within each block (the most common EMA practice) | **new**: no analytic or finite-sample evidence yet; computed by the same information calculus |
| `jitter` | `fixed` ± 50% of the gap | analytic only |
| any of the above + `probe_lag = u` | extra prompt u hours after each occurrence of j reported at a regular prompt (the generator's `extra_lag`; triggered by the occurrence, not by the mark) | `fixed+probe` = eventcont/twolag (analytic + Study 2); `random+probe` analytic only (C13g G7) |
| `custom` | user supplies a vector of prompt times | no evidence; computed |

The column "Status" is printed in every comparison table (§6.3).

Derived quantities shown to the user: Δt = mean within-day gap; δΔt (forgetting per prompt interval); load
index ακ/(δΔt) (§4.1).

Day structure is new relative to Studies 1–2 (which have no night gap). With `night_decay = TRUE` memory decays
over the night in clock time; with FALSE the night is removed from the time axis (an approximation to
"no forgetting during sleep"). Prompts generated by `probe_lag` that fall outside the window are kept (the frozen
generator does not know the window) and their fraction is reported; if it exceeds 5% the report warns that the
burden and the information of the probe design are overstated.

### 3.3 Opportunity and response (`opportunity`)

`opportunity` ∈ (0, 1]: probability that a prompt is answered **and** finds the person in the choice situation
(state i). Implemented by thinning the schedule independently before simulation (MCAR thinning). Default 1.
The report states the expected number of usable prompts per person, `days × prompts_per_day × opportunity`,
and the expected number of occurrences of j and of consequences per person. These counts are the first thing a
user should look at, and the report puts them first (§6.1).

### 3.4 Budget matching

Schedules are compared at equal **expected answered prompts per person** (default; same rule as Study 2,
`calibrate_T`), or at equal **regular prompts** (`match = "regular"`, which charges the probe as extra burden).
The report states which.

## 4. Outputs and estimands

All per person, at the population means unless stated, with Monte Carlo standard errors (MCSE) for every
simulated quantity.

### 4.1 Layer 1: identification and counts (`check_design()`, seconds)

- **C1, structural identification.** Full-rank test of the expected 3×3 information of (β, α, log δ)
  (Prop. 2), reported as the reciprocal condition number; and the Prop. 1 test: if every informative prompt
  sees a single lag (paired designs), the report says "α and δ cannot be separated with this design" and stops.
  Threshold for "not identified": reciprocal condition number < 1e−8 (fixed here; the exact-singular case gives
  ≤ 3e−15, C16 T7).
- **C2, counts.** Expected usable prompts, occurrences of j, consequences, per person (mean and 10th
  percentile across people).
- **C3, ceiling diagnostic.** Mean choice probability at prompts within 0.5·h after a consequence, per schedule.
  Reported as a number; a sentence is added when it exceeds 0.9: "after consequences the target behaviour is
  near certain; prompts placed right after consequences carry little information (Bernoulli ceiling)."
  The 0.9 threshold is a reporting convention, fixed here, and is described as such.
- **C4, load index.** ακ/(δΔt), reported with this exact wording: "post hoc summary from a grid of 81 cells; in
  that grid and in 16 new cells, event-triggered probes never lost to a fixed schedule when load < 2. Load ≥ 2
  is not a failure prediction. The index ignores β." The planner never uses the load index to choose a schedule;
  layer 2 computes the comparison directly.

### 4.2 Layer 2: schedule comparison (`compare_schedules()`, under a minute)

Per schedule and per grid point of the parameter box:
- SE(α), SE(log δ) and SE(half-life) (delta method), cor(α̂, log δ̂), from the expected Fisher information
  averaged over simulated histories (the C16-verified calculus);
- the two levers of Prop. 2: exposure W and lag dispersion CV, so a user sees **why** a schedule wins;
- relative efficiency against `fixed` at the same budget, with a bootstrap interval (as C13g).

Summary across the box: the schedule ordering per grid point, and a robust choice defined as the schedule
with the smallest worst-case relative SE(α) over the box (minimax relative loss). Fixed here; reported with the
full per-point table, because C13g showed 22 orderings in 81 cells and a single ranking would mislead.

### 4.3 Layer 2b: budget (`prompts_needed()`)

Predicted reliability R and predicted Spearman of person-level α (and of log δ, labelled less validated)
against prompts per person, by the Laplace approximation (b) of C15 with the population distribution treated as
known. Output: the budget at which a user-chosen target is reached (default Spearman 0.70, the registered
threshold; the user can change it), interpolated on log prompts as in C15.

Mandatory caveat in the output: "This approximation was optimistic by about 0.05 in Spearman at the one cell
where it was checked against a full Bayesian fit (Study 1). The offset is not known elsewhere." After E8 the
caveat is updated with the Study 2 calibration, whatever it shows.

### 4.4 Layer 3: simulated recovery (`simulate_recovery()`, hours; optional)

Generates R replications of the full design with the frozen generator, fits the frozen Stan model, and
reports per schedule: convergence rate (location rule of Amendment 1), unconditional Spearman of α and of log δ
(non-converged fit = 0, as registered), individual 95% coverage, ridge correlation, all with MCSE. Same
pipeline and measures as Study 2, so a user's layer-3 output is directly comparable with the paper.
Requires CmdStan; the package works without it for layers 1–2.

## 5. Computation

### 5.1 Code reuse and the frozen files

The planner reuses, and never edits: `R/m3_generator.R` (`simulate_person`, `logit_direct_sum`),
`stan/m3_hier_r1.stan`, `R/stan_data.R`, `R/fit_models.R`, the convergence rule in `R/study2_analysis.R`.
Because an R package cannot source files outside itself, these are **copied** into the package. A test (V1a)
asserts that each copied function body and the Stan file are byte-identical to the frozen source at tag
`study2-v1`. The information calculus is a new R port of `analitico/fim_m3.py`, verified against it (V1b–c).

Schedules are built by the planner and passed as a vector of times to the frozen `simulate_person`; no new
generator is written.

### 5.2 Monte Carlo settings

Default histories per schedule and grid point: chosen so that the MCSE of SE(α) is ≤ 2% of its value at the
pilot cell (to be calibrated in E2 and then frozen; reported). The user can raise it. Seeds: one master seed
per call, recorded in the output object, so every report is reproducible.

### 5.3 Speed target

Layer 1 + layer 2 for 4 schedules × a 3×3×3×3 box at default settings in under 5 minutes on a laptop, so the
Shiny app (E7) is usable. If the R port misses this target, the options in order are: vectorise, precompute a
lookup over the C13g box, reduce default histories with MCSE shown. Rewriting the generator is not an option.

## 6. User-facing reporting

### 6.1 Order of the report (`summary()` and `plot()` methods)

1. Assumptions of the model (§2), in one paragraph.
2. Counts (C2): usable prompts, occurrences, consequences per person.
3. Identification (C1) and ceiling (C3).
4. Schedule comparison (layer 2), with the levers W and CV.
5. Budget (layer 2b) with its caveat.
6. Validation status (§6.3) and region check (§6.4).

### 6.2 Language

Every model quantity is printed next to its user-unit translation: "α = 1.0 (p from 0.38 to 0.62 right after a
consequence)", "δ = 0.5/h (half-life 1.4 h)". The words "significant", "power" and "adequate" are not used for
layer 1–2 outputs, which are asymptotic; "expected precision" and "predicted reliability" are used instead.

### 6.3 Provenance labels

Every number in a table carries one of: **analytic** (layer 1–2, asymptotic), **approximate** (layer 2b,
Laplace), **simulated** (layer 3), and, for each schedule type, its evidence status from §3.2. Rationale: a
reviewer's first objection to a design tool is that it presents asymptotic numbers as finite-sample guarantees.

### 6.4 Region of validation

The report checks whether the user's parameter box lies inside the C13g box
(δΔt ∈ [0.25, 1], κ ∈ [0.4, 1], β ∈ [−1.5, 0.5], α ∈ [0.5, 1.5]) and whether the schedule type has
finite-sample evidence. Outside either, it prints "extrapolation: computed with the same model, not validated
by the paper's checks" next to the affected numbers. It does not refuse to compute.

## 7. Verification plan, tolerances fixed now

| ID | Check | Reference | Tolerance |
|---|---|---|---|
| V1a | copied frozen code | files at tag `study2-v1` | byte-identical function bodies and Stan file |
| V1b | R port of the per-prompt information (L, g, p(1−p)ggᵀ) | `analitico/fim_m3.py` on the same histories (fixtures exported from the Python oracle) | abs error ≤ 1e−10 · max(1, abs(reference)) |
| V1c | expected SE(α), SE(log δ), cor per scheme at the pilot cell | `estudo2/fisher_info_results.csv` | C16 T6: relative difference ≤ 5% for SEs, abs ≤ 0.03 for the correlation |
| V1d | relative SE(α) against fixed over the C13g grid | `analitico/out/c13g_cells.csv`, 9 cells chosen by seed 20261209 before computing, stratified by load | the planner's 95% interval contains the C13g point estimate in ≥ 8 of 9 cells, and the sign of (ratio − 1) agrees in all 9 |
| V1e | layer 2b predicted Spearman per scheme at ≈100 signals | `analitico/out/c15_curves.csv` | abs difference ≤ 0.02 |
| V2 | elicitation round trip; schedule generators (counts per day, all times in window, stratified one per block, Poisson gap mean) | analytic values | exact for the round trip; generator moments within 3 MCSE |
| V3 | layer 3 data generation | `simulate_panel` with the **Study 1** pilot configuration and seeds | identical data frames (no Study 2 seed or output is used) |
| V4 | layer 3 end to end | a small configuration (N = 30, short chains) runs and returns every measure | runs; no numerical claim |
| V5 | calibration of layer 2b | Study 1 arm 2 (registered 0.355) now; Study 2 after step 22 (E8) | reported, not a pass/fail: the paper shows predicted vs observed per scheme |

Decision rule, as in C16: if V1 or V2 fail, no layer is released and the cause is fixed in code, never by
changing a tolerance. V5 is a reported result, whatever it shows.

## 8. The worked example (vignette and paper tutorial)

PBT example, described in process terms first and model terms second:
- State i: moments of distress or urge. Target j: avoidance (e.g. leaving, distraction, suppression).
  Alternative l: an approach or valued action. Consequence K = 1: the person reports relief after avoiding.
- The EMA item at each prompt: "Since the last prompt, were you in [situation]? If yes, what did you do, and did
  you feel relief?" The vignette states that this item wording makes the prompt a choice opportunity only when
  the situation occurred, which is what `opportunity` models.
- Elicitation shown with ranges taken from a stated source or labelled as illustrative. **No number in the
  example is presented as an empirical estimate unless a cited source gives it.** Candidate sources to check:
  Bouwman et al. (2026, *Behavior Therapy*) for decay after exposure; EMA compliance reviews for `opportunity`
  (Wrzus & Neubauer, 2023). [to read]
- Three designs compared: 5 fixed prompts/day × 14 days; 5 stratified-random/day × 14 days; the latter plus a
  probe at 15 min after each reported avoidance. Output read aloud in the vignette: counts, identification,
  which schedule wins and why (W vs CV), days needed for the target, and what the user should do if the
  ceiling diagnostic fires.

## 9. Anticipated reviewer questions (to answer in the paper, not just here)

1. *Why should I trust asymptotic information for finite samples?* → Study 2 at one cell; layer 3 for any
   design; provenance labels; the calibration table (V5).
2. *Users cannot know α and δ before the study.* → ranges, the minimax summary over the box, and the
   recommendation to plan with a pilot; the comparison is reported over the box, never at one point only.
3. *The load threshold is post hoc.* → it is reported as a summary and never used to decide; layer 2 computes
   the comparison directly.
4. *Real EMA has missingness, night gaps, compliance decline.* → day structure and opportunity thinning are in;
   non-ignorable missingness and R2 are stated limits.
5. *Event-triggered prompts cost burden.* → budget matching option; the report shows probes per day.
6. *What does this add over existing EMA power tools?* → those target AR/VAR or group effects and, in
   Lafit et al. (2021), fix the protocol and choose N; none plans
   person-level learning and forgetting from consequence-marked transitions (claim to be checked against
   Yu, 2026, and Adolf et al., 2021, before it is written).
7. *Is the software maintained and tested?* → tests V1–V4 in CI, versioned release with DOI, frozen-code
   identity test.
8. *Is the PBT framing more than decoration?* → the example maps one EEMM process edge to the model, and the
   paper says plainly that the evolutionary vocabulary is not tested by the tool.

## 10. Boundaries

- No Study 2 output, and no `study2-shard-*` branch, is read by anything under `planejador/` before step 22.
  The default recommendations do not use Study 2 until E8.
- No frozen file is edited (`R/`, `stan/`, `run_study2.R`, `analyze_study2.R`, `estudo2/fisher_info_results.csv`,
  `estudo2/fisher_info_schemes.py`, `oracle_py/`).
- Registered hypotheses and the Study 2 prediction paragraph are untouched.

## 11. Decisions left to the author before E2

- D-a. Package name (proposals: `emaconsequence`, `lfplan`, `m3plan`), checked against CRAN and GitHub.
- D-b. Whether the package lives in this repository (subfolder, simplest frozen-code identity test) or in its
  own repository (cleaner for users and citation). Proposal: own repository, with V1a pointing to the tag.
- D-c. Whether `stratified` and `custom` schedules ship in v1 (no evidence yet) or wait. Proposal: ship,
  labelled, because stratified random is what most EMA studies use.
- D-d. Shiny in v1 or after acceptance. Proposal: after the package passes V1–V4; the BRM paper can show it if
  ready.

### Decisions recorded (2026-12-08, by the author, before any planner code)

- D-a. Name: `emaconsequence`.
- D-b. Own repository. The GitHub repository and the Zenodo link are created by the author (the cloud session
  cannot create repositories); V1a checks identity against the files at tag `study2-v1` of this repository.
- D-c. `stratified` and `custom` ship in v1, labelled as without evidence.
- D-d. Shiny is built after V1–V4 pass.

## 12. Dated records (addenda; sections 1–11 are not edited)

Source: audit `claude/p2-auditoria-emaconsequence.md` (2026-12-09) and corrections
`claude/p2-correcoes-auditoria-emaconsequence.md` (code on branch `auditoria-correcoes`, commit b7e8a7f).
R1 and R2 (practical identification; labels of validity) change outputs and were approved by the author on
2026-12-09 before implementation; R3-R8 record what was already implemented or computed. Implemented on branch
`auditoria-correcoes` of the package.

**R1 (2026-12-09, audit I1; approved by the author 2026-12-09). Practical identification, in addition to C1.**
C1's exact tests (reciprocal condition < 1e-8; CV = 0) do not flag the canonical non-identified design (Study 1
arm 1, paired): leakage of exp(-8) between blocks gives rcond 6e-5 and CV > 0. Layers 1 and 2 therefore also
report "alpha and delta practically not separable with this design" when |cor(alpha-hat, log delta-hat)| > 0.99
**or** the weighted lag CV < 0.05, at a grid point. **Transparency:** these thresholds were proposed by the
auditor after seeing, at the pilot cell, cor = 0.9998 for paired and 0.74-0.89 for the five schemes of the paper
(V1c); they are post hoc. The exact test is kept and reported separately; in layer 2 a flagged point is reported
but is not an infinite loss (reserved for the exact test). Check on a wide grid, run before freezing (p0 in
[0.25, 0.5], p1 in [0.55, 0.8], half-life in [0.5, 8] h, kappa in [0.4, 1]; 81 points, 60 histories, seed 3):
no point of fixed, random, jitter, twolag or eventcont is flagged (largest |cor| 0.973, smallest CV 0.14);
paired is flagged at the 27 points with half-life 0.5 h and at none with 2 h or 8 h. At 2 h, paired has median
|cor| 0.986 (maximum 0.989), just under the threshold: the rule is not a sharp separator, an unflagged design is
not thereby separable, and the correlation is always printed.

**R2 (2026-12-09, audit I3 and handoff deviation 7; approved by the author 2026-12-09, two-level version).
Labels of validity (section 6.4).** Level 1, "extrapolation" (marked with a dagger on the row): the point is
outside the C13g box, or the schedule type has no finite-sample evidence (`stratified`, `custom`, `random` with
probe, day `jitter`; see R4). Level 2, "not covered by the paper's checks": day structure (night gap), or
`opportunity` < 1, or `probe_opportunity` < 1, none of which any analytic or finite-sample check of the paper
covered. Level 2 is printed once per report with its reasons per schedule, not on each row, so that the dagger
keeps its information. Layer 3 is the remedy for both. The first version of R2 (a single dagger for all of the
above) was not adopted because it would mark every realistic EMA design.

**R3 (2026-12-09, handoff deviation 1). Primary contrast of V1d.** §7 V1d did not name the scheme. The primary
contrast is random vs fixed, fixed in `V1d_selection.R` before computing; jitter, twolag and eventcont vs fixed
are secondary and reported. Pooled over the 36 scheme-cell pairs the rule would also pass (34/36 covered, sign 36/36).

**R4 (2026-12-09, handoff deviation 2). Day jitter.** `jitter` in day schedules displaces each fixed prompt
uniformly by up to ±25% of the gap within its block, so consecutive gaps vary by up to ±50% (triangular), with no
drift. This differs from the paper's `jitter` (cumulative uniform ±50% gaps, with drift). Its evidence label is
"analytic only (day jitter differs from the paper's jitter)", not "finite-sample in Study 1".

**R5 (2026-12-09, handoff deviation 3). Δt under thinning.** For the region check and the load index, Δt is the
mean within-day interval between answered regular prompts, gap / `opportunity`, computed per schedule. Probes are
not counted in Δt.

**R6 (2026-12-09, audit B1). Probes and opportunity (§3.3).** `opportunity` also applies to event-triggered
prompts, through `probe_opportunity` (default equal to `opportunity`); a thinned probe does not happen and carries
no choice. Approved by the author 2026-12-09. Implemented by a planner copy of the frozen event loop, tested
identical to the frozen generator when `probe_opportunity = 1`. The frozen file is not edited.

**R7 (2026-12-09, audit B2). Budget matching (§3.4).** Matching at equal expected answered prompts may shorten or
lengthen a schedule (days for day schedules, T for paper schedules), with the smallest number of regular prompts
that reaches the reference's budget (rule of `calibrate_T`). The report shows regular prompts and days run per
schedule. A custom schedule cannot be lengthened; if it cannot be matched it is labelled "unmatched" and a warning
is printed. Layer 3 uses the same matching, as Study 2 did.

**R8 (2026-12-09, handoff deviation 8). V1d intervals.** The planner's intervals do not include the Monte Carlo
error of C13g, so the gate is stricter than intended (conservative). Reported as is; a secondary line combining
both variances (C13g stores `boot_se_alpha` per scheme) may be added to the validation report, not to the gate.

**R9 (2026-12-09, after the analysis of Study 2; not a change of the frozen code). Study 2 integrated in layer 2b.**
Prediction of `prompts_needed()` at the Study 2 truth (beta -0.5, alpha 1, delta 0.5, kappa 0.7, tau 0.2/0.25/0.5,
rho 0; 2000 simulated persons, seed 20261209) against the observed Spearman of alpha (all fits, non-converged
counted as 0, as registered): fixed 0.376 vs 0.308, random 0.487 vs 0.453, twolag 0.445 vs 0.352, eventcont 0.499
vs 0.442. Gaps 0.068, 0.034, 0.093, 0.057; with Study 1 arm 2 (0.41 vs 0.355, earlier code, not recomputed) the mean
is 0.061 (range 0.034-0.093). Among converged fits the gaps are 0.018, 0.029, 0.016, 0.044 (mean 0.027). The
prediction ranks eventcont above random; the observation ranks random above eventcont (difference -0.012, interval
-0.046 to 0.022, inconclusive). Decisions: (a) the layer 2b note states the offset with its range and says that it
is not known for other numbers of people or prompts; (b) **no correction factor is applied**: five points in one
cell calibrate the level, not the slope in T and N, and a constant offset would hide that; (c) the planner makes no
default recommendation in its output; the findings of the validation cell are stated in the vignette and in
`inst/validation/study2_reference.csv`, with the message that no scheme reached Spearman 0.70 (highest observed
0.46); (d) the layer 2b prediction ignores non-convergence, which is why it is closer to the converged-fit
numbers; the planner does not predict failure rates, and the rates observed in the cell (location rule 0.86, 0.99,
0.82, 0.97; strict rule 0.12, 0.44, 0.10, 0.23) are reported in the reference table only. Exploratory diagnosis of
the strict rule (no new fits, `planejador/V5_study2/diag_23b.py`): the failures are concentrated in rho, the between-person
correlation of alpha and log delta, which is the worst parameter by R-hat in 46 to 69 of the 100 fits per scheme
and by bulk ESS in 46 to 79; the median maximum R-hat is 1.009 to 1.019 (twolag 99th percentile 1.146); mean
divergences per fit 2.0 (random), 5.3 (eventcont), 14.2 (fixed), 19.8 (twolag).

**R10 (2026-12-09, after the analysis of Study 2b; not a change of the frozen code). Second cell (T = 300) integrated.**
Exploratory cell outside the registration (specification `estudo2/celula2_exploratoria.md`, tag `study2b-v1`
0fda26bd; 100 people, T = 300, fixed and random, 25 replications each, four shard branches `study2b-shard-e2b1..4`
all with the frozen commit as ancestor and an empty diff on the code paths). Layer 2b predictions fixed at the
cell: 0.4715 and 0.6444 (1000 simulated persons, seed 20261210), declared before the run. Observed Spearman of alpha:
fixed 0.316 (MCSE 0.039; 0.415 among the 19 location-converged fits), random 0.629 (0.015; all 25 converged).
Gaps (prediction minus observed, all fits): 0.156 and 0.016; among converged fits 0.056 and 0.016. Across the seven
comparisons (Study 1 arm 2, Study 2 four schemes, Study 2b two schemes) the gap is 0.016 to 0.156 (mean 0.068); across
the six converged-fit comparisons 0.016 to 0.056 (mean 0.030). The reading declared in advance returned "offset kept"
for both schemes, but for fixed times only because the interval is wide (observed 0.316 against a lower limit of
0.305). Substantive reading, not declared in advance: the offset is not a constant; it is almost entirely fits that do
not converge, which layer 2b ignores (0.02 where every fit converged; 0.16 where 24% did not). Gain from T = 100:
random +0.176 (predicted +0.157), fixed +0.008 (predicted +0.096); random minus fixed 0.313 (MCSE 0.042; predicted
+0.173). Convergence: location rule 0.76 (fixed, was 0.86 at T = 100) and 1.00 (random, was 0.99); strict rule 0.16
and 0.76 (was 0.12 and 0.44). Strict-rule diagnosis (no new fits, `planejador/V5_study2b/diag_23b_study2b.py`): rho is
again the worst parameter (fixed 16 of 17 R-hat failures; random 6 of 6); mean divergences per fit 3.0 (fixed) and 0
(random). Random timing at about 173 occurrences per person (T = 300) still did not reach 0.70 (0.629; layer 2b
reaches 0.70 only between T = 400 and 600, and layer 2b is high). Decisions: (a) the layer 2b note now reports seven
comparisons, 0.02 to 0.16 (mean 0.07) with non-converged fits as zero and 0.02 to 0.06 among converged fits, and says
that the gap follows convergence; (b) **still no correction factor**: the gap depends on the scheme through
convergence, not through a common multiplier or shift; (c) the reference table gains the two T = 300 rows; (d)
independent recomputation without R: `planejador/V5_study2b/check_independente.py`, identical to the R output.
Limits: one cell of N = 100 with T = 300, 25 replications per scheme, exploratory; the interval of the reading cannot
tell an offset of 0.03 from 0.09 for fixed times.

Independence note: the auditor also wrote the corrections; a short check of B1–B3 in a new session is required
before release.
