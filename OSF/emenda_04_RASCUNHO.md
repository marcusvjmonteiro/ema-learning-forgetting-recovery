# Amendment 4 to the registration (OSF DOI 10.17605/OSF.IO/SMZTQ) — DRAFT, NOT IN FORCE

Status: **draft of scope, 2026-12-07.** This file records decisions taken on 2026-12-07, after Amendment 3, about what may be done next. It is not in force. It becomes Amendment 4 only when the author finalises it after the literature review of section 1, renames it with its date, and deposits it on OSF. No analysis listed in sections 2 to 4 has been run, and none will be run before the final version is committed.

Builds on Amendments 1 (2026-12-05), 2 (2026-12-06) and 3 (2026-12-07). Nothing here changes a threshold, a criterion, the decision rule, or the registered result of pilot 1 (NO-GO / pivot).

## 0. Restatement of what the registered result supports
- Aim 2 of the registration (when a one-lag model cannot separate δ from α, and what the design needs to separate them) is the aim the paper pursues.
- Aims 1 (designs under which δ and α are recoverable) and 3 (design-recommendation table) are not pursued: under Amendment 3 there is no second pilot and no grid, so no claim of "recoverable" in the sense of section 7 is made beyond the pilot cell.
- The claim the data support is that lag diversity is **necessary but not sufficient**: arm 2 is structurally identified (the fixed scheme is not single-lag, section 3) and still failed the registered convergence criterion (0.875) and individual recovery of α (Spearman 0.355). The paper does not claim that lag diversity resolves the confound.

## 1. Literature review before any further analysis (no amendment needed; recorded for order)
A protocol-based review (questions, search strings, databases, inclusion criteria and a dated screening log, all fixed before searching) is run first, because its result decides the scope of sections 2 and 3. Questions:
1. Structural versus practical identifiability and its relation to Fisher information.
2. Parameter recovery in learning-and-forgetting and reinforcement-learning models, including trade-offs between learning and decay parameters.
3. Lag dependence of discrete-time parameters and sampling schemes in intensive longitudinal data, including simulation-based design tools (e.g., Lafit et al., 2021).
4. Typical EMA design ranges (Wrzus & Neubauer, 2023; Jones et al.), pending since section 3 of the registration.
5. Identifiability of the decay and jump parameters of exponential kernels under irregular observation, in pharmacokinetics and in self-exciting (Hawkes) point processes.
If question 5 finds an existing result that covers section 2, section 2 is reframed as an adaptation of that result and cited as such.

## 2. Analytic generalisation (planned before the pilot; specific hypothesis after the pilot)
Intent: generalise Proposition 3.1 of the companion manuscript from exact identification (one lag versus two) to the structure of the α–δ ridge as a function of the distribution of lags.
- Prior intent: the planning document of 2026-12-01 (section 4.3, item i, "Prop. 3.1(i) generalised to the ridge structure"), written before registration and before the pilot. That document is internal and its timestamp is not independently verifiable; it is cited as such.
- Post hoc element, declared: the specific hypothesis that the conditioning of the information about (α, δ) is governed by the dispersion of lags relative to 1/δ arose from the pilot results.
- A derivation that touches no data is not an analysis under section 10; any numerical evaluation of it is (section 3).
- Limit, stated in advance: a result about information is asymptotic and concerns whether the data contain information about α and δ separately. The pilot failure was a finite-sample convergence failure of the sampler. The derivation can explain the ridge; it is not presented as a full explanation of the 0.875 convergence rate.

## 3. Numerical information analysis (exploratory)
Expected Fisher information for (α, δ) and profile likelihood, used to verify section 2 and to connect it to the pilot.
- Scope: the pilot cell only (N = 100, T = 100, pilot generating values, schemes paired, fixed, jitter, twolag), plus a short list of perturbations to be fixed in the final version of this amendment. No sweep over the grid factors of section 3 of the registration; no design-recommendation table; no use of "recoverable" in the sense of section 7.
- Predictions fixed before computing (falsification criteria for the information account): the asymptotic correlation of α and δ is high in the paired arm (pilot posterior: 0.847) and lower but still substantial in arm 2 (pilot diagnostic: about 0.73 to 0.76); and the ordering of conditioning across arm 2 schemes matches the descriptive ordering of failures (twolag < jitter < fixed). Numerical tolerances for "reproduces" are fixed in the final version. If the predictions fail, the information account is reported as not explaining the pilot.
- Prior versus data: the information analysis ignores the prior; the share of the posterior ridge attributable to the prior of section 5 is reported.
- Verification: analytic information in R checked against numerical differentiation and against an independent Python implementation, with tolerances fixed before running, as for the generator.

## 4. Single reparameterisation test (exploratory)
One test of whether rotating (α, log δ) along the ridge improves convergence of M3 in arm 2.
- Exactly one alternative parameterisation, specified in full in the final version before running.
- New datasets from a new master seed, not a refit of pilot replications; pilot cell and pilot budget (Amendment 2).
- Success criterion fixed in the final version. Whatever the outcome, it does not alter the registered result of pilot 1 or the decision of Amendment 3, and it is reported as exploratory.

## 5. Reporting
All of the above is reported as exploratory, separately from the registered result, with the ADEMP-PreReg reporting checklist (Siepe et al., 2024) applied to the study as run, including what was not done.

## 6. What does not change
All thresholds, the Go/No-go rule and its outcome, the data-generating values, the seeds of pilot 1, the comparators, and Amendments 1 to 3.

## 7. Open items to settle before this draft becomes Amendment 4
- Outcome of the literature review (section 1), in particular question 5.
- The list of perturbations in section 3 and the numerical tolerances of the predictions.
- The alternative parameterisation and the success criterion of section 4.
- Deposit of Amendments 1 to 3 on OSF before this amendment is deposited.
