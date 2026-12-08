# C16: tolerances for the verification of the analytic Fisher information (written before any computation)

Date: 2026-12-08. Committed before `analitico/fim_m3.py` exists, so that the thresholds cannot be tuned to the
results. Any later change is dated, justified in this file and reported as a deviation.

Object under test: the analytic per-observation information of the M3 (regime R1, no saturation),
p(1-p) g g^T with g = dL/d(beta, alpha, log delta) = (1, s0, -alpha*delta*s1), s0 = sum exp(-delta D),
s1 = sum D exp(-delta D), over earlier occurrences with mark K = 1, and its expectation over histories
drawn from the frozen Python oracle (`oracle_py/p2m3/m3.py`, `simulate_person`).

| ID | Check | Reference | Tolerance |
|---|---|---|---|
| T1 | gradient g of the logit | central finite differences of the oracle's `logit_direct_sum`, step 1e-5 | abs error <= 1e-6 * max(1, abs(reference)), all signals of 50 histories per scheme |
| T2 | logit computed by the analytic code | oracle `logit` column (generation) and `logit_direct_sum` | max abs difference <= 1e-10 |
| T3 | score sum (y - p) g | numerical gradient of oracle `loglik_person`, step 1e-5 | abs error <= 1e-5 * max(1, abs(reference)) |
| T4 | observed information -d2 loglik = sum p(1-p) g g^T - sum (y - p) d2L | numerical Hessian of `loglik_person`, step 1e-4 | abs error <= 1e-3 * max(1, abs(reference)) |
| T5 | information equality E[score score^T] = E[sum p(1-p) g g^T] | Monte Carlo, 4000 histories per scheme at the pilot values, paired per history | abs(z) <= 3.5 for each of the 6 distinct elements in each scheme (about 30 tests; 3.5 keeps the family-wise false alarm near 1%) |
| T6 | per-person asymptotic SE(alpha), SE(log delta), cor(alpha, log delta) per scheme | frozen `estudo2/fisher_info_results.csv` (1500 histories, seed 20261208) | relative difference <= 5% for SEs and abs difference <= 0.03 for the correlation, schemes fixed, jitter, random, twolag, eventcont, own seed, 4000 histories |
| T7 | Prop. 3.1(i): exact single lag gives a singular (alpha, log delta) block | histories built so that every signal sees exactly one occurrence, at lag u | det / (product of diagonal) <= 1e-12 |
| T8 | optimal reference designs of C13(iv) | general equivalence theorem on the design grid | max sensitivity <= (number of parameters, or 1 for c-optimality) * (1 + 1e-3) |

Decision rule. If T1 to T7 do not all pass, C13 and C15 are not computed until the cause is found and fixed in
code (never by changing a tolerance). T8 is a convergence check of the optimisation: if it fails the algorithm
is run longer or on a finer grid, and the final grid and iteration count are reported.

Scope. These checks verify the information calculus, not the finite-sample behaviour of the Bayesian estimator;
Study 2 tests the latter. No Study 2 output is read by any script in `analitico/`.
