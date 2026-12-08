"""C15 (exploratory): signals per person needed for individual recovery of alpha, per scheme.

Two approximations, both asymptotic and both ignoring hyperparameter uncertainty:
  (a) Fisher, no pooling: SE(alpha) at the population-mean values, scaled from the computed budgets.
  (b) Laplace with known population distribution: for persons drawn from the generating population
      (alpha ~ N(1, .25^2), log delta ~ N(log .5, .5^2), beta ~ N(-.5, .2^2), rho = 0) the posterior covariance
      is approximated by (I_h + P)^-1, I_h the conditional information of the person's own history at the
      person's true values and P = diag(1/tau^2). Reliability R = 1 - E[post var alpha] / tau_alpha^2; predicted
      Pearson(true, posterior mean) = sqrt(R); predicted Spearman = (6/pi) asin(sqrt(R)/2) (bivariate normal).
Target: Spearman 0.70 (registered threshold), i.e. R = (2 sin(0.7 pi/6))^2 = 0.514.
Calibration against a known result: Study 1 arm 2 (jitter T=100, twolag T=70, fixed T=100 rotating), registered
Spearman of individual alpha 0.355 (MCSE 0.010, Amendment 3). No Study 2 output is read here.
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fim_m3 as F  # noqa: E402
from p2m3.m3 import PersonParams, make_times, simulate_person  # noqa: E402

rng = np.random.default_rng(20261212)
TAU = np.array([F.TAU["beta"], F.TAU["alpha"], F.TAU["logdelta"]])
Pprec = np.diag(1 / TAU**2)
R_TARGET = (2 * math.sin(0.7 * math.pi / 6)) ** 2

# scheme -> (base schedule, extra-probe lag, ratio T_reg / signals)
SCHEMES = {"fixed": ("fixed", None, 1.0), "jitter": ("jitter", None, 1.0), "random": ("random", None, 1.0),
           "twolag": ("fixed", 2.5, 61 / 101.3), "eventcont": ("fixed", 0.2, 61 / 101.1),
           "random+probe0.05": ("random", 0.05, 60 / 100.5)}
BUDGETS = [50, 100, 200, 400, 800, 1600]
N_PERS = 800


def person(base, u, T, pop=True):
    if pop:
        b = F.BETA + TAU[0] * rng.standard_normal()
        a = F.ALPHA + TAU[1] * rng.standard_normal()
        d = math.exp(math.log(F.DELTA) + TAU[2] * rng.standard_normal())
    else:
        b, a, d = F.BETA, F.ALPHA, F.DELTA
    r = simulate_person(rng, PersonParams(beta=b, alpha=a, delta=d, kappa=F.KAPPA), make_times(rng, T, F.DT, base),
                        extra_lag=u)
    I, _, _ = F.person_info(r["time"], r["y"], r["mark"], b, a, d)
    return I, len(r["time"])


def evaluate(base, u, T, n=N_PERS):
    pv, ns = [], []
    for _ in range(n):
        I, k = person(base, u, T)
        pv.append(np.linalg.inv(I + Pprec)[1, 1]); ns.append(k)
    R = 1 - np.mean(pv) / TAU[1] ** 2
    Imean = np.mean([person(base, u, T, pop=False)[0] for _ in range(n // 2)], 0)
    return dict(signals=float(np.mean(ns)), R=R, pearson=math.sqrt(max(R, 0)),
                spearman=6 / math.pi * math.asin(math.sqrt(max(R, 0)) / 2),
                se_alpha_fisher=math.sqrt(np.linalg.inv(Imean)[1, 1]))


rows = []
for name, (base, u, ratio) in SCHEMES.items():
    for nb in BUDGETS:
        T = max(5, round(nb * ratio))
        r = evaluate(base, u, T)
        rows.append(dict(scheme=name, T_reg=T, **{k: round(v, 4) for k, v in r.items()}))
        print(rows[-1], flush=True)

# interpolate (log signals) the budget at which predicted Spearman reaches 0.70 and Fisher SE(alpha) reaches tau
need = []
for name in SCHEMES:
    rr = [r for r in rows if r["scheme"] == name]
    x = np.log([r["signals"] for r in rr])
    sp = np.array([r["spearman"] for r in rr]); se = np.array([r["se_alpha_fisher"] for r in rr])
    def cross(yv, target, increasing):
        for i in range(len(yv) - 1):
            lo, hi = yv[i], yv[i + 1]
            if (increasing and lo < target <= hi) or (not increasing and lo > target >= hi):
                return math.exp(x[i] + (target - lo) / (hi - lo) * (x[i + 1] - x[i]))
        return float("nan") if (increasing and yv[-1] < target) or (not increasing and yv[-1] > target) else math.exp(x[0])
    need.append(dict(scheme=name, signals_for_spearman_070=round(cross(sp, 0.70, True), 0),
                     signals_for_fisher_se_eq_tau=round(cross(se, TAU[1], False), 0)))

# Study 1 arm 2 calibration (known result)
cal = {}
for name, (base, u, T) in {"jitter": ("jitter", None, 100), "twolag70": ("fixed", 2.5, 70), "fixed": ("fixed", None, 100)}.items():
    cal[name] = evaluate(base, u, T, n=1500)
cal_mean = float(np.mean([v["spearman"] for v in cal.values()]))

out = HERE / "out"
with open(out / "c15_curves.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with open(out / "c15_needed.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(need[0])); w.writeheader(); w.writerows(need)
with open(out / "c15_calibration_study1.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["scheme", "T_reg", "signals", "predicted_spearman"])
    for k, v in cal.items():
        w.writerow([k, {"jitter": 100, "twolag70": 70, "fixed": 100}[k], round(v["signals"], 1), round(v["spearman"], 4)])
    w.writerow(["arm2_mean", "", "", round(cal_mean, 4)]); w.writerow(["observed_registered", "", "", 0.355])
print(need); print(cal_mean)
