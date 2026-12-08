"""C13(iv), feasible class: base schedule (fixed grid or Poisson) plus one extra probe at lag u after each target
occurrence at a regular signal (the oracle's extra_lag mechanism; u = 0.2 is Study 2's eventcont, u = 2.5 its
twolag). T_reg is calibrated per (base, u) so that the mean number of signals per person is >= 100, as in
calibrate_T of the frozen script. Reports per-person asymptotic SE(alpha), SE(log delta), cor at the pilot values.
Reason for this class: C13 shows that the classical single-occurrence reference design is not an upper bound
for M3 schemes (accumulated occurrences raise s0), so the useful benchmark is the best member of a class of
schedules a researcher can actually run."""
import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fim_m3 as F  # noqa: E402
from p2m3.m3 import PersonParams, make_times, simulate_person  # noqa: E402

rng = np.random.default_rng(20261211)
P = PersonParams(beta=F.BETA, alpha=F.ALPHA, delta=F.DELTA, kappa=F.KAPPA)


def one(base, T, u):
    r = simulate_person(rng, P, make_times(rng, T, F.DT, base), extra_lag=u)
    I, _, _ = F.person_info(r["time"], r["y"], r["mark"])
    return I, len(r["time"])


def calibrate(base, u, n=300):
    if u is None:
        return 100
    for T in range(55, 101):
        if np.mean([one(base, T, u)[1] for _ in range(n)]) >= 100:
            return T
    return 100


rows = []
for base in ["fixed", "random"]:
    for u in [None, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0]:
        T = calibrate(base, u)
        res = [one(base, T, u) for _ in range(3000)]
        I = np.mean([x[0] for x in res], 0); ns = np.mean([x[1] for x in res])
        se, cor = F.se_cor(I)
        rows.append(dict(base=base, probe_lag="none" if u is None else u, T_reg=T, signals=round(ns, 2),
                         se_alpha=round(se[1], 4), se_logdelta=round(se[2], 4), cor=round(cor, 4)))
        print(rows[-1], flush=True)
with open(HERE / "out" / "c13b_probe_lag.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
