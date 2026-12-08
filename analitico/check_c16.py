"""C16: verification of the analytic Fisher information against the tolerances in C16_tolerancias.md.
Usage: python3 -I analitico/check_c16.py  -> writes analitico/out/c16_report.csv and prints PASS/FAIL per check."""
import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fim_m3 as F  # noqa: E402
from p2m3.m3 import logit_direct_sum, loglik_person  # noqa: E402

SEED = 20261209  # own seed, distinct from the registered Study 2 master seed 20261208
SCHEMES = ["fixed", "jitter", "random", "twolag", "eventcont"]
rng = np.random.default_rng(SEED)
rows = []


def record(check, scheme, value, tol, ok, note=""):
    rows.append(dict(check=check, scheme=scheme, value=f"{value:.3e}" if isinstance(value, float) else value,
                     tolerance=tol, result="PASS" if ok else "FAIL", note=note))


def L_of(theta, r):
    b, a, ld = theta
    return logit_direct_sum(b, a, math.exp(ld), r["time"][r["y"] == 1], r["mark"][r["y"] == 1], r["time"])


def ll_of(theta, r):
    b, a, ld = theta
    return loglik_person(r["time"], r["y"], r["mark"], b, a, math.exp(ld))


theta0 = np.array([F.BETA, F.ALPHA, math.log(F.DELTA)])
E = np.eye(3)

# ---- T1-T4: 50 histories per scheme ----
for s in SCHEMES:
    e1 = e2 = e3 = e4 = 0.0
    for _ in range(50):
        r = F.simulate_history(rng, s, F.T_MATCHED[s])
        I, score, st = F.person_info(r["time"], r["y"], r["mark"])
        # T2: logit vs oracle generation column and closed form
        e2 = max(e2, np.max(np.abs(st["L"] - r["logit"])), np.max(np.abs(st["L"] - L_of(theta0, r))))
        # T1: gradient of the logit by central differences
        h = 1e-5
        gnum = np.column_stack([(L_of(theta0 + h * E[j], r) - L_of(theta0 - h * E[j], r)) / (2 * h) for j in range(3)])
        e1 = max(e1, np.max(np.abs(st["g"] - gnum) / np.maximum(1, np.abs(gnum))))
        # T3: score vs numerical gradient of the log-likelihood
        snum = np.array([(ll_of(theta0 + h * E[j], r) - ll_of(theta0 - h * E[j], r)) / (2 * h) for j in range(3)])
        e3 = max(e3, np.max(np.abs(score - snum) / np.maximum(1, np.abs(snum))))
        # T4: observed information vs numerical Hessian
        hh = 1e-4
        Hn = np.zeros((3, 3))
        for i in range(3):
            for j in range(3):
                Hn[i, j] = (ll_of(theta0 + hh * E[i] + hh * E[j], r) - ll_of(theta0 + hh * E[i] - hh * E[j], r)
                            - ll_of(theta0 - hh * E[i] + hh * E[j], r) + ll_of(theta0 - hh * E[i] - hh * E[j], r)) / (4 * hh * hh)
        obs = I - np.einsum("m,mij->ij", r["y"] - st["p"], st["d2L"])
        e4 = max(e4, np.max(np.abs(obs + Hn) / np.maximum(1, np.abs(Hn))))
    record("T1", s, e1, "<=1e-6 rel", e1 <= 1e-6)
    record("T2", s, e2, "<=1e-10 abs", e2 <= 1e-10)
    record("T3", s, e3, "<=1e-5 rel", e3 <= 1e-5)
    record("T4", s, e4, "<=1e-3 rel", e4 <= 1e-3)

# ---- T5 and T6: 4000 histories per scheme ----
ref = {r["scheme"]: r for r in csv.DictReader(open(HERE.parent / "estudo2" / "fisher_info_results.csv"))}
summary = []
iu = np.triu_indices(3)
for s in SCHEMES:
    o = F.expected_info(s, F.T_MATCHED[s], 4000, rng)
    ss = np.einsum("ni,nj->nij", o["scores"], o["scores"])
    d = (ss - o["infos"])[:, iu[0], iu[1]]
    z = d.mean(0) / (d.std(0, ddof=1) / math.sqrt(len(d)))
    record("T5", s, float(np.max(np.abs(z))), "|z|<=3.5", bool(np.max(np.abs(z)) <= 3.5), "z=" + " ".join(f"{v:.2f}" for v in z))
    se, cor = F.se_cor(o["I"])
    rf = ref[s]
    rel_a = abs(se[1] / float(rf["se_alpha"]) - 1)
    rel_d = abs(se[2] / float(rf["se_logdelta"]) - 1)
    dc = abs(cor - float(rf["cor_alpha_logdelta"]))
    ok = rel_a <= 0.05 and rel_d <= 0.05 and dc <= 0.03
    record("T6", s, max(rel_a, rel_d), "rel<=0.05; |dcor|<=0.03", ok,
           f"se_a={se[1]:.3f} (ref {rf['se_alpha']}) se_ld={se[2]:.3f} (ref {rf['se_logdelta']}) cor={cor:.3f} (ref {rf['cor_alpha_logdelta']})")
    summary.append(dict(scheme=s, T_reg=F.T_MATCHED[s], signals=o["nsig"].mean(), se_beta=se[0], se_alpha=se[1],
                        se_logdelta=se[2], cor_alpha_logdelta=cor))

# ---- T7: exact single lag (Prop. 3.1(i)) ----
worst = 0.0
for u in [0.2, 1.0, 2.0, 2.5, 5.0]:
    for _ in range(20):
        n = 100
        # each probe sees exactly one mark-1 occurrence, at lag u; blocks are 1e6 apart so no carryover (exp(-5e5)=0)
        tev = np.arange(n) * 1e6
        time = np.sort(np.concatenate([tev, tev + u]))
        y = np.zeros(2 * n, int); mark = -np.ones(2 * n, int)
        y[::2] = 1; mark[::2] = 1               # the occurrence sits on its own (first) signal of the block
        y[1::2] = rng.integers(0, 2, n)          # the probe's response is arbitrary: the info does not depend on it
        mark[1::2] = np.where(y[1::2] == 1, 0, -1)  # probe occurrences carry mark 0 so they add no lag
        I, _, _ = F.person_info(time, y, mark)
        B = I[1:, 1:]
        worst = max(worst, abs(np.linalg.det(B)) / (B[0, 0] * B[1, 1]))
record("T7", "single-lag", worst, "<=1e-12", worst <= 1e-12)

out = HERE / "out"; out.mkdir(exist_ok=True)
with open(out / "c16_report.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
with open(out / "fim_schemes_T100.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(summary[0])); w.writeheader()
    for r in summary:
        w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})
for r in rows:
    print(r["check"], r["scheme"], r["value"], r["tolerance"], r["result"], r["note"])
print("ALL PASS" if all(r["result"] == "PASS" for r in rows) else "SOME FAIL")
