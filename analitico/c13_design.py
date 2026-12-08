"""C13: identification and reference designs for the M3 at the pilot cell (beta=-0.5, alpha=1, delta=0.5, dt=1).

(ii)-(iii) Effective-lag decomposition per scheme. For a signal with s0 > 0 let u_bar = s1/s0 and
w = p(1-p) s0^2. The (alpha, log delta) block of the information (beta held known) is
    B = sum w * [[1, -ad u_bar], [-ad u_bar, (ad)^2 u_bar^2]]          (a = alpha, d = delta)
so, with W = sum w, m = E_w[u_bar], CV = SD_w(u_bar)/m:
    det B = (ad)^2 W^2 Var_w(u_bar)         -> singular iff u_bar is constant (Prop. 3.1(i))
    cor(alpha_hat, logdelta_hat) = 1/sqrt(1 + CV^2)
    SE(alpha)^2 = (1 + 1/CV^2) / W,         SE(logdelta)^2 = 1 / ((ad)^2 W m^2 CV^2)
The script reports these block quantities and the full 3-parameter values (beta estimated).

(iv) Reference designs over event-locked probes: a probe sees exactly one mark-1 occurrence at lag u in (0, U],
or none (u = inf, which informs beta only). Approximate designs xi = {u_i, w_i}; per-probe information
M(xi) = sum w_i p(1-p) g g^T. Criteria: D (all three), Ds (alpha, log delta), c_alpha, c_logdelta.
Each optimum is checked with the general equivalence theorem on a fine grid (tolerance T8 in C16_tolerancias.md).
Scheme efficiencies use the per-signal information of each scheme (C16 output, 4000 histories).
"""
import csv
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fim_m3 as F  # noqa: E402

OUT = HERE / "out"; OUT.mkdir(exist_ok=True)
rng = np.random.default_rng(20261210)
a, d = F.ALPHA, F.DELTA
U_MAX = 30.0
GRID = np.concatenate([np.linspace(1e-4, U_MAX, 30001), [np.inf]])
lam_g, g_g = F.g_lag(GRID)
f_g = np.sqrt(lam_g)[:, None] * g_g          # sqrt-information vectors on the grid

# ---------------- (ii)-(iii) effective lags per scheme ----------------
rows = []
lagdist = {}
for s in ["fixed", "jitter", "random", "twolag", "eventcont"]:
    o = F.expected_info(s, F.T_MATCHED[s], 2000, rng, keep=True)
    U, Wt = [], []
    for r, st in o["hist"]:
        m = st["s0"] > 0
        U.append(st["s1"][m] / st["s0"][m]); Wt.append((st["p"] * (1 - st["p"]) * st["s0"] ** 2)[m])
    U, Wt = np.concatenate(U), np.concatenate(Wt)
    n_h = len(o["hist"])
    Wsum = Wt.sum() / n_h                                    # W per person
    mu = np.average(U, weights=Wt); var = np.average((U - mu) ** 2, weights=Wt); cv = math.sqrt(var) / mu
    se_full, cor_full = F.se_cor(o["I"])
    B = o["I"][1:, 1:]; Cb = np.linalg.inv(B)
    rows.append(dict(scheme=s, signals=o["nsig"].mean(), W=Wsum, mean_ubar=mu, cv_ubar=cv,
                     cor_block_formula=1 / math.sqrt(1 + cv**2),
                     cor_block_exact=Cb[0, 1] / math.sqrt(Cb[0, 0] * Cb[1, 1]),
                     se_alpha_block_formula=math.sqrt((1 + 1 / cv**2) / Wsum),
                     se_alpha_block_exact=math.sqrt(Cb[0, 0]),
                     se_alpha_full=se_full[1], se_logdelta_full=se_full[2], cor_full=cor_full,
                     share_signals_with_event=np.mean(np.concatenate([st["s0"] > 0 for _, st in o["hist"]]))))
    lagdist[s] = (U, Wt)
with open(OUT / "c13_effective_lags.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader()
    for r in rows:
        w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})
np.savez(OUT / "c13_lagdist.npz", **{f"{k}_u": v[0] for k, v in lagdist.items()}, **{f"{k}_w": v[1] for k, v in lagdist.items()})

# ---------------- (iv) reference designs ----------------

def M_of(us, ws):
    return F.design_info(np.asarray(us), np.asarray(ws))


def unpack(x, k):
    us = U_MAX / (1 + np.exp(-x[:k]))        # support in (0, U_MAX)
    z = np.exp(x[k:] - x[k:].max()); ws = z / z.sum()
    return np.append(us, np.inf), ws          # last weight on the no-event probe


def crit(name, M):
    try:
        Mi = np.linalg.inv(M)
    except np.linalg.LinAlgError:
        return 1e12
    if name == "D":
        sgn, ld = np.linalg.slogdet(M); return -ld if sgn > 0 else 1e12
    if name == "Ds":
        sgn, ld = np.linalg.slogdet(M); return -(ld - math.log(M[0, 0])) if sgn > 0 else 1e12
    c = np.array([0, 1, 0]) if name == "c_alpha" else np.array([0, 0, 1])
    v = c @ Mi @ c
    return v if v > 0 else 1e12


def sensitivity(name, M):
    Mi = np.linalg.inv(M)
    if name == "D":
        return np.einsum("ki,ij,kj->k", f_g, Mi, f_g), 3.0
    if name == "Ds":
        return np.einsum("ki,ij,kj->k", f_g, Mi, f_g) - f_g[:, 0] ** 2 / M[0, 0], 2.0
    c = np.array([0, 1, 0]) if name == "c_alpha" else np.array([0, 0, 1])
    return (f_g @ Mi @ c) ** 2, c @ Mi @ c


designs = {}
for name in ["D", "Ds"]:
    best = None
    for k in (2, 3):
        for _ in range(60):
            x0 = np.concatenate([rng.normal(-1.5, 1.5, k), rng.normal(0, 1, k + 1)])
            res = minimize(lambda x: crit(name, M_of(*unpack(x, k))), x0, method="Nelder-Mead",
                           options=dict(maxiter=20000, xatol=1e-10, fatol=1e-13))
            if best is None or res.fun < best[0]:
                best = (res.fun, unpack(res.x, k))
    us, ws = best[1]
    keep = ws > 1e-4
    us, ws = us[keep], ws[keep] / ws[keep].sum()
    M = M_of(us, ws)
    sens, bound = sensitivity(name, M)
    designs[name] = dict(u=us, w=ws, M=M, max_sens=float(np.max(sens)), bound=float(bound),
                         T8=bool(np.max(sens) <= bound * (1 + 1e-3)))

# c-optimal designs by Elfving's theorem (linear programme on the grid): the largest t with t*c in the convex
# hull of {+f(u), -f(u)} gives min c'M^- c = 1/t^2, and the LP weights are the optimal design. This is a global
# certificate and also covers singular optima (c_alpha turns out singular: alpha is estimable from probes at
# lag 0+ and no-event probes alone, where delta does not enter the logit).
nG = len(GRID)
for name, c in [("c_alpha", np.array([0., 1., 0.])), ("c_logdelta", np.array([0., 0., 1.]))]:
    A_eq = np.zeros((4, 2 * nG + 1)); b_eq = np.zeros(4)
    A_eq[:3, :nG] = f_g.T; A_eq[:3, nG:2 * nG] = -f_g.T; A_eq[:3, -1] = -c
    A_eq[3, :2 * nG] = 1; b_eq[3] = 1
    cost = np.zeros(2 * nG + 1); cost[-1] = -1
    lp = linprog(cost, A_eq=A_eq, b_eq=b_eq, bounds=[(0, None)] * (2 * nG + 1), method="highs")
    t = lp.x[-1]; lamb = lp.x[:nG] + lp.x[nG:2 * nG]
    idx = np.where(lamb > 1e-6)[0]
    us, ws = GRID[idx], lamb[idx] / lamb[idx].sum()
    M = M_of(us, ws)
    val = float(c @ np.linalg.pinv(M) @ c)
    # T8 for c: the design's c-variance must equal the Elfving bound 1/t^2 (relative 1e-3)
    designs[name] = dict(u=us, w=ws, M=M, max_sens=val * t * t, bound=1.0, T8=bool(abs(val * t * t - 1) <= 1e-3),
                         cvar=val)

# Efficiencies of the schemes (per signal) against each reference design
eff_rows = []
scheme_I = {r["scheme"]: r for r in csv.DictReader(open(OUT / "fim_schemes_T100.csv"))}
o_cache = {}
for s in ["fixed", "jitter", "random", "twolag", "eventcont"]:
    o = F.expected_info(s, F.T_MATCHED[s], 2000, rng)
    Ms = o["I"] / o["nsig"].mean()
    row = dict(scheme=s)
    for name, dz in designs.items():
        if name == "D":
            row[name] = (np.linalg.det(Ms) / np.linalg.det(dz["M"])) ** (1 / 3)
        elif name == "Ds":
            row[name] = ((np.linalg.det(Ms) / Ms[0, 0]) / (np.linalg.det(dz["M"]) / dz["M"][0, 0])) ** 0.5
        else:
            c = np.array([0, 1, 0]) if name == "c_alpha" else np.array([0, 0, 1])
            row[name] = dz["cvar"] / (c @ np.linalg.inv(Ms) @ c)
    eff_rows.append(row)

with open(OUT / "c13_designs.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["criterion", "support_u", "weights", "per_probe_se_alpha", "per_probe_se_logdelta",
                                   "cor", "max_sensitivity", "bound", "T8"])
    for name, dz in designs.items():
        if "cvar" in dz:   # c designs may be singular: report only the targeted SE
            se = [np.nan, np.nan, np.nan]; cor = np.nan
            se[1 if name == "c_alpha" else 2] = math.sqrt(dz["cvar"])
            if np.linalg.matrix_rank(dz["M"]) == 3:
                se, cor = F.se_cor(dz["M"])
        else:
            se, cor = F.se_cor(dz["M"])
        w.writerow([name, " ".join("inf" if np.isinf(u) else f"{u:.4f}" for u in dz["u"]),
                    " ".join(f"{x:.4f}" for x in dz["w"]), f"{se[1]:.4f}", f"{se[2]:.4f}", f"{cor:.4f}",
                    f"{dz['max_sens']:.5f}", f"{dz['bound']:.5f}", "PASS" if dz["T8"] else "FAIL"])
with open(OUT / "c13_efficiency.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(eff_rows[0])); w.writeheader()
    for r in eff_rows:
        w.writerow({k: (f"{v:.4f}" if isinstance(v, float) else v) for k, v in r.items()})

for p in ["c13_effective_lags.csv", "c13_designs.csv", "c13_efficiency.csv"]:
    print("==", p); print(open(OUT / p).read())
