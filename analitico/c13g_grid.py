"""C13g: analytic results over the 81-cell grid of C13g_especificacao_grade.md (fixed before this script).
Usage: python3 -I analitico/c13g_grid.py <worker> <n_workers>   -> writes analitico/out/c13g/cell_XX.json
Resume-safe: cells with an existing JSON are skipped. Reads no Study 2 output."""
import itertools
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, minimize

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fim_m3 as F  # noqa: E402
from p2m3.m3 import PersonParams, make_times, simulate_person  # noqa: E402

OUT = HERE / "out" / "c13g"; OUT.mkdir(parents=True, exist_ok=True)
LEVELS = dict(delta_dt=[0.25, 0.5, 1.0], kappa=[0.4, 0.7, 1.0], beta=[-1.5, -0.5, 0.5], alpha=[0.5, 1.0, 1.5])
CELLS = list(itertools.product(*LEVELS.values()))          # order: delta_dt, kappa, beta, alpha
SCHEMES = {"fixed": ("fixed", None), "jitter": ("jitter", None), "random": ("random", None),
           "twolag": ("fixed", 2.5), "eventcont": ("fixed", 0.2)}
PROBE_U = [0.05, 0.2, 0.5, 1.0, 1.5, 2.5]
N_HIST, N_BOOT, N_CAL, N_LAP = 1000, 200, 400, 400
BUDGETS = [100, 400, 1600]
TAU = np.array([0.2, 0.25, 0.5])
U_MAX = 30.0
GRID = np.concatenate([np.linspace(1e-4, U_MAX, 6001), [np.inf]])


def sim(rng, base, T, u, b, a, d, k):
    r = simulate_person(rng, PersonParams(beta=b, alpha=a, delta=d, kappa=k), make_times(rng, T, 1.0, base),
                        extra_lag=u)
    I, _, st = F.person_info(r["time"], r["y"], r["mark"], b, a, d)
    return I, len(r["time"]), st


def calibrate(rng, base, u, par):
    """Registered matching rule: smallest T_reg with mean signals >= 100 (monotone, binary search)."""
    if u is None:
        return 100
    lo, hi = 10, 100
    while lo < hi:
        mid = (lo + hi) // 2
        m = np.mean([sim(rng, base, mid, u, *par)[1] for _ in range(N_CAL)])
        lo, hi = (lo, mid) if m >= 100 else (mid + 1, hi)
    return lo


def boot_se(infos, rng):
    n = len(infos)
    idx = rng.integers(0, n, size=(N_BOOT, n))
    Ms = infos[idx].mean(1)
    C = np.linalg.inv(Ms)
    return np.sqrt(C[:, 1, 1])


def scheme_block(rng, base, u, par, T):
    infos, ns, U, W = [], [], [], []
    for _ in range(N_HIST):
        I, n, st = sim(rng, base, T, u, *par)
        infos.append(I); ns.append(n)
        m = st["s0"] > 0
        U.append(st["s1"][m] / st["s0"][m]); W.append((st["p"] * (1 - st["p"]) * st["s0"] ** 2)[m])
    infos = np.array(infos); I = infos.mean(0)
    se, cor = F.se_cor(I)
    U, W = np.concatenate(U), np.concatenate(W)
    mu = np.average(U, weights=W); cv = math.sqrt(np.average((U - mu) ** 2, weights=W)) / mu
    Wp = W.sum() / N_HIST
    B = I[1:, 1:]; Cb = np.linalg.inv(B)
    a, d = par[1], par[2]
    g1 = max(abs(math.sqrt((1 + 1 / cv**2) / Wp) / math.sqrt(Cb[0, 0]) - 1),
             abs((1 / math.sqrt(1 + cv**2)) / (Cb[0, 1] / math.sqrt(Cb[0, 0] * Cb[1, 1])) - 1))
    return dict(T_reg=T, signals=float(np.mean(ns)), se_alpha=float(se[1]), se_logdelta=float(se[2]), cor=float(cor),
                W=float(Wp), cv=float(cv), g1_reldiff=float(g1), I_per_signal=(I / np.mean(ns)).tolist(),
                boot_se_alpha=boot_se(infos, rng).tolist())


# ---------- reference designs ----------
def designs(par):
    b, a, d, _ = par
    lam, g = F.g_lag(GRID, b, a, d)
    f = np.sqrt(lam)[:, None] * g
    out = {}
    for name, s in (("D", 3.0), ("Ds", 2.0)):
        w = np.full(len(GRID), 1 / len(GRID))
        for _ in range(4000):
            M = f.T @ (w[:, None] * f); Mi = np.linalg.inv(M)
            dd = np.einsum("ki,ij,kj->k", f, Mi, f)
            if name == "Ds":
                dd = dd - f[:, 0] ** 2 / M[0, 0]
            w = w * dd / s
        # Lags with exp(-delta*u) < 1e-4 carry the same information as "no occurrence" to 4 decimals; the
        # multiplicative algorithm spreads weight thinly over them, so pool them into u = inf before
        # thresholding (fix of 2026-12-08 after T8 failed in the delta*dt = 1 cells: that weight was dropped).
        far = np.isfinite(GRID) & (d * GRID >= 9.2)
        w[-1] += w[far].sum(); w[far] = 0.0
        # cluster support and polish
        keep = np.where(w > 1e-4)[0]
        groups, cur = [], [keep[0]]
        for i in keep[1:]:
            if i == cur[-1] + 1 and not np.isinf(GRID[i]):
                cur.append(i)
            else:
                groups.append(cur); cur = [i]
        groups.append(cur)
        us = np.array([np.inf if np.isinf(GRID[gp[0]]) else np.average(GRID[gp], weights=w[gp]) for gp in groups])
        ws = np.array([w[gp].sum() for gp in groups])
        fin = ~np.isinf(us)
        k = int(fin.sum())

        def crit(x):
            uu = np.concatenate([U_MAX / (1 + np.exp(-x[:k])), us[~fin]])
            z = np.exp(x[k:] - x[k:].max()); ww = z / z.sum()
            M = F.design_info(uu, ww, beta=b, alpha=a, delta=d)
            sg, ld = np.linalg.slogdet(M)
            if sg <= 0:
                return 1e12
            return -(ld - (math.log(M[0, 0]) if name == "Ds" else 0.0))
        uf = np.clip(us[fin], 1e-6, U_MAX - 1e-6)
        x0 = np.concatenate([-np.log(U_MAX / uf - 1), np.log(ws)])
        res = minimize(crit, x0, method="Nelder-Mead", options=dict(maxiter=20000, xatol=1e-10, fatol=1e-14))
        x = res.x
        uu = np.concatenate([U_MAX / (1 + np.exp(-x[:k])), us[~fin]])
        z = np.exp(x[k:] - x[k:].max()); ww = z / z.sum()
        M = F.design_info(uu, ww, beta=b, alpha=a, delta=d); Mi = np.linalg.inv(M)
        sens = np.einsum("ki,ij,kj->k", f, Mi, f)
        if name == "Ds":
            sens = sens - f[:, 0] ** 2 / M[0, 0]
        # interior support: away from 0+ and not effectively 'no occurrence' (exp(-delta*u) < 1e-4)
        interior = [float(x_) for x_ in uu if np.isfinite(x_) and x_ > 0.05 and d * x_ < 9.2]
        out[name] = dict(u=[None if np.isinf(x_) else float(x_) for x_ in uu], w=ww.tolist(), M=M.tolist(),
                         max_sens=float(sens.max()), bound=s, T8=bool(sens.max() <= s * (1 + 1e-3)),
                         interior_u_times_delta=[x_ * d for x_ in interior])
    nG = len(GRID)
    for name, c in (("c_alpha", np.array([0., 1., 0.])), ("c_logdelta", np.array([0., 0., 1.]))):
        A = np.zeros((4, 2 * nG + 1)); bq = np.zeros(4)
        A[:3, :nG] = f.T; A[:3, nG:2 * nG] = -f.T; A[:3, -1] = -c; A[3, :2 * nG] = 1; bq[3] = 1
        cost = np.zeros(2 * nG + 1); cost[-1] = -1
        lp = linprog(cost, A_eq=A, b_eq=bq, bounds=[(0, None)] * (2 * nG + 1), method="highs")
        t = lp.x[-1]; lamb = lp.x[:nG] + lp.x[nG:2 * nG]
        idx = np.where(lamb > 1e-6)[0]
        out[name] = dict(u=[None if np.isinf(x_) else float(x_) for x_ in GRID[idx]],
                         w=(lamb[idx] / lamb[idx].sum()).tolist(), cvar=float(1 / t**2))
    # G4: best two-point design {0+, no occurrence} for c(alpha)
    f2 = f[[0, -1]]
    def cv2(wv):
        ww = np.array([wv, 1 - wv]); M = f2.T @ (ww[:, None] * f2)
        return float(np.array([0, 1, 0]) @ np.linalg.pinv(M, rcond=1e-12) @ np.array([0, 1, 0]))
    best = min((cv2(wv), wv) for wv in np.linspace(0.01, 0.99, 981))
    out["c_alpha"]["two_point_cvar"] = best[0]; out["c_alpha"]["two_point_w0"] = best[1]
    return out


# ---------- Laplace reliability ----------
def laplace(rng, base, u, Tcal, par, kappa):
    b0, a0, d0, _ = par
    res = []
    for budget in BUDGETS:
        T = max(5, round(budget * Tcal / 100))
        pv, ns = [], []
        for _ in range(N_LAP):
            b = b0 + TAU[0] * rng.standard_normal(); a = a0 + TAU[1] * rng.standard_normal()
            d = math.exp(math.log(d0) + TAU[2] * rng.standard_normal())
            I, n, _ = sim(rng, base, T, u, b, a, d, kappa)
            pv.append(np.linalg.inv(I + np.diag(1 / TAU**2))[1, 1]); ns.append(n)
        R = max(0.0, 1 - np.mean(pv) / TAU[1] ** 2)
        res.append(dict(budget=budget, T_reg=T, signals=float(np.mean(ns)), R=float(R),
                        spearman=float(6 / math.pi * math.asin(math.sqrt(R) / 2))))
    x = np.log([r["signals"] for r in res]); y = [r["spearman"] for r in res]
    need = None
    for i in range(len(y) - 1):
        if y[i] < 0.70 <= y[i + 1]:
            need = float(math.exp(x[i] + (0.70 - y[i]) / (y[i + 1] - y[i]) * (x[i + 1] - x[i])))
    if y[0] >= 0.70:
        need = float(math.exp(x[0]))
    return dict(points=res, signals_for_spearman_070=need)


def run_cell(ci):
    dd, kappa, beta, alpha = CELLS[ci]
    rng = np.random.default_rng(np.random.SeedSequence([20261213, ci]))
    par = (beta, alpha, dd, kappa)            # delta = dd because dt = 1
    out = dict(cell=ci, delta_dt=dd, kappa=kappa, beta=beta, alpha=alpha, schemes={}, probe={}, laplace={})
    tcal = {}
    for name, (base, u) in SCHEMES.items():
        T = calibrate(rng, base, u, par); tcal[name] = T
        out["schemes"][name] = scheme_block(rng, base, u, par, T)
    for base in ("fixed", "random"):
        T = calibrate(rng, base, 0.2, par); tcal["probe_" + base] = T
        for u in PROBE_U:
            out["probe"][f"{base}_{u}"] = scheme_block(rng, base, u, par, T)
    out["designs"] = designs(par)
    lap_sets = dict(SCHEMES, **{"random+probe0.05": ("random", 0.05)})
    for name, (base, u) in lap_sets.items():
        Tc = tcal.get(name, tcal["probe_random"])
        out["laplace"][name] = laplace(rng, base, u, Tc, par, kappa)
    json.dump(out, open(OUT / f"cell_{ci:02d}.json", "w"))


def redo_designs():
    """Recompute only the reference designs (deterministic, no random numbers) in every cell file."""
    for ci in range(len(CELLS)):
        fp = OUT / f"cell_{ci:02d}.json"
        o = json.load(open(fp))
        o["designs"] = designs((o["beta"], o["alpha"], o["delta_dt"], o["kappa"]))
        json.dump(o, open(fp, "w"))


if __name__ == "__main__" and sys.argv[1] == "redo_designs":
    redo_designs(); sys.exit()

if __name__ == "__main__":
    wk, nw = int(sys.argv[1]), int(sys.argv[2])
    only = [int(x) for x in sys.argv[3].split(",")] if len(sys.argv) > 3 else None
    for ci in range(len(CELLS)):
        if ci % nw != wk or (only and ci not in only) or (OUT / f"cell_{ci:02d}.json").exists():
            continue
        run_cell(ci)
        print("done", ci, flush=True)
