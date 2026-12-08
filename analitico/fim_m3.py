"""Block C (C13-C16): analytic Fisher information of the M3 (regime R1, no saturation).

Parameters theta = (beta, alpha, log delta). For one signal at time t with earlier occurrences of mark K = 1
at lags D_k = t - tau_k > 0:
    L   = beta + alpha * s0,          s0 = sum_k exp(-delta D_k)
    s1  = sum_k D_k exp(-delta D_k),  s2 = sum_k D_k^2 exp(-delta D_k)
    g   = dL/dtheta = (1, s0, -alpha*delta*s1)
    d2L/dalpha dlogdelta   = -delta*s1
    d2L/dlogdelta^2        = -alpha*(delta*s1 - delta^2*s2)       (d2L/dalpha^2 = 0, beta enters linearly)
Bernoulli-logit: score = sum (y - p) g; conditional information of a signal = p(1-p) g g^T. Because the
history (and, under twolag/eventcont, the signal times) is generated sequentially from earlier y, the sum of
the conditional informations is a predictable compensator and its expectation over histories is the expected
Fisher information of the person (information equality, checked by Monte Carlo in check_c16.py, T5).

Effective lag (used in C13): u_bar = s1 / s0 for a signal with s0 > 0. The (alpha, log delta) block of the
per-signal information is w * [[1, -a d u_bar], [-a d u_bar, (a d)^2 u_bar^2]] * ... with w = p(1-p) s0^2, so
summed over signals it is singular iff u_bar is constant over the signals with w > 0.

Histories come from the frozen oracle (oracle_py/p2m3/m3.py, simulate_person); nothing here edits it.
"""
from __future__ import annotations

import math
import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "oracle_py"))
from p2m3.m3 import PersonParams, make_times, simulate_person, sigmoid  # noqa: E402

# Pilot / Study 2 cell (registration 3.1); the FIM is evaluated at the population means, as in section 3.4.
BETA, ALPHA, DELTA_DT, KAPPA, DT = -0.5, 1.0, 0.5, 0.7, 1.0
DELTA = DELTA_DT / DT
TAU = {"beta": 0.2, "alpha": 0.25, "logdelta": 0.5}
EXTRA_LAG = {"twolag": 2.5 * DT, "eventcont": 0.2 * DT}
T_MATCHED = {"fixed": 100, "jitter": 100, "random": 100, "twolag": 61, "eventcont": 61}


def lag_sums(time, y, mark, delta):
    """s0, s1, s2 per signal from occurrences with mark 1 strictly before each signal (direct sums)."""
    ev = time[(y == 1) & (mark == 1)]
    D = time[:, None] - ev[None, :]
    vis = D > 0
    e = np.where(vis, np.exp(-delta * np.where(vis, D, 0.0)), 0.0)
    Dv = np.where(vis, D, 0.0)
    return e.sum(1), (Dv * e).sum(1), (Dv * Dv * e).sum(1)


def signal_terms(time, y, mark, beta, alpha, delta):
    """Per-signal logit L, probability p, gradient g (n x 3), second derivatives (n x 3 x 3)."""
    s0, s1, s2 = lag_sums(time, y, mark, delta)
    L = beta + alpha * s0
    p = sigmoid(L)
    g = np.column_stack([np.ones_like(s0), s0, -alpha * delta * s1])
    H = np.zeros((len(time), 3, 3))
    H[:, 1, 2] = H[:, 2, 1] = -delta * s1
    H[:, 2, 2] = -alpha * (delta * s1 - delta**2 * s2)
    return dict(L=L, p=np.atleast_1d(p), g=g, d2L=H, s0=s0, s1=s1)


def person_info(time, y, mark, beta=BETA, alpha=ALPHA, delta=DELTA):
    """Conditional information sum p(1-p) g g^T and score sum (y-p) g of one history."""
    st = signal_terms(time, y, mark, beta, alpha, delta)
    w = st["p"] * (1 - st["p"])
    info = (st["g"] * w[:, None]).T @ st["g"]
    score = st["g"].T @ (y - st["p"])
    return info, score, st


def simulate_history(rng, scheme, T_reg, beta=BETA, alpha=ALPHA, delta=DELTA, kappa=KAPPA, **kw):
    """One person from the frozen oracle generator."""
    p = PersonParams(beta=beta, alpha=alpha, delta=delta, kappa=kappa)
    times = make_times(rng, T_reg, DT, scheme, **kw)
    return simulate_person(rng, p, times, extra_lag=EXTRA_LAG.get(scheme))


def expected_info(scheme, T_reg, n, rng, keep=False, **kw):
    """Average over n histories of the conditional information; optionally keep per-history pieces."""
    infos, scores, nsig, hist = [], [], [], []
    for _ in range(n):
        r = simulate_history(rng, scheme, T_reg, **kw)
        I, s, st = person_info(r["time"], r["y"], r["mark"])
        infos.append(I); scores.append(s); nsig.append(len(r["time"]))
        if keep:
            hist.append((r, st))
    out = dict(I=np.mean(infos, 0), infos=np.array(infos), scores=np.array(scores), nsig=np.array(nsig))
    if keep:
        out["hist"] = hist
    return out


def se_cor(I):
    C = np.linalg.inv(I)
    se = np.sqrt(np.diag(C))
    return se, C[1, 2] / (se[1] * se[2])


# ---------- single-lag ("event-locked") probes: the design space of C13(iv) ----------

def g_lag(u, beta=BETA, alpha=ALPHA, delta=DELTA):
    """Information pieces of a probe that sees exactly one mark-1 occurrence at lag u (u = inf: none)."""
    u = np.asarray(u, float)
    s0 = np.where(np.isinf(u), 0.0, np.exp(-delta * np.where(np.isinf(u), 0.0, u)))
    s1 = np.where(np.isinf(u), 0.0, np.where(np.isinf(u), 0.0, u) * s0)
    L = beta + alpha * s0
    p = 1 / (1 + np.exp(-L))
    g = np.stack([np.ones_like(s0), s0, -alpha * delta * s1], -1)
    return p * (1 - p), g


def design_info(u, w, **kw):
    lam, g = g_lag(u, **kw)
    return np.einsum("k,ki,kj->ij", w * lam, g, g)
