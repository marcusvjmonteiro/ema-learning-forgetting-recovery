"""Study 2, pre-registration support: expected per-person Fisher information for (beta, alpha, log delta)
under each EMA sampling scheme, at the pilot generating values. Touches no fitted model and no simulated
estimate; it only evaluates the information in histories drawn from the generator.

Model (regime R1, as in the registration): logit P(y_m = 1) = beta + sum_k alpha * exp(-delta * (t_m - tau_k))
over earlier occurrences k with mark K = 1 (strictly earlier than the signal).

Fisher information of one Bernoulli-logit observation: p(1-p) g g^T, with g = dL/dtheta.
  dL/dbeta = 1
  dL/dalpha = sum_k exp(-delta * D_k)
  dL/dlogdelta = -alpha * delta * sum_k D_k * exp(-delta * D_k)
For sequentially generated histories the sum of these terms over signals, averaged over histories, is the
expected information. We average over n_persons simulated persons per scheme, all with the population-mean
values (no between-person spread), because the question is per-person identifiability.

Usage: python3 -I fisher_info_schemes.py [n_persons] [seed]
"""
import sys
import numpy as np

BETA, ALPHA, DELTA_DT, KAPPA, DT = -0.5, 1.0, 0.5, 0.7, 1.0
DELTA = DELTA_DT / DT
TARGET_SIGNALS = 100  # signals per person, matched across schemes (as in the pilot)


def regular_times(scheme, T, rng):
    if scheme in ("fixed", "twolag", "eventcont"):
        return DT * np.arange(1, T + 1)
    if scheme == "jitter":
        return np.cumsum(DT * (1 + rng.uniform(-0.5, 0.5, T)))
    if scheme == "random":  # homogeneous Poisson signalling, mean gap DT
        return np.cumsum(rng.exponential(DT, T))
    raise ValueError(scheme)


EXTRA_LAG = {"twolag": 2.5 * DT, "eventcont": 0.2 * DT}


def simulate_info(scheme, T_reg, rng):
    """One person: returns (3x3 information, number of signals)."""
    reg = list(regular_times(scheme, T_reg, rng))
    extra = []
    ev = []  # times of occurrences with mark 1 (visible strictly later)
    info = np.zeros((3, 3))
    n = 0
    while reg or extra:
        if reg and (not extra or reg[0] <= min(extra)):
            t = reg.pop(0); is_extra = False
        else:
            k = int(np.argmin(extra)); t = extra.pop(k); is_extra = True
        if ev:
            D = t - np.asarray(ev)
            e = np.exp(-DELTA * D)
            s0 = e.sum(); s1 = (D * e).sum()
        else:
            s0 = s1 = 0.0
        L = BETA + ALPHA * s0
        p = 1.0 / (1.0 + np.exp(-L))
        g = np.array([1.0, s0, -ALPHA * DELTA * s1])
        info += p * (1 - p) * np.outer(g, g)
        n += 1
        if rng.uniform() < p:  # occurrence of the target transition
            if rng.uniform() < KAPPA:
                ev.append(t)
            if scheme in EXTRA_LAG and not is_extra:
                extra.append(t + EXTRA_LAG[scheme])
    return info, n


def calibrate_T(scheme, rng, n=400):
    """Smallest T_reg whose mean number of signals per person is >= TARGET_SIGNALS (generator only)."""
    if scheme not in EXTRA_LAG:
        return TARGET_SIGNALS
    for T in range(40, TARGET_SIGNALS + 1):
        m = np.mean([simulate_info(scheme, T, rng)[1] for _ in range(n)])
        if m >= TARGET_SIGNALS:
            return T
    return TARGET_SIGNALS


def summarise(scheme, n_persons, rng):
    T = calibrate_T(scheme, rng)
    infos, ns = zip(*[simulate_info(scheme, T, rng) for _ in range(n_persons)])
    I = np.mean(infos, axis=0)
    C = np.linalg.inv(I)  # per-person asymptotic covariance of (beta, alpha, logdelta)
    se = np.sqrt(np.diag(C))
    cor = C[1, 2] / (se[1] * se[2])
    return dict(scheme=scheme, T_reg=T, signals=float(np.mean(ns)), se_alpha=se[1], se_logdelta=se[2], cor_alpha_logdelta=cor)


if __name__ == "__main__":
    n_persons = int(sys.argv[1]) if len(sys.argv) > 1 else 2000
    seed = int(sys.argv[2]) if len(sys.argv) > 2 else 20261208
    rng = np.random.default_rng(seed)
    print("scheme,T_reg,signals,se_alpha,se_logdelta,cor_alpha_logdelta")
    for s in ["fixed", "jitter", "random", "twolag", "eventcont"]:
        r = summarise(s, n_persons, rng)
        print("{scheme},{T_reg},{signals:.1f},{se_alpha:.3f},{se_logdelta:.3f},{cor_alpha_logdelta:.3f}".format(**r))
