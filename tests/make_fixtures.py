"""Gera fixtures do oráculo Python para o port em R (teste (g) do Sprint 1).
Uso: python tests/make_fixtures.py    (grava em tests/fixtures/)
- h_cases_*.csv : casos determinísticos (parâmetros, ocorrências, sinais, logit esperado)
- panel_moments.csv : momentos por pessoa de painéis simulados (comparação estatística R vs Python)
"""
import csv, math, sys
from pathlib import Path
import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parent / "oracle_py"))
from p2m3 import logit_from_history, simulate_panel  # noqa: E402

out = here / "fixtures"; out.mkdir(exist_ok=True)

cases = [
    # id, beta, alpha, delta, hbar, eventos [(t,k)], sinais
    (1, -0.5, 1.0, 0.1, math.inf, [(0.0, 1)], [3.0, 6.0, 12.0]),
    (2, -0.5, 0.741, 0.0, math.inf, [(0.0, 1)], [3.0, 6.0, 12.0]),
    (3, 0.2, 0.8, 0.3, math.inf, [(1.0, 1), (2.0, 0), (4.5, 1), (5.0, 1)], [0.5, 1.0, 1.5, 4.5, 5.0, 5.5, 9.0]),
    (4, 0.0, 0.8, 0.0, 3.0, [(float(i), 1) for i in range(1, 11)], [0.5, 5.0, 10.5, 11.0, 20.0]),
    (5, -1.0, -0.6, 0.5, math.inf, [(1.0, 1), (1.0, 1), (3.0, 0)], [1.0, 1.0001, 2.0, 3.0, 3.5]),
    (6, 0.3, 1.5, 2.0, 2.0, [(0.0, 1), (0.2, 1), (0.4, 1)], [0.1, 0.3, 0.5, 5.0]),
]
with open(out / "h_cases_params.csv", "w", newline="") as f1, \
     open(out / "h_cases_events.csv", "w", newline="") as f2, \
     open(out / "h_cases_probes.csv", "w", newline="") as f3:
    w1, w2, w3 = csv.writer(f1), csv.writer(f2), csv.writer(f3)
    w1.writerow(["case", "beta", "alpha", "delta", "hbar"])
    w2.writerow(["case", "time", "mark"])
    w3.writerow(["case", "time", "logit"])
    for cid, b, a, d, hb, ev, pr in cases:
        w1.writerow([cid, b, a, d, "Inf" if math.isinf(hb) else hb])
        for t, k in ev:
            w2.writerow([cid, t, k])
        L = logit_from_history(b, a, d, [t for t, _ in ev], [k for _, k in ev], pr, hbar=hb)
        for t, l in zip(pr, L):
            w3.writerow([cid, t, repr(float(l))])

settings = [
    dict(name="fixed",  scheme="fixed",  N=400, T=60, dt=1.0, mu_alpha=0.7, tau_alpha=0.25, delta_dt=0.5,
         tau_logdelta=0.5, rho=0.0, beta=-0.5, tau_beta=0.0, kappa=0.7),
    dict(name="jitter", scheme="jitter", N=400, T=60, dt=1.0, mu_alpha=0.7, tau_alpha=0.25, delta_dt=0.5,
         tau_logdelta=0.5, rho=0.5, beta=-0.5, tau_beta=0.3, kappa=0.7),
    dict(name="twolag", scheme="twolag", N=400, T=60, dt=1.0, mu_alpha=1.0, tau_alpha=0.3, delta_dt=0.3,
         tau_logdelta=0.4, rho=0.0, beta=-0.8, tau_beta=0.0, kappa=0.7),
    dict(name="paired", scheme="paired", N=400, T=60, dt=3.0, mu_alpha=1.0, tau_alpha=0.3, delta_dt=0.3,
         tau_logdelta=0.4, rho=0.0, beta=-0.5, tau_beta=0.0, kappa=0.7),
    # Estudo 2 (Emenda 4): valores geradores do Estudo 2, T_reg = 61 no esquema com sinal extra
    dict(name="random", scheme="random", N=400, T=100, dt=1.0, mu_alpha=1.0, tau_alpha=0.25, delta_dt=0.5,
         tau_logdelta=0.5, rho=0.0, beta=-0.5, tau_beta=0.2, kappa=0.7),
    dict(name="eventcont", scheme="eventcont", N=400, T=61, dt=1.0, mu_alpha=1.0, tau_alpha=0.25, delta_dt=0.5,
         tau_logdelta=0.5, rho=0.0, beta=-0.5, tau_beta=0.2, kappa=0.7),
]
with open(out / "panel_moments.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["name", "scheme", "N", "T", "dt", "mu_alpha", "tau_alpha", "delta_dt", "tau_logdelta", "rho",
                "beta", "tau_beta", "kappa", "mean_y", "se_y", "mean_nprobes", "se_nprobes"])
    for s in settings:
        kw = {k: v for k, v in s.items() if k not in ("name", "scheme", "N", "T", "dt")}
        pan = simulate_panel(2026, 99, 0, s["N"], s["T"], s["dt"], s["scheme"], **kw)
        ym = np.array([pan["y"][pan["person"] == i].mean() for i in range(s["N"])])
        npb = np.array([(pan["person"] == i).sum() for i in range(s["N"])], dtype=float)
        w.writerow([s["name"], s["scheme"], s["N"], s["T"], s["dt"], s["mu_alpha"], s["tau_alpha"], s["delta_dt"],
                    s["tau_logdelta"], s["rho"], s["beta"], s["tau_beta"], s["kappa"],
                    ym.mean(), ym.std(ddof=1) / math.sqrt(len(ym)), npb.mean(), npb.std(ddof=1) / math.sqrt(len(npb))])
print("fixtures em", out)
