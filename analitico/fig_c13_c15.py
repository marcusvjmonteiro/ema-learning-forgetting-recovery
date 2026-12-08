"""Figure for the identification section: (a) predicted Spearman of individual alpha vs signals per person (C15);
(b) the two levers of SE(alpha) at ~100 signals: exposure W and effective-lag dispersion CV (C13), with
iso-SE curves SE(alpha)^2 = (1 + 1/CV^2)/W (alpha, log delta block). Palette: dataviz reference, validated."""
import csv
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

OUT = Path(__file__).resolve().parent / "out"
COL = {"fixed": "#257de0", "jitter": "#f47230", "random": "#00b894", "twolag": "#f2a600",
       "eventcont": "#ee7fac", "random+probe0.05": "#008a17"}
MK = {"fixed": "o", "jitter": "s", "random": "^", "twolag": "D", "eventcont": "v", "random+probe0.05": "P"}
INK, MUTED = "#1f1f1f", "#6b6b6b"
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "xtick.color": MUTED,
                     "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False})

curves = list(csv.DictReader(open(OUT / "c15_curves.csv")))
lags = list(csv.DictReader(open(OUT / "c13_effective_lags.csv")))
fig, (a1, a2) = plt.subplots(1, 2, figsize=(9.5, 3.8), gridspec_kw=dict(width_ratios=[1.25, 1]))

for s in COL:
    rr = [r for r in curves if r["scheme"] == s]
    x = [float(r["signals"]) for r in rr]; y = [float(r["spearman"]) for r in rr]
    a1.plot(x, y, color=COL[s], lw=2, marker=MK[s], ms=5, markeredgecolor="white", markeredgewidth=0.8)
    a1.annotate(s, (x[-1], y[-1]), xytext=(6, 0), textcoords="offset points", va="center", color=INK, fontsize=8)
a1.axhline(0.70, color=MUTED, lw=1, ls="--"); a1.text(52, 0.71, "registered threshold 0.70", color=MUTED, fontsize=8)
a1.axvline(100, color="#d9d9d9", lw=1)
a1.set_xscale("log"); a1.set_xticks([50, 100, 200, 400, 800, 1600]); a1.set_xticklabels(["50", "100", "200", "400", "800", "1600"])
a1.set_xlim(45, 3600); a1.set_ylim(0.25, 0.95)
a1.set_xlabel("signals per person"); a1.set_ylabel("predicted Spearman, individual α")
a1.set_title("(a) Laplace prediction, population cell of Studies 1–2", loc="left", fontsize=9, color=INK)
a1.grid(axis="y", color="#ececec", lw=0.8)

W = np.linspace(5, 45, 200); CV = np.linspace(0.2, 0.6, 200); WW, CC = np.meshgrid(W, CV)
SE = np.sqrt((1 + 1 / CC**2) / WW)
cs = a2.contour(WW, CC, SE, levels=[0.4, 0.5, 0.6, 0.8, 1.0, 1.4], colors="#bdbdbd", linewidths=0.8)
pos = [(24.8, .58), (15.9, .58), (11.0, .58), (6.2, .58), (21.7, .22), (11.1, .22)]
a2.clabel(cs, fmt=lambda v: f"SE {v:.1f}", fontsize=7, colors=MUTED, manual=pos)
for r in lags:
    s = r["scheme"]
    a2.scatter(float(r["W"]), float(r["cv_ubar"]), s=46, color=COL[s], marker=MK[s], edgecolor="white", linewidth=0.8, zorder=3)
    a2.annotate(s, (float(r["W"]), float(r["cv_ubar"])), xytext=(6, -12) if s == "twolag" else (6, 4), textcoords="offset points", fontsize=8, color=INK)
a2.set_xlabel("exposure W = Σ p(1−p)·s0²  (per person)"); a2.set_ylabel("CV of effective lag s1/s0")
a2.set_title("(b) the two levers of SE(α), ~100 signals", loc="left", fontsize=9, color=INK)
fig.tight_layout()
fig.savefig(OUT / "fig_identificacao.png", dpi=200)
