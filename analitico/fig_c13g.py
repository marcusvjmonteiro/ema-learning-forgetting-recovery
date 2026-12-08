"""Figure: SE(alpha) ratios across the 81 grid cells against the post hoc load index alpha*kappa/(delta*dt)."""
import glob, json
from pathlib import Path
import matplotlib, matplotlib.ticker
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
OUT = Path(__file__).resolve().parent / "out"
cells = [json.load(open(p)) for p in sorted(glob.glob(str(OUT / "c13g" / "cell_*.json")))]
INK, MUTED = "#1f1f1f", "#6b6b6b"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": MUTED, "xtick.color": MUTED, "ytick.color": MUTED})
series = [("random / fixed", "#00b894", "^", lambda c: c["schemes"]["random"]["se_alpha"] / c["schemes"]["fixed"]["se_alpha"]),
          ("eventcont / fixed", "#ee7fac", "v", lambda c: c["schemes"]["eventcont"]["se_alpha"] / c["schemes"]["fixed"]["se_alpha"]),
          ("twolag / fixed", "#f2a600", "D", lambda c: c["schemes"]["twolag"]["se_alpha"] / c["schemes"]["fixed"]["se_alpha"]),
          ("Poisson+probe 0.05 / Poisson", "#008a17", "P", lambda c: c["probe"]["random_0.05"]["se_alpha"] / c["schemes"]["random"]["se_alpha"])]
fig, ax = plt.subplots(figsize=(7.2, 4.0))
rng = np.random.default_rng(0)
for i, (lab, col, mk, fn) in enumerate(series):
    x = np.array([c["alpha"] * c["kappa"] / c["delta_dt"] for c in cells]) * np.exp(rng.uniform(-0.05, 0.05, len(cells)) + (i - 1.5) * 0.03)
    y = np.array([fn(c) for c in cells])
    ax.scatter(x, y, s=22, color=col, marker=mk, edgecolor="white", linewidth=0.6, alpha=0.9, label=lab, zorder=3)
ax.axhline(1, color=MUTED, lw=1, ls="--"); ax.axvline(2, color="#d9d9d9", lw=1)
ax.text(2.05, ax.get_ylim()[1] * 0.97 if ax.get_ylim()[1] < 3 else 1.7, "load = 2", color=MUTED, fontsize=8, va="top")
ax.scatter([1.4], [0.04], marker="|", s=200, color=INK, zorder=4, clip_on=False)
ax.annotate("pilot cell", (1.4, 0.04), xytext=(4, 6), textcoords="offset points", fontsize=8, color=INK)
ax.set_xscale("log"); ax.set_xticks([0.2, 0.5, 1, 2, 4, 6]); ax.set_xticklabels(["0.2", "0.5", "1", "2", "4", "6"])
ax.set_ylim(0, None); ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
ax.set_xlabel("load α·κ / (δΔt)  (post hoc index)"); ax.set_ylabel("ratio of SE(α), ≈100 signals  (< 1: first schedule better)")
ax.legend(frameon=False, fontsize=8, loc="upper left")
ax.set_title("Where the probe rules hold: 81 cells of the analytic grid", loc="left", fontsize=9, color=INK)
fig.tight_layout(); fig.savefig(OUT / "fig_c13g_carga.png", dpi=200)
