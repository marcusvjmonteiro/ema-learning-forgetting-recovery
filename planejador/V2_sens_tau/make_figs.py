# Figures for P2 manuscript v2.2/v2.3. Data: Study 2 / 2b / 2d per-replication CSVs (shard branches), layer-2b grid (sens_tau.csv).
# Paths are relative. Per-replication CSVs live on the shard branches (study2-shard-*, study2b-shard-*, study2d-shard-d1/-d2);
# copy them into $FIG_DATA/{study2,study2b,study2d}/ before running. Usage:
#   FIG_DATA=path/to/data FIG_OUT=path/to/out python3 make_figs.py
import glob, os, numpy as np, pandas as pd, matplotlib
HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.environ.get("FIG_DATA", os.path.join(HERE, "data"))   # per-replication CSVs, one folder per study
SENS = os.path.join(HERE, "sens_tau.csv")                       # layer-2b sensitivity grid (sens_tau.R)
matplotlib.use("Agg"); import matplotlib.pyplot as plt
plt.rcParams.update({"pdf.fonttype": 42, "ps.fonttype": 42})   # embed TrueType fonts (Springer production)
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.edgecolor": "#666666", "axes.labelcolor": "#191919",
                     "xtick.color": "#666666", "ytick.color": "#666666", "axes.spines.top": False, "axes.spines.right": False})
C = {"fixed": "#257de0", "random": "#f47230", "twolag": "#00b894", "eventcont": "#6a4ce2"}
MK = {"fixed": "o", "random": "s", "twolag": "^", "eventcont": "D"}
LAB = {"fixed": "Fixed", "random": "Random", "twolag": "Two-lag", "eventcont": "Probe"}
TXT2 = "#666666"; GRID = "#e6e6e6"; OUT = os.environ.get("FIG_OUT", os.path.join(HERE, "fig")); os.makedirs(OUT, exist_ok=True)

def save(fig, name):
    fig.savefig(f"{OUT}/{name}.png", dpi=300, bbox_inches="tight"); fig.savefig(f"{OUT}/{name}.pdf", bbox_inches="tight"); plt.close(fig)

# ---- Figure 1: illustration (synthetic): one lag confounds strength and duration, varied lags separate them
t = np.linspace(0, 4, 400)
a1, d1 = 1.6, 0.9      # strong, fast
u = 1.0; d2 = 0.3; a2 = a1*np.exp(-d1*u)/np.exp(-d2*u)   # weak, slow, equal at lag u
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.7), sharey=True)
for ax, lags, title in [(axs[0], [1.0], "A  Every prompt at the same lag"), (axs[1], [0.25, 1.0, 2.5], "B  Prompts at varied lags")]:
    ax.plot(t, a1*np.exp(-d1*t), color=C["fixed"], lw=2); ax.plot(t, a2*np.exp(-d2*t), color=C["random"], lw=2, ls=(0, (5, 2)))
    for L in lags:
        ax.axvline(L, color=GRID, lw=1, zorder=0)
        for a, d, c, m in [(a1, d1, C["fixed"], "o"), (a2, d2, C["random"], "s")]:
            ax.plot(L, a*np.exp(-d*L), m, color=c, ms=7, mec="white", mew=1.5, zorder=3)
    ax.set_title(title, loc="left", fontsize=9, color="#191919"); ax.set_xlabel("Hours since one relief")
    ax.set_xlim(0, 4); ax.set_ylim(0, 1.75)
axs[0].set_ylabel("Raise in log-odds of avoiding")
axs[0].text(0.35, 1.45, "strong, fades fast", color="#191919", fontsize=8); axs[0].text(2.3, 0.53, "weak, fades slowly", color="#191919", fontsize=8)
save(fig, "fig1_one_lag_illustration")

# ---- Figure 2: per-replication Spearman of alpha, Study 2 (T ~100) and Study 2b (T = 300)
def load(d):
    fs = glob.glob(os.path.join(DATA, d, "*_rep*.csv")); x = pd.concat([pd.read_csv(f) for f in fs])
    sp = x[x.estimand == "alpha_spearman"][["scheme", "rep", "estimate", "converged_loc"]]
    sp["conv"] = sp.converged_loc.astype(str).str.upper().eq("TRUE"); sp["unc"] = np.where(sp.conv, sp.estimate, 0.0)
    return sp
s2, s2b, s2d = load("study2"), load("study2b"), load("study2d")
fig, ax = plt.subplots(figsize=(7.6, 3.4)); rng = np.random.default_rng(1)
groups = [("Study 2", s, s2) for s in ["fixed", "random", "twolag", "eventcont"]] + [("Study 2b", s, s2b) for s in ["fixed", "random"]] + [("Study 2d", s, s2d) for s in ["fixed", "random"]]
for i, (st, s, d) in enumerate(groups):
    g = d[d.scheme == s]; jx = i + rng.uniform(-0.18, 0.18, len(g))
    ax.scatter(jx[g.conv.values], g.estimate[g.conv.values], s=14, color=C[s], alpha=0.55, lw=0)
    ax.scatter(jx[~g.conv.values], g.estimate[~g.conv.values], s=16, facecolor="white", edgecolor=C[s], lw=1)
    m = g.unc.mean(); se = g.unc.std(ddof=1)/np.sqrt(len(g))
    ax.plot([i-0.3, i+0.3], [m, m], color="#191919", lw=2); ax.plot([i, i], [m-1.96*se, m+1.96*se], color="#191919", lw=1)
ax.axhline(0.70, color=TXT2, lw=1, ls=(0, (4, 3))); ax.text(3.4, 0.715, "registered threshold 0.70", ha="right", fontsize=7.5, color=TXT2)
ax.axvline(3.5, color=GRID, lw=1); ax.axvline(5.5, color=GRID, lw=1)
ax.set_xticks(range(8)); ax.set_xticklabels([LAB[s] for st, s, _ in groups])
ax.text(1.5, 0.95, "Study 2 (registered)\n100 prompts, SD of α 0.25", ha="center", fontsize=7.5, color=TXT2)
ax.set_ylabel("Spearman, true vs estimated α"); ax.set_ylim(-0.05, 1.0); ax.yaxis.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
ax.text(4.5, 0.95, "Study 2b (exploratory)\n300 prompts, SD 0.25", ha="center", fontsize=7.5, color=TXT2); ax.text(6.5, 0.95, "Study 2d (exploratory)\n100 prompts, SD 0.5", ha="center", fontsize=7.5, color=TXT2)
save(fig, "fig2_spearman_by_replication")

# ---- Figure 3: layer 2b against full fits (unconditional and converged)
rows = [("2", "fixed", .376, .308, .358), ("2", "random", .487, .453, .458), ("2", "twolag", .445, .352, .429), ("2", "eventcont", .499, .442, .455),
        ("2b", "fixed", .4715, .3157, .4154), ("2b", "random", .6444, .6285, .6285),
        ("2d", "fixed", .602, .4483, .5898), ("2d", "random", .725, .7290, .7290)]
fig, ax = plt.subplots(figsize=(3.8, 3.6))
ax.plot([0.25, 0.8], [0.25, 0.8], color=TXT2, lw=1, ls=(0, (4, 3))); ax.text(0.53, 0.55, "prediction = observed", rotation=45, fontsize=7, color=TXT2, ha="center")
for st, s, p, o, oc in rows:
    ax.plot([p, p], [o, oc], color=C[s], lw=1, alpha=0.6)
    ax.plot(p, o, MK[s], color=C[s], ms=7, mec="white", mew=1.2); ax.plot(p, oc, MK[s], mfc="white", mec=C[s], ms=7, mew=1.2)
    off = {"random": (-38, 6) if st == "2" else ((-62, 2) if st == "2d" else (5, -9)), "eventcont": (8, -4)}.get(s, (5, -9))
    ax.annotate(f"{LAB[s]}{' 300' if st=='2b' else (' SD 0.5' if st=='2d' else '')}", (p, oc if s in ("random","eventcont") and st=="2" else o), xytext=off, textcoords="offset points", fontsize=7, color="#191919")
ax.plot(.41, .355, "o", color="#999999", ms=6, mec="white"); ax.annotate("Study 1, arm 2", (.41, .355), xytext=(2, 9), textcoords="offset points", fontsize=7, color=TXT2, ha="left")
ax.axhline(0.70, color=TXT2, lw=0.8, ls=(0, (1, 2))); ax.text(0.31, 0.705, "0.70", fontsize=7, color=TXT2)
ax.set_xlim(0.3, 0.76); ax.set_ylim(0.28, 0.76); ax.set_xlabel("Predicted by layer 2b"); ax.set_ylabel("Observed Spearman of α")
ax.grid(True, color=GRID, lw=0.6); ax.set_axisbelow(True)
save(fig, "fig3_planner_vs_fits")

# ---- Figure 4: dependence on the between-person SD of alpha (layer 2b, upper guide)
g = pd.read_csv(SENS)
fig, axs = plt.subplots(1, 2, figsize=(7.2, 2.9), sharey=True)
for ax, size, tl in [(axs[0], "~100", "A  About 100 prompts"), (axs[1], "~300", "B  About 300 prompts")]:
    x = g[(g["size"] == size) & (g.tau_logdelta == 0.5)]
    for s in ["fixed", "twolag", "eventcont", "random"]:
        y = x[x.scheme == s].sort_values("tau_alpha")
        ax.plot(y.tau_alpha, y.spearman_alpha, "-", marker=MK[s], color=C[s], lw=2, ms=6, mec="white", mew=1.2, label=LAB[s])
    ax.axhline(0.70, color=TXT2, lw=1, ls=(0, (4, 3))); ax.axvline(0.25, color=GRID, lw=6, zorder=0)
    ax.set_title(tl, loc="left", fontsize=9, color="#191919"); ax.set_xlabel("Between-person SD of α (log-odds)")
    ax.set_xticks([0.25, 0.5, 0.75, 1.0]); ax.grid(True, axis="y", color=GRID, lw=0.6); ax.set_axisbelow(True)
obs = {"fixed": .308, "random": .453, "twolag": .352, "eventcont": .442}
for s, v in obs.items(): axs[0].plot(0.25, v, MK[s], mfc="white", mec=C[s], ms=6, mew=1.2)
axs[0].text(0.27, 0.27, "observed,\nStudy 2", fontsize=7, color=TXT2)
for s, v in {"fixed": .448, "random": .729}.items(): axs[0].plot(0.5, v, MK[s], mfc="white", mec=C[s], ms=6, mew=1.2)
axs[0].text(0.53, 0.43, "observed,\nStudy 2d", fontsize=7, color=TXT2)
axs[0].set_ylabel("Predicted Spearman of α"); axs[0].set_ylim(0.25, 1.0); axs[1].text(1.0, 0.71, "0.70", fontsize=7, color=TXT2, ha="right", va="bottom")
axs[1].legend(frameon=False, fontsize=7.5, loc="lower right")
save(fig, "fig4_sensitivity_tau_alpha")
print("ok")
