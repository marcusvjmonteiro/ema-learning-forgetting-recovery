"""C13g post hoc (written after the grid results): per cell, mean P(y=1) and mean p(1-p) over signals under the
fixed grid (100 signals, 300 histories), to characterise where the claims fail. Descriptive only.
Extended 2026-12-08 after the independent audit (finding C2): the same quantities under eventcont, at the cell's
registered eventcont T_reg (from out/c13g/cell_XX.json), with a separate seed stream 20261215 so that the fixed
columns are unchanged."""
import csv, json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c13g_grid as G
rows = []
for ci, (dd, k, b, a) in enumerate(G.CELLS):
    rng = np.random.default_rng(np.random.SeedSequence([20261214, ci]))
    P, PQ = [], []
    for _ in range(300):
        _, _, st = G.sim(rng, "fixed", 100, None, b, a, dd, k)
        P.append(st["p"].mean()); PQ.append((st["p"] * (1 - st["p"])).mean())
    T_ec = json.load(open(HERE / "out" / "c13g" / f"cell_{ci:02d}.json"))["schemes"]["eventcont"]["T_reg"]
    rng2 = np.random.default_rng(np.random.SeedSequence([20261215, ci]))
    P2, PQ2 = [], []
    for _ in range(300):
        _, _, st = G.sim(rng2, "fixed", T_ec, 0.2, b, a, dd, k)
        P2.append(st["p"].mean()); PQ2.append((st["p"] * (1 - st["p"])).mean())
    rows.append(dict(cell=ci, delta_dt=dd, kappa=k, beta=b, alpha=a, mean_p_fixed=round(float(np.mean(P)), 4),
                     mean_pq_fixed=round(float(np.mean(PQ)), 4), load=round(a * k / dd, 3),
                     mean_p_eventcont=round(float(np.mean(P2)), 4), mean_pq_eventcont=round(float(np.mean(PQ2)), 4)))
    print(ci, flush=True)
with open(HERE / "out" / "c13g_ceiling.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
