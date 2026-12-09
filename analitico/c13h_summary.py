"""C13h aggregation: applies the G2b, G2c, G6b and G7 rules of c13g_summary.py (copied unchanged) to out/c13h.
Writes out/c13h_claims.csv (per cell) and prints the decision of the specification."""
import csv, glob, json
from pathlib import Path
import numpy as np
OUT = Path(__file__).resolve().parent / "out"
cells = [json.load(open(p)) for p in sorted(glob.glob(str(OUT / "c13h" / "cell_*.json")))]


def interval(a, b):
    d = np.array(a) - np.array(b)
    return np.percentile(d, 2.5), np.percentile(d, 97.5)


def verdict(lo, hi):
    return "hold" if lo > 0 else ("fail" if hi < 0 else "inconclusive")


rows = []
for c in cells:
    S, P = c["schemes"], c["probe"]
    r = dict(cell=c["cell"], delta_dt=c["delta_dt"], kappa=c["kappa"], beta=c["beta"], alpha=c["alpha"],
             load=round(c["load"], 3))
    r["G2b"] = verdict(*interval(S["fixed"]["boot_se_alpha"], S["eventcont"]["boot_se_alpha"]))
    r["G2c"] = verdict(*interval(S["fixed"]["boot_se_alpha"], S["twolag"]["boot_se_alpha"]))
    fp = {u: P[f"fixed_{u}"] for u in [0.5, 1.0, 1.5]}
    i1 = interval(fp[1.0]["boot_se_alpha"], fp[0.5]["boot_se_alpha"]); i2 = interval(fp[1.0]["boot_se_alpha"], fp[1.5]["boot_se_alpha"])
    r["G6b"] = "hold" if (i1[0] > 0 and i2[0] > 0) else ("fail" if (i1[1] < 0 or i2[1] < 0) else "inconclusive")
    allsch = {**S, **{"probe_" + k: v for k, v in P.items()}}
    order = sorted(allsch, key=lambda k: allsch[k]["se_alpha"]); best = "probe_random_0.05"
    if order[0] == best:
        r["G7"] = "hold" if interval(allsch[order[1]]["boot_se_alpha"], allsch[best]["boot_se_alpha"])[0] > 0 else "inconclusive"
    else:
        r["G7"] = "fail" if interval(allsch[best]["boot_se_alpha"], allsch[order[0]]["boot_se_alpha"])[0] > 0 else "inconclusive"
    r["best_schedule"] = order[0]
    rows.append(r)
with open(OUT / "c13h_claims.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
for r in rows:
    print(r)
low = [r for r in rows if r["load"] < 2]
fails_low = [(r["cell"], k) for r in low for k in ("G2b", "G2c", "G6b", "G7") if r[k] == "fail"]
print(f"cells: {len(rows)} ({len(low)} with load < 2)")
print("strict failures at load < 2:", fails_low if fails_low else "none")
print("prediction (zero strict failures at load < 2):", "NOT REFUTED" if not fails_low else "REFUTED")
