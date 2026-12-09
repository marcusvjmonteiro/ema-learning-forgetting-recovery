"""C13g aggregation: applies the hold/fail/inconclusive criteria of C13g_especificacao_grade.md, section 3,
to the 81 cell files. Writes out/c13g_claims.csv (counts), out/c13g_cells.csv (per cell) and prints failures."""
import csv
import glob
import json
import math
from collections import Counter
from pathlib import Path

import numpy as np

OUT = Path(__file__).resolve().parent / "out"
cells = [json.load(open(p)) for p in sorted(glob.glob(str(OUT / "c13g" / "cell_*.json")))]


def interval(a, b):
    """95% percentile interval of SE_a - SE_b from independent bootstrap draws."""
    d = np.array(a) - np.array(b)
    return np.percentile(d, 2.5), np.percentile(d, 97.5)


def verdict(lo, hi):
    return "hold" if lo > 0 else ("fail" if hi < 0 else "inconclusive")


rows, claims = [], {k: [] for k in ["G1", "G2a", "G2b", "G2c", "G3_D", "G3_Ds", "G4", "G5", "G6a", "G6b", "G7"]}
for c in cells:
    S, P, D, L = c["schemes"], c["probe"], c["designs"], c["laplace"]
    key = f"dd={c['delta_dt']} k={c['kappa']} b={c['beta']} a={c['alpha']}"
    r = dict(cell=c["cell"], delta_dt=c["delta_dt"], kappa=c["kappa"], beta=c["beta"], alpha=c["alpha"])
    g1 = max(v["g1_reldiff"] for v in list(S.values()) + list(P.values()))
    claims["G1"].append(("hold" if g1 <= 1e-8 else "fail", key))
    for cid, s in (("G2a", "random"), ("G2b", "eventcont"), ("G2c", "twolag")):
        claims[cid].append((verdict(*interval(S["fixed"]["boot_se_alpha"], S[s]["boot_se_alpha"])), key))
    for nm in ("D", "Ds"):
        iu = D[nm]["interior_u_times_delta"]
        ok = len(iu) == 1 and 0.8 <= iu[0] <= 1.25 and D[nm]["T8"]
        claims["G3_" + nm].append(("hold" if ok else "fail", key + f" u*delta={iu} T8={D[nm]['T8']}"))
        r[f"{nm}_interior_u_delta"] = iu[0] if len(iu) == 1 else str(iu)
    rel = (D["c_alpha"]["two_point_cvar"] - D["c_alpha"]["cvar"]) / D["c_alpha"]["cvar"]
    claims["G4"].append(("hold" if rel <= 1e-3 else "fail", key + f" rel={rel:.2e}"))
    MD = np.array(D["D"]["M"]); effs = {s: (np.linalg.det(np.array(v["I_per_signal"])) / np.linalg.det(MD)) ** (1 / 3)
                                        for s, v in S.items()}
    claims["G5"].append(("hold" if max(effs.values()) > 1 else "fail", key))
    r["max_D_eff"] = max(effs.values())
    # G6a
    rp = {u: P[f"random_{u}"] for u in [0.05, 0.2, 0.5, 1.0, 1.5, 2.5]}
    order = sorted(rp, key=lambda u: rp[u]["se_alpha"])
    if order[0] == 0.05:
        v = verdict(*interval(rp[order[1]]["boot_se_alpha"], rp[0.05]["boot_se_alpha"]))
        v = "hold" if v == "hold" else "inconclusive"
    else:
        lo, hi = interval(rp[0.05]["boot_se_alpha"], rp[order[0]]["boot_se_alpha"])
        v = "fail" if lo > 0 else "inconclusive"
    claims["G6a"].append((v, key + f" best_u={order[0]}"))
    # G6b
    fp = {u: P[f"fixed_{u}"] for u in [0.5, 1.0, 1.5]}
    i1 = interval(fp[1.0]["boot_se_alpha"], fp[0.5]["boot_se_alpha"]); i2 = interval(fp[1.0]["boot_se_alpha"], fp[1.5]["boot_se_alpha"])
    v = "hold" if (i1[0] > 0 and i2[0] > 0) else ("fail" if (i1[1] < 0 or i2[1] < 0) else "inconclusive")
    claims["G6b"].append((v, key))
    # G7
    allsch = {**{k: v for k, v in S.items()}, **{"probe_" + k: v for k, v in P.items()}}
    order = sorted(allsch, key=lambda k: allsch[k]["se_alpha"])
    best = "probe_random_0.05"
    if order[0] == best:
        v = "hold" if interval(allsch[order[1]]["boot_se_alpha"], allsch[best]["boot_se_alpha"])[0] > 0 else "inconclusive"
    else:
        v = "fail" if interval(allsch[best]["boot_se_alpha"], allsch[order[0]]["boot_se_alpha"])[0] > 0 else "inconclusive"
    claims["G7"].append((v, key + f" best={order[0]}"))
    # per-cell numbers
    for s in S:
        r[f"se_alpha_{s}"] = S[s]["se_alpha"]; r[f"cor_{s}"] = S[s]["cor"]; r[f"cv_{s}"] = S[s]["cv"]; r[f"W_{s}"] = S[s]["W"]
        r[f"Treg_{s}"] = S[s]["T_reg"]
    r["se_alpha_random_probe0.05"] = P["random_0.05"]["se_alpha"]
    r["best_schedule_alpha"] = order[0]
    for s, v in L.items():
        r[f"spearman100_{s}"] = v["points"][0]["spearman"]
        r[f"n070_{s}"] = v["signals_for_spearman_070"] if v["signals_for_spearman_070"] else float("inf")
    r["G8_order"] = " < ".join(sorted(L, key=lambda s: r[f"n070_{s}"]))
    rows.append(r)

with open(OUT / "c13g_cells.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader()
    for r in rows:
        w.writerow({k: (f"{v:.4g}" if isinstance(v, float) else v) for k, v in r.items()})
with open(OUT / "c13g_claims.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["claim", "cells", "hold", "fail", "inconclusive"])
    for k, v in claims.items():
        cnt = Counter(x[0] for x in v)
        w.writerow([k, len(v), cnt["hold"], cnt["fail"], cnt["inconclusive"]])
print(open(OUT / "c13g_claims.csv").read())
for k, v in claims.items():
    bad = [x for x in v if x[0] != "hold"]
    if bad:
        print("==", k, len(bad))
        for x in bad:
            print("  ", x[0], x[1])
print("G8 orders:", Counter(r["G8_order"] for r in rows).most_common())
# Added 2026-12-08 after the independent audit (finding M5): the same count with schemes that do not reach 0.70
# within 1,600 signals treated as tied (the rule above is unchanged).
tied = Counter()
for r in rows:
    reach = sorted((s for s in L if math.isfinite(r[f"n070_{s}"])), key=lambda s: r[f"n070_{s}"])
    rest = sorted(s for s in L if not math.isfinite(r[f"n070_{s}"]))
    tied[" < ".join(reach) + (" < {" + ", ".join(rest) + "}" if rest else "")] += 1
print("G8 distinct orderings:", len(Counter(r["G8_order"] for r in rows)), "| with non-reaching schemes tied:", len(tied))
