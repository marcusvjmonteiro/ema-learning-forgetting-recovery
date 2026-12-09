"""Automatic check of the numbers in secao_identificacao.md §5-§6 against analitico/out/ (2026-12-08, after the
independent audit). Prints OK/FAIL per item; exit code 1 if any FAIL."""
import csv, contextlib, io, json, math, runpy, statistics as st, sys
from pathlib import Path
HERE = Path(__file__).resolve().parent; OUT = HERE / "out"
with contextlib.redirect_stdout(io.StringIO()):
    ns = runpy.run_path(str(HERE / "c13g_summary.py"))
claims, cells = ns["claims"], ns["cells"]
C = list(csv.DictReader(open(OUT / "c13g_cells.csv")))
fails = 0


def chk(name, cond, got=""):
    global fails
    print(("OK   " if cond else "FAIL ") + name + (f"  [{got}]" if got != "" else ""))
    fails += (not cond)


cnt = {k: tuple(sum(v[0] == x for v in vs) for x in ("hold", "fail", "inconclusive")) for k, vs in claims.items()}
exp = dict(G1=(81, 0, 0), G2a=(81, 0, 0), G2b=(72, 8, 1), G2c=(65, 16, 0), G3_D=(81, 0, 0), G3_Ds=(81, 0, 0),
           G4=(81, 0, 0), G5=(69, 12, 0), G6a=(66, 0, 15), G6b=(78, 1, 2), G7=(58, 16, 7))
for k, e in exp.items():
    chk(f"table {k} = {e}", cnt[k] == e, cnt[k])
load = [c["alpha"] * c["kappa"] / c["delta_dt"] for c in cells]
strict = [i for k in ("G2b", "G2c", "G6b", "G7") for i, v in enumerate(claims[k]) if v[0] == "fail"]
chk("41 strict failures of G2b/G2c/G6b/G7", len(strict) == 41, len(strict))
chk("min load among them = 2.0", abs(min(load[i] for i in strict) - 2.0) < 1e-9, min(load[i] for i in strict))
lo = [i for i, l in enumerate(load) if l < 2]; hi = [i for i, l in enumerate(load) if l >= 2]
chk("54 cells load<2, 27 load>=2", (len(lo), len(hi)) == (54, 27), (len(lo), len(hi)))
chk("largest load below 2 = 1.6", abs(max(load[i] for i in lo) - 1.6) < 1e-9, max(load[i] for i in lo))
h = tuple(sum(claims[k][i][0] == "hold" for i in hi) for k in ("G2b", "G2c", "G7"))
chk("holds at load>=2: G2b 18, G2c 11, G7 8", h == (18, 11, 8), h)
J = {(c["delta_dt"], c["kappa"], c["beta"], c["alpha"]): c for c in cells}
wf = [c["schemes"]["eventcont"]["W"] / c["schemes"]["fixed"]["W"] for i, c in enumerate(cells) if claims["G2b"][i][0] == "fail"]
cf = [c["schemes"]["eventcont"]["cv"] / c["schemes"]["fixed"]["cv"] for i, c in enumerate(cells) if claims["G2b"][i][0] == "fail"]
wh = [c["schemes"]["eventcont"]["W"] / c["schemes"]["fixed"]["W"] for i, c in enumerate(cells) if claims["G2b"][i][0] == "hold"]
chk("W ratio in G2b failures 0.20-0.79, median 0.42", (round(min(wf), 2), round(max(wf), 2), round(st.median(wf), 2)) == (0.20, 0.79, 0.42), (min(wf), max(wf), st.median(wf)))
chk("W ratio in holds: median 3.8, min 0.13", (round(st.median(wh), 1), round(min(wh), 2)) == (3.8, 0.13), (st.median(wh), min(wh)))
chk("CV ratio in G2b failures 1.06-2.10", (round(min(cf), 2), round(max(cf), 2)) == (1.06, 2.10), (min(cf), max(cf)))
g5 = [i for i, v in enumerate(claims["G5"]) if v[0] == "fail"]
g5lo = [i for i in g5 if load[i] <= 0.7 + 1e-9]; g5hi = [i for i in g5 if load[i] >= 4.2 - 1e-9]
chk("G5 failures: 9 at load<=0.7 (beta<=-0.5) + 3 at load>=4.2", (len(g5lo), len(g5hi), len(g5)) == (9, 3, 12)
    and all(cells[i]["beta"] <= -0.5 for i in g5lo), (len(g5lo), len(g5hi), len(g5)))
mid = [i for i, l in enumerate(load) if 0.7 + 1e-9 < l < 4.2 - 1e-9]
chk("51 intermediate cells, no G5 failure", len(mid) == 51 and not any(i in g5 for i in mid), len(mid))
eff = {int(r["cell"]): float(r["max_D_eff"]) for r in C}
chk("G5 D-eff 0.52-0.98 (low) and 0.45-0.79 (high)",
    (round(min(eff[i] for i in g5lo), 2), round(max(eff[i] for i in g5lo), 2), round(min(eff[i] for i in g5hi), 2), round(max(eff[i] for i in g5hi), 2)) == (0.52, 0.98, 0.45, 0.79))
f = lambda r, k: float(r[k])
L2 = [r for r in C if f(r, "alpha") * f(r, "kappa") / f(r, "delta_dt") < 2]
reach = {s: sum(math.isfinite(f(r, "n070_" + s)) for r in L2) for s in ("random+probe0.05", "random", "eventcont", "fixed")}
chk("G8 reach at load<2: 54/46/47/13", tuple(reach.values()) == (54, 46, 47, 13), reach)
med = st.median(f(r, "n070_random+probe0.05") for r in L2)
chk("median random+probe ≈ 290", abs(med - 290) <= 5, med)
both = [r for r in C if math.isfinite(f(r, "n070_fixed")) and math.isfinite(f(r, "n070_random+probe0.05"))]
rat = [f(r, "n070_fixed") / f(r, "n070_random+probe0.05") for r in both]
chk("21 cells both reach; ratio median 3.8, range 1.2-11.5", (len(both), round(st.median(rat), 1), round(min(rat), 1), round(max(rat), 1)) == (21, 3.8, 1.2, 11.5))
none = [r for r in C if not any(math.isfinite(f(r, "n070_" + s)) for s in ("fixed", "jitter", "random", "twolag", "eventcont", "random+probe0.05"))]
nl = sorted(f(r, "alpha") * f(r, "kappa") / f(r, "delta_dt") for r in none)
chk("4 cells reach nothing, load 3.0-6.0", (len(none), nl[0], nl[-1]) == (4, 3.0, 6.0), nl)
c17 = json.load(open(OUT / "c13g" / "cell_17.json"))["schemes"]
chk("cell 17 W = 8.7 vs 1.8", (round(c17["fixed"]["W"], 1), round(c17["eventcont"]["W"], 1)) == (8.7, 1.8))
ce = list(csv.DictReader(open(OUT / "c13g_ceiling.csv")))[17]
chk("cell 17 mean p 0.96 fixed, 0.99 eventcont", (round(float(ce["mean_p_fixed"]), 2), round(float(ce["mean_p_eventcont"]), 2)) == (0.96, 0.99))
ex = {r["method"]: float(r["signals"]) for r in csv.DictReader(open(OUT / "c15_extrapolated.csv")) if r["scheme"] == "fixed"}
chk("C15 fixed: ≈1,960 and ≈1,770", abs(ex["spearman070_loglinear_last_two"] - 1960) < 20 and abs(ex["fisher_se_eq_tau_inverse_sqrt_n"] - 1770) < 20, ex)
cur = {r["scheme"]: r for r in csv.DictReader(open(OUT / "c15_curves.csv")) if r["T_reg"] and abs(float(r["signals"]) - 100) < 5}
chk("C15 fixed Spearman at 100 = 0.37", round(float(cur["fixed"]["spearman"]), 2) == 0.37)
fr = [float(r["min_eig"]) for r in csv.DictReader(open(OUT / "c13g_fullrank.csv"))]
chk("full 3x3 rank: min eigenvalue > 1e-10", min(fr) > 1e-10, min(fr))
print("ALL OK" if not fails else f"{fails} FAIL"); sys.exit(1 if fails else 0)
