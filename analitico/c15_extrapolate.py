"""C15 post hoc (2026-12-08, after the independent audit, finding C3). No new simulation: for each scheme whose
budget in out/c15_needed.csv is nan, extrapolate (a) Spearman 0.70 log-linearly in signals from the last two
budgets of out/c15_curves.csv and (b) Fisher SE(alpha) = tau_alpha = 0.25 by SE proportional to 1/sqrt(n) from the
last budget. Writes out/c15_extrapolated.csv."""
import csv, math
from pathlib import Path
HERE = Path(__file__).resolve().parent
TAU_A = 0.25
need = {r["scheme"]: r for r in csv.DictReader(open(HERE / "out" / "c15_needed.csv"))}
curves = {}
for r in csv.DictReader(open(HERE / "out" / "c15_curves.csv")):
    curves.setdefault(r["scheme"], []).append(r)
rows = []
for s, r in need.items():
    pts = sorted(curves[s], key=lambda x: float(x["signals"]))
    (n1, y1), (n2, y2) = [(float(p["signals"]), float(p["spearman"])) for p in pts[-2:]]
    if r["signals_for_spearman_070"] == "nan":
        n = math.exp(math.log(n1) + (0.70 - y1) / (y2 - y1) * (math.log(n2) - math.log(n1)))
        rows.append(dict(scheme=s, method="spearman070_loglinear_last_two", signals=round(n, 1)))
    if r["signals_for_fisher_se_eq_tau"] == "nan":
        se = float(pts[-1]["se_alpha_fisher"])
        rows.append(dict(scheme=s, method="fisher_se_eq_tau_inverse_sqrt_n", signals=round(n2 * (se / TAU_A) ** 2, 1)))
with open(HERE / "out" / "c15_extrapolated.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["scheme", "method", "signals"]); w.writeheader(); w.writerows(rows)
for x in rows:
    print(x)
