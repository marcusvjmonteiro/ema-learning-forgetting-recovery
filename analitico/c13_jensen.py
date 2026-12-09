"""C13 post hoc (2026-12-08, after the independent audit, finding I6): at the pilot cell, SE(alpha) from the inverse
of the mean per-history information versus the mean of the per-history inverses (Jensen gap), per scheme, at the
registered matched T. 2,000 histories per scheme, seed 20261216. Writes out/c13_jensen.csv."""
import csv, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import fim_m3 as F
rng = np.random.default_rng(20261216)
rows = []
for s in ("fixed", "jitter", "random", "twolag", "eventcont"):
    out = F.expected_info(s, F.T_MATCHED[s], 2000, rng, keep=False)
    inv_mean = np.linalg.inv(out["infos"].mean(0))[1, 1]
    vals, nsing = [], 0
    for I in out["infos"]:
        try:
            if np.linalg.cond(I) > 1e12:
                raise np.linalg.LinAlgError
            vals.append(np.linalg.inv(I)[1, 1])
        except np.linalg.LinAlgError:
            nsing += 1
    rows.append(dict(scheme=s, se_alpha_invmean=round(float(np.sqrt(inv_mean)), 4),
                     se_alpha_meaninv=round(float(np.sqrt(np.mean(vals))), 4), n_singular=nsing))
    print(rows[-1], flush=True)
with open(HERE / "out" / "c13_jensen.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
o1 = [r["scheme"] for r in sorted(rows, key=lambda r: r["se_alpha_invmean"])]
o2 = [r["scheme"] for r in sorted(rows, key=lambda r: r["se_alpha_meaninv"])]
print("order inv(mean I):", o1); print("order mean(inv I):", o2); print("same order:", o1 == o2)
