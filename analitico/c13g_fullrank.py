"""C13g post hoc full-rank check (2026-12-08, after the independent audit, finding C1). No new simulation: reads the
committed cell files and reports, per schedule, the smallest eigenvalue, condition number and det/(product of the
diagonal) of the full 3x3 per-signal information for (beta, alpha, log delta). Writes out/c13g_fullrank.csv."""
import csv, glob, json
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
rows = []
for fp in sorted(glob.glob(str(HERE / "out" / "c13g" / "cell_*.json"))):
    c = json.load(open(fp))
    for grp in ("schemes", "probe"):
        for name, blk in c[grp].items():
            I = np.array(blk["I_per_signal"]); ev = np.linalg.eigvalsh(I)
            rows.append(dict(cell=c["cell"], delta_dt=c["delta_dt"], kappa=c["kappa"], beta=c["beta"], alpha=c["alpha"],
                             schedule=name if grp == "schemes" else "probe_" + name, min_eig=float(ev[0]),
                             cond=float(ev[-1] / ev[0]), det_ratio=float(np.linalg.det(I) / np.prod(np.diag(I)))))
with open(HERE / "out" / "c13g_fullrank.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
m = min(rows, key=lambda r: r["min_eig"]); c = max(rows, key=lambda r: r["cond"])
print(len(rows), "schedules; smallest min_eig %.3e (cell %d, %s); largest cond %.3e (cell %d, %s); smallest det_ratio %.3e"
      % (m["min_eig"], m["cell"], m["schedule"], c["cond"], c["cell"], c["schedule"], min(r["det_ratio"] for r in rows)))
