"""Replay of the C13g reference designs WITHOUT the D1 pooling (and with alternative thresholds), to document which
cells D1 affected. Written 2026-12-08 after the independent audit (finding I1). Deterministic (designs use no random
numbers). Writes out/c13g_d1_replay.csv. Does not touch cell files or c13g_grid.py."""
import csv, sys, types
from pathlib import Path
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
src = (HERE / "c13g_grid.py").read_text().split("def redo_designs")[0]
src = src.replace('OUT = HERE / "out" / "c13g"; OUT.mkdir(parents=True, exist_ok=True)', "OUT = None")
POOL = "far = np.isfinite(GRID) & (d * GRID >= 9.2)"
INTR = "x_ > 0.05 and d * x_ < 9.2"
assert src.count(POOL) == 1 and src.count(INTR) == 1, "expected the threshold in exactly two places"
rows = []
# (label, pooling threshold, interior-support threshold on delta*u). "no_pooling" with no interior cap reproduces
# the code before both changes; "no_pooling_interior_9.2" isolates the interior rule alone.
VARIANTS = (("no_pooling", "1e9", "1e9"), ("no_pooling_interior_9.2", "1e9", "9.2"),
            ("pooling_7", "7.0", "7.0"), ("pooling_9.2", "9.2", "9.2"), ("pooling_12", "12.0", "12.0"))
for label, thp, thi in VARIANTS:
    m = types.ModuleType("g"); m.__file__ = str(HERE / "c13g_grid.py")
    code = src.replace(POOL, POOL.replace("9.2", thp)).replace(INTR, INTR.replace("9.2", thi))
    exec(compile(code, "c13g_grid_replay", "exec"), m.__dict__)
    for ci, (dd, k, b, a) in enumerate(m.CELLS):
        D = m.designs((b, a, dd, k))
        for nm in ("D", "Ds"):
            iu = D[nm]["interior_u_times_delta"]
            g3 = len(iu) == 1 and 0.8 <= iu[0] <= 1.25 and D[nm]["T8"]
            M = D[nm]["M"]
            import numpy as np
            sg, ld = np.linalg.slogdet(np.array(M))
            rows.append(dict(variant=label, cell=ci, delta_dt=dd, kappa=k, beta=b, alpha=a, criterion=nm,
                             T8=D[nm]["T8"], sens_ratio=D[nm]["max_sens"] / D[nm]["bound"],
                             logdet=round(float(ld), 6), n_support=len(D[nm]["u"]),
                             min_support_weight=min(D[nm]["w"]),
                             interior_u_delta=" ".join(f"{x:.4f}" for x in iu), G3_hold=g3))
        print(label, ci, flush=True)
with open(HERE / "out" / "c13g_d1_replay.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)
