"""C13h: out-of-grid validation of the post hoc load summary (C13h_especificacao_validacao_carga.md, committed before
this script was run). For the 16 cells listed there, computes the scheme and probe-lag blocks exactly as
c13g_grid.run_cell (no designs, no Laplace). Usage: python3 -I analitico/c13h_validate.py <worker> <n_workers>.
Writes out/c13h/cell_XX.json; resume-safe."""
import json, sys
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import c13g_grid as G
OUT = HERE / "out" / "c13h"; OUT.mkdir(parents=True, exist_ok=True)
# (delta_dt, kappa, beta, alpha), drawn with default_rng(20261217) as described in the specification
CELLS = [(0.3264, 0.6521, 0.3225, 0.6421), (0.8143, 0.8384, 0.4349, 1.2794), (0.9008, 0.7626, -0.9053, 1.4395),
         (0.3573, 0.6578, -0.3900, 0.9299), (0.4505, 0.7997, -0.9850, 1.0398), (0.4202, 0.9926, -0.7415, 0.7472),
         (0.8080, 0.9848, -0.8533, 0.8523), (0.5599, 0.9828, -0.3690, 0.7841), (0.2757, 0.5485, -0.7640, 1.0781),
         (0.3440, 0.7432, 0.3066, 1.0796), (0.5549, 0.9644, -1.4165, 1.4211), (0.3942, 0.7965, -0.0146, 1.4725),
         (0.2707, 0.8070, -0.1250, 1.0015), (0.4688, 0.7974, -0.2161, 1.1978), (0.3896, 0.7532, 0.2888, 1.4968),
         (0.3560, 0.6762, -0.8897, 1.1653)]


def run(i):
    fp = OUT / f"cell_{i:02d}.json"
    if fp.exists():
        return
    dd, kappa, beta, alpha = CELLS[i]
    rng = np.random.default_rng(np.random.SeedSequence([20261218, i]))
    par = (beta, alpha, dd, kappa)
    out = dict(cell=i, delta_dt=dd, kappa=kappa, beta=beta, alpha=alpha, load=alpha * kappa / dd, schemes={}, probe={})
    for name, (base, u) in G.SCHEMES.items():
        T = G.calibrate(rng, base, u, par)
        out["schemes"][name] = G.scheme_block(rng, base, u, par, T)
    for base in ("fixed", "random"):
        T = G.calibrate(rng, base, 0.2, par)
        for u in G.PROBE_U:
            out["probe"][f"{base}_{u}"] = G.scheme_block(rng, base, u, par, T)
    json.dump(out, open(fp, "w"))
    print("done", i, flush=True)


if __name__ == "__main__":
    wk, nw = int(sys.argv[1]), int(sys.argv[2])
    for i in range(len(CELLS)):
        if i % nw == wk:
            run(i)
