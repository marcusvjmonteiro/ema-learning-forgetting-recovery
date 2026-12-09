# Independent recomputation (no R) of the Study 2b headline numbers from the raw per-fit CSVs in ./data.
# Run: python3 -I check_independente.py   (from planejador/V5_study2b). Unconditional = non-converged (location rule) counted as 0.
import csv, glob, math, statistics as st
tf = lambda x: str(x).upper() == "TRUE"
for s in ("fixed", "random"):
    sp, loc, strict = [], [], []
    for f in sorted(glob.glob(f"data/{s}_rep*.csv")):
        R = list(csv.DictReader(open(f)))
        a = [r for r in R if r["estimand"] == "alpha_spearman"][0]
        loc.append(tf(R[0]["converged_loc"])); strict.append(tf(R[0]["converged"]))
        sp.append(float(a["estimate"]) if a["estimate"] not in ("", "NA") else float("nan"))
    n = len(sp)
    unc = [v if (c and not math.isnan(v)) else 0.0 for v, c in zip(sp, loc)]
    con = [v for v, c in zip(sp, loc) if c and not math.isnan(v)]
    m = lambda x: (st.mean(x), st.stdev(x) / math.sqrt(len(x)))
    print(s, "n", n, "loc", sum(loc) / n, "strict", sum(strict) / n,
          "unconditional %.4f (MCSE %.4f)" % m(unc), "converged %.4f (%.4f) n=%d" % (*m(con), len(con)))
