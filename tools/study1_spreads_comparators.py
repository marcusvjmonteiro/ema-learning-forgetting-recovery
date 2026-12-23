# Supplement of the preprint (v1, 2026-12-23), Tables S6 and S7: Study 1 criteria for the between-person
# spreads (arm 2, converged fits by the Amendment 1 rule) and the estimates of the descriptive comparators
# C2 (lag-1) and C3 (three free lags). Reads results/pilot/*.csv. Run: python3 -I tools/study1_spreads_comparators.py
import csv, glob, statistics as st
rows = []
for f in sorted(glob.glob("results/pilot/*.csv")):
    with open(f) as fh:
        rows += list(csv.DictReader(fh))
pop = [r for r in rows if r["arm"] == "arm2" and r["method"] == "M3" and r["level"] == "population" and r["converged_loc"] == "TRUE"]
print("Table S6 (arm 2, converged fits)")
for e in ["tau_alpha", "tau_logdelta", "tau_beta", "rho"]:
    sel = [r for r in pop if r["estimand"] == e]; n = len(sel)
    t = float(sel[0]["truth"]); est = [float(r["estimate"]) for r in sel]
    c = st.mean(int(r["covered"]) for r in sel)
    bias = (st.mean(est) - t) / t if t else st.mean(est) - t
    bias_se = st.stdev(est) / n ** .5 / (t if t else 1)
    print(f"{e}: n={n} truth={t} {'rel_bias' if t else 'abs_bias'}={bias:.4f} (mcse {bias_se:.4f}) coverage={c:.3f} (mcse {(c*(1-c)/n)**.5:.3f})")
print("Table S7 (all fits)")
for m in ["C2", "C3"]:
    for arm in ["arm1", "arm2"]:
        sel = [r for r in rows if r["arm"] == arm and r["method"] == m and r["level"] == "population"]
        for e in sorted(set(r["estimand"] for r in sel)):
            v = [float(r["estimate"]) for r in sel if r["estimand"] == e]
            print(f"{m} {arm} {e}: {st.mean(v):.3f} (mcse {st.stdev(v)/len(v)**.5:.3f}), n={len(v)}")
