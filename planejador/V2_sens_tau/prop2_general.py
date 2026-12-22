# Numerical check of the general form of Proposition 2 (baseline known):
# info for (alpha, log theta) = sum_m w_m g_m g_m^T, g_m = (S_m, alpha * D_m), S_m = sum K k(u), D_m = sum K dk/dlog(theta)
# claim: (I^-1)_11 = (1 + 1/CV^2)/W and |cor| = 1/sqrt(1+CV^2), W = sum w S^2, r = D/S, CV = sd_w(r)/|mean_w(r)|, weights w S^2
import numpy as np
rng = np.random.default_rng(7)
def kernels(name, u, th):
    if name == "exp":  k = np.exp(-th*u); dk = -th*u*np.exp(-th*u)                 # d/dlog(th)
    if name == "hyp":  k = 1/(1+th*u);    dk = -th*u/(1+th*u)**2
    return k, dk
for outcome in ["bernoulli", "gaussian"]:
    for kname in ["exp", "hyp"]:
        a, th, b = 1.2, 0.5, -0.4
        times = np.sort(rng.uniform(0, 100, 120)); occ = rng.uniform(size=120) < 0.4; K = occ & (rng.uniform(size=120) < 0.7)
        S = np.zeros(120); D = np.zeros(120)
        for m in range(120):
            prev = np.where((times < times[m]) & K)[0]; u = times[m] - times[prev]
            k, dk = kernels(kname, u, th); S[m] = k.sum(); D[m] = dk.sum()
        eta = b + a*S
        w = (lambda p: p*(1-p))(1/(1+np.exp(-eta))) if outcome == "bernoulli" else np.full(120, 1/0.8**2)
        G = np.vstack([S, a*D]).T; I = (G*w[:, None]).T @ G
        Ii = np.linalg.inv(I); cor = Ii[0,1]/np.sqrt(Ii[0,0]*Ii[1,1])
        keep = S > 0; ww = (w*S**2)[keep]; r = (D/np.where(S>0,S,1))[keep]
        W = ww.sum(); mr = (ww*r).sum()/W; vr = (ww*(r-mr)**2).sum()/W; CV = np.sqrt(vr)/abs(mr)
        print(f"{outcome:9s} {kname}: SE2 exact {Ii[0,0]:.6f} formula {(1+1/CV**2)/W:.6f} | |cor| exact {abs(cor):.6f} formula {1/np.sqrt(1+CV**2):.6f}")
