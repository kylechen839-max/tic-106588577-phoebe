"""Posterior on the quadratic response surface, restricted to the sampled parameter range (it is not extrapolated).
PRIOR is Gaussian (name:mean:sigma); BFIX holds the depth scale (binary / total light) at a value (12-31).
usage: [SCALE=chi2_red, default 7.2 for J2312] [STEPS=4000] [PRIOR=q:0.40:0.01,...] [BFIX=0.89:0.03] response_surface_sample.py OUT.json design1.npz ..."""
import json, os, sys
import emcee, numpy as np
from response_surface import features, affine_resid, depth_scale, scale_penalty

SCALE = float(os.environ.get("SCALE", 7.2))
zs = [dict(np.load(f)) for f in sys.argv[2:]]
z = zs[0]; free = [str(p) for p in z["free"]]
V, F = (np.concatenate([q[k] for q in zs]) for k in ("v", "model"))
keep = np.concatenate([q["chi2"] for q in zs]) < float(os.environ.get("MAXCHI2", "inf"))   # as in response_surface.py
V, F = V[keep], F[keep]
c, h = 0.5 * (V.max(0) + V.min(0)), 0.5 * np.ptp(V, axis=0)
u = (V - c) / h
# stay where models exist: Mahalanobis distance within the largest sampled one
PRI = [(free.index(a), float(b), float(s)) for a, b, s in (t.split(":") for t in os.environ.get("PRIOR", "").split(",") if t)]
BF = [float(t) for t in os.environ.get("BFIX", "").split(":") if t]
Ci = np.linalg.inv(np.cov(u.T)); mu = u.mean(0)
lim = np.max(np.einsum("ij,jk,ik->i", u - mu, Ci, u - mu))
out = {}
for lab, quad in (("linear", False), ("quadratic", True)):
    B = np.linalg.lstsq(features(u, quad), F, rcond=None)[0]
    def chi2(x):   # includes the depth-scale limit when BMAX is set
        mod = (features(x[None], quad) @ B)[0]
        return float(np.sum(affine_resid(mod, z) ** 2)) + scale_penalty(mod, z) ** 2
    def lnp(x):
        if not (np.all(abs(x) < 1) and (x - mu) @ Ci @ (x - mu) < lim):
            return -np.inf
        ext = sum(((c[i] + h[i] * x[i] - m) / s) ** 2 for i, m, s in PRI)
        if BF:
            ext += ((depth_scale((features(x[None], quad) @ B)[0], z) - BF[0]) / BF[1]) ** 2
        return -0.5 * chi2(x) / SCALE - 0.5 * ext
    best = np.argsort([chi2(x) for x in u])[:32]
    s = emcee.EnsembleSampler(32, u.shape[1], lnp); s.run_mcmc(u[best], int(os.environ.get("STEPS", 4000)))
    ch = s.get_chain(discard=1000, flat=True)
    tau = s.get_autocorr_time(quiet=True).max()
    p = np.percentile(c + h * ch, [16, 50, 84], axis=0)
    hi = [float(np.mean(abs(ch[:, i]) > 0.9)) for i in range(len(h))]
    print(f"{lab}: acceptance {s.acceptance_fraction.mean():.2f}, tau {tau:.0f} steps, min chi2 + priors {-2 * SCALE * s.get_log_prob().max():.1f}")
    for i, q in enumerate(free):
        print(f"  {q:9s} {p[1, i]:.5f} +{p[2, i] - p[1, i]:.5f} -{p[1, i] - p[0, i]:.5f}  sampled {V[:, i].min():.5f}..{V[:, i].max():.5f}, near edge {hi[i]:.2f}")
    out[lab] = {"percentiles_16_50_84": dict(zip(free, p.T.tolist())), "near_edge_fraction": dict(zip(free, hi)), "tau": float(tau),
                "best": (c + h * s.get_chain(flat=True)[np.argmax(s.get_log_prob(flat=True))]).tolist()}
json.dump(out, open(sys.argv[1], "w"), indent=1)
