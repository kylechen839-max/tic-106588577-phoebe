"""Optimum of the quadratic response surface with each TESS sector left out in turn (a check on systematics; no new models).
usage: [MAXCHI2=...] surface_leave_one_out.py OUT.json design*.npz
"""
import json
import os
import sys

import numpy as np
from scipy.optimize import least_squares

from response_surface import affine_resid, features, scale_penalty

zs = [dict(np.load(f)) for f in sys.argv[2:]]
z = zs[0]
free = [str(p) for p in z["free"]]
V, F, C = (np.concatenate([q[k] for q in zs]) for k in ("v", "model", "chi2"))
g = C < float(os.environ.get("MAXCHI2", "inf"))
V, F = V[g], F[g]
c, h = V.mean(0), np.ptp(V, axis=0) / 2
B = np.linalg.lstsq(features((V - c) / h, True), F, rcond=None)[0]
out = {}
for s in [None, *np.unique(z["sector"])]:
    m = z["sector"] != s if s is not None else np.ones(len(z["sector"]), bool)
    zz = {k: z[k][m] for k in ("sector", "flux", "err")}
    def fun(x):   # with the depth-scale limit when BMAX is set (response_surface.py)
        mod = (features(x[None], True) @ B)[0][m]
        return np.append(affine_resid(mod, zz), scale_penalty(mod, zz))
    r = least_squares(fun, np.zeros(len(free)), bounds=(-1.3, 1.3))
    v = c + h * r.x
    dof = m.sum() - len(free) - 2 * len(np.unique(zz["sector"]))
    lab = "all" if s is None else f"without S{int(s)}"
    out[lab] = {"chi2_red": 2 * r.cost / dof, "n_bins": int(m.sum()), "v": dict(zip(free, v.tolist()))}
    print(f"{lab:12s} bins {m.sum():5d} chi2_red {2 * r.cost / dof:6.2f}  " + ", ".join(f"{p} {a:.4g}" for p, a in zip(free, v)))
json.dump(out, open(sys.argv[1], "w"), indent=1)
