"""Profile of a parameter on the quadratic response surface: optimum of the others at fixed values of one parameter.
usage: [MAXCHI2=...] surface_profile.py PARAM V1,V2,... OUT.npy design*.npz   (OUT.npy: rows usable with --design-points)
"""
import os
import sys

import numpy as np
from scipy.optimize import least_squares

from response_surface import affine_resid, features

par, vals, out = sys.argv[1], [float(x) for x in sys.argv[2].split(",")], sys.argv[3]
zs = [dict(np.load(f)) for f in sys.argv[4:]]
z = zs[0]
free = [str(p) for p in z["free"]]
i = free.index(par)
V, F, C = (np.concatenate([q[k] for q in zs]) for k in ("v", "model", "chi2"))
g = C < float(os.environ.get("MAXCHI2", "inf"))
V, F = V[g], F[g]
c, h = V.mean(0), np.ptp(V, axis=0) / 2
B = np.linalg.lstsq(features((V - c) / h, True), F, rcond=None)[0]
rows = []
print(f"{g.sum()} models; {free}")
for x0 in vals:
    full = lambda x: np.insert(x, i, (x0 - c[i]) / h[i])
    r = least_squares(lambda x: affine_resid((features(full(x)[None], True) @ B)[0], z), np.zeros(len(free) - 1),
                      bounds=(-1.5, 1.5))
    rows.append(c + h * full(r.x))
    print(f"{par} {x0:g}: surface chi2 {2 * r.cost:.1f}  " + ", ".join(f"{p} {a:.5g}" for p, a in zip(free, rows[-1])))
np.save(out, np.array(rows))
