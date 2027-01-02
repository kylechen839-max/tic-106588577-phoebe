"""How much of each sector's chi2 comes from a small timing offset of that sector? Uses the saved best model of a design.

usage: sector_shift_gain.py design1.npz ...   (shift = minutes the sector's eclipses come after the model's; PERIOD=days)
The model of every sector is interpolated in phase, shifted, and refitted with its own scale and offset."""
import os, sys
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar
P = float(os.environ["PERIOD"])
zs = [dict(np.load(f)) for f in sys.argv[1:]]; z = zs[0]
C = np.concatenate([q["chi2"] for q in zs]); m = np.concatenate([q["model"] for q in zs])[C.argmin()]
tot = np.zeros(2)
for s in np.unique(z["sector"]):
    k = z["sector"] == s; o = np.argsort(z["phase"][k]); p, f, e, y = (v[k][o] for v in (z["phase"], z["flux"], z["err"], m))
    sp = CubicSpline(p, y)
    def c(dt, full=False):
        w = np.clip(p - dt / 1440 / P, p[0], p[-1]); A = np.c_[np.ones(len(p)), sp(w)] / e[:, None]
        r = f / e - A @ np.linalg.lstsq(A, f / e, rcond=None)[0]
        return r if full else float(r @ r)
    b = minimize_scalar(c, bounds=(-15, 15), method="bounded", options={"xatol": 1e-3})
    h = 0.5; sig = np.sqrt(2 * h * h / max(c(b.x + h) + c(b.x - h) - 2 * b.fun, 1e-9) * b.fun / (len(p) - 3))
    e_ = abs(p) < 0.09
    print(f"S{int(s)}: shift {b.x:+.2f} ± {sig:.2f} min, chi2 {c(0):.1f} -> {b.fun:.1f} ({len(p)} bins; phases |p|<0.09: {(c(b.x, True)[e_]**2).sum():.1f} in {e_.sum()})")
    tot += c(0), b.fun
print("total", tot.round(1))
