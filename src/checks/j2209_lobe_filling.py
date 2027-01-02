"""J2209 (2027-01-02): folded light curve and residuals of the best detached and lobe-filling models (same mesh, ntri 1500),
and best chi2 against T1. Each sector's depth and offset are fitted as in the response-surface runs.
Usage: .venv-phoebe/bin/python src/checks/j2209_lobe_filling.py OUT.png OUT.json
"""
import glob, json, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
from response_surface import depth_scale

B = "outputs/candidates/J220912.52+582025.0/J220912.52+582025.0_persector_design_"
def load(tag):
    zs = [dict(np.load(f)) for f in sorted(glob.glob(B + tag + "_r*.npz"))]
    C = np.concatenate([q["chi2"] for q in zs]); i = C.argmin()
    return zs[0], np.concatenate([q["model"] for q in zs])[i], np.concatenate([q["v"] for q in zs])[i], C[i], len(C)
def scaled(z, m):
    """data on the model's scale, and residuals in units of the pair's light, per sector"""
    d, r = np.zeros(len(m)), np.zeros(len(m))
    for s in np.unique(z["sector"]):
        k = z["sector"] == s; A = np.c_[np.ones(k.sum()), m[k]]
        a, b = np.linalg.lstsq(A / z["err"][k, None], z["flux"][k] / z["err"][k], rcond=None)[0]
        d[k] = (z["flux"][k] - a) / b; r[k] = (z["flux"][k] - a - b * m[k]) / z["err"][k]
    return d, r
def egg(q): return .49 * q ** (2 / 3) / (.6 * q ** (2 / 3) + np.log(1 + q ** (1 / 3)))

out, runs = {}, {"detached, eccentric, 3350 K": "adaptq_n1500", "cooler star fills lobe, 6800 K": "adaptsd2a_n1500",
    "hotter star fills lobe, 3350 K": "adaptsd1cool_n1500", "hotter star fills lobe, 5000 K": "adaptsd1t50_n1500",
    "hotter star fills lobe, 6800 K": "adaptsd1a_n1500", "hotter star fills lobe, 6800 K, second start": "adaptsd1m_n1500",
    "hotter star fills lobe, 6800 K, fixed limb darkening": "adaptsd1ld_n1500",
    "hotter star fills lobe, 10000 K": "adaptsd1hot_n1500", "hotter star fills lobe, 3350 K, ntri 5000": "adaptsd1c5_n5000",
    "hotter star fills lobe, 10000 K, ntri 5000": "adaptsd1h5_n5000"}
for name, tag in runs.items():
    z, m, v, c, n = load(tag); d, r = scaled(z, m)
    out[name] = dict(models=n, chi2=c, chi2_fixed_err=float(np.sum(r ** 2)), bins=len(r), depth=float(depth_scale(m, z)), v=v.tolist())
    if "sd1" in tag and len(v) >= 7:
        q, k = v[3], v[4]; r1 = egg(1 / q); out[name].update(r1=r1, r2=k * r1, fill2=k * r1 / egg(q))
    print(f"{name}: {c:.1f} ({n} models), check {np.sum(r**2):.1f}", {a: round(b, 3) for a, b in out[name].items() if a in ("depth", "r1", "r2", "fill2")})
json.dump(out, open(sys.argv[2], "w"), indent=1, default=float)

fig, ax = plt.subplots(3, 1, figsize=(7.5, 7.4), sharex=True, gridspec_kw=dict(height_ratios=[2, 1, 1]))
for name, color, a in (("detached, eccentric, 3350 K", "#eb6834", ax[1]), ("hotter star fills lobe, 3350 K", "#2a78d6", ax[2])):
    z, m, v, c, _ = load(runs[name]); d, r = scaled(z, m); ph = z["phase"]; o = np.argsort(ph)
    if a is ax[2]:
        ax[0].plot(ph, d, ".", ms=3, color="0.55", label="TESS, all sectors"); ax[0].plot(ph[o], m[o], color=color, lw=1.5, label="hotter star fills its lobe")
    a.plot(ph, r, ".", ms=3, color=color); a.axhline(0, color="0.3", lw=.8); a.set(ylim=(-5.5, 5.5), ylabel="residual (σ)")
    a.set_title({"d": "Detached", "h": "Hotter star fills its lobe"}[name[0]] + f": χ² {c:.0f} for {len(r)} bins", loc="left", fontsize=10)
ax[0].set(ylabel="flux of the pair"); ax[0].legend(frameon=False, fontsize=9); ax[2].set_xlabel("phase")
ax[0].set_title("J2209: a lobe-filling star removes the eclipse misfit", loc="left", fontsize=11)
for a in ax: a.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=170)
