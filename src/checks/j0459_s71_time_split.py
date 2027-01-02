"""J0459: why does sector 71 carry most of the misfit? Residuals of the adopted model (12-31, ntri 5000), time-resolved.

usage: j0459_s71_time_split.py OUT.png OUT.json
For each sector and each orbital cycle: median residual in 0.1-phase bins, and how much of the per-bin chi2 survives when
a free constant and slope (in time) are removed per orbital cycle."""
import glob, json, sys
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "pipeline"))
import run_phoebe_candidate as rpc

N = "J045912.77+165543.8"; D = Path(__file__).resolve().parents[2] / "outputs/candidates" / N
zs = [dict(np.load(f)) for f in sorted(glob.glob(str(D / f"{N}_persector_design_adaptc_n5000_r*.npz")))]
z = zs[0]; C = np.concatenate([q["chi2"] for q in zs]); m = np.concatenate([q["model"] for q in zs])[C.argmin()]
_, eph, *_ = rpc.load_inputs(N)
t0, P = eph["t0"], eph["period"]
raw = np.genfromtxt(D / "ffi" / f"{N}_raw.txt"); raw = raw[np.isfinite(raw).all(1)]
ph = rpc.phase_values(raw[:, 0], t0, P); cyc = np.round((raw[:, 0] - t0) / P - ph).astype(int)
secs = np.unique(z["sector"]); out = {"period": P}
fig, ax = plt.subplots(1, len(secs), figsize=(4.2 * len(secs), 6), sharey=False)
for a, s in zip(ax, secs):
    k = z["sector"] == s; A = np.c_[np.ones(k.sum()), m[k]] / z["err"][k, None]
    c = np.linalg.lstsq(A, z["flux"][k] / z["err"][k], rcond=None)[0]
    o = np.argsort(z["phase"][k]); pm, fm = z["phase"][k][o], (c[0] + c[1] * m[k])[o]
    r = raw[:, 3] == s; res = raw[r, 1] - np.interp(ph[r], pm, fm); cy = cyc[r]; p = ph[r]; t = raw[r, 0]
    B = np.linspace(z["phase"].min(), z["phase"].max(), 21); mid = 0.5 * (B[1:] + B[:-1]); rows = []
    for c_ in np.unique(cy):
        q = cy == c_; v = np.array([np.median(res[q & (p >= l) & (p < h)]) if (q & (p >= l) & (p < h)).sum() > 3 else np.nan for l, h in zip(B, B[1:])])
        if np.isfinite(v).sum() < 8: continue
        a.plot(mid, 1e3 * v + 4 * len(rows) * (3 if s > 1000 else 1), ".-", ms=4); rows.append(v)
    rows = np.array(rows); mean = np.nanmean(rows, 0)
    # repeatable part (mean over cycles) against the cycle-to-cycle scatter
    sc = np.nanmedian(np.nanstd(rows, 0, ddof=1)) if len(rows) > 1 else np.nan
    out[str(int(s))] = {"cycles": len(rows), "points": int(r.sum()), "rms_mean_residual_ppm": float(1e6 * np.nanstd(mean)),
                        "cycle_scatter_ppm": float(1e6 * sc), "expected_from_scatter_ppm": float(1e6 * sc / np.sqrt(len(rows)))}
    # baseline per cycle removed (linear in time), refolded on the model bins
    rr = res.copy()
    for c_ in np.unique(cy):
        q = cy == c_
        if q.sum() > 20: rr[q] -= np.polyval(np.polyfit(t[q] - t[q].mean(), res[q], 1), t[q] - t[q].mean())
    for lab, x in (("as is", res), ("linear baseline per cycle removed", rr)):
        b = [np.median(x[abs(p - u) < 0.0025]) if (abs(p - u) < 0.0025).sum() > 2 else np.nan for u in pm]
        e = z["err"][k][o]; out[str(int(s))][lab] = float(np.nansum((np.array(b) / e) ** 2))
    # which period describes the residuals best: the orbit or something else (1 d = Earth's scattered light)?
    w = 1 / max(1e-9, np.std(res)) ; best = []
    pers = np.linspace(0.85, 1.25, 161)
    def sse(per, nh=2):
        th = 2 * np.pi * (t - t.mean()) / per
        X = np.c_[np.ones(len(t)), t - t.mean(), *[f(h * th) for h in range(1, nh + 1) for f in (np.sin, np.cos)]]
        g = abs(res - np.median(res)) < 5 * 1.4826 * np.median(abs(res - np.median(res)))
        X, y = X[g], res[g]; return float(((y - X @ np.linalg.lstsq(X, y, rcond=None)[0]) ** 2).sum())
    v = np.array([sse(q) for q in pers]); th0 = np.array([sse(P), sse(1.0), v.min()])
    flat = sse(1e6)
    out[str(int(s))]["residual_variance_removed"] = {"orbital period": 1 - th0[0] / flat, "1.000 d": 1 - th0[1] / flat,
                                                      f"best {pers[v.argmin()]:.3f} d": 1 - th0[2] / flat}
    # chi2 on the model's bins once a two-harmonic signal of a given period is removed (0.9 and 1.1 d are controls)
    for per in (0.9, 1.0, 1.1):
        th = 2 * np.pi * (t - t.mean()) / per
        X = np.c_[np.ones(len(t)), t - t.mean(), *[f(h * th) for h in (1, 2) for f in (np.sin, np.cos)]]
        g = abs(res - np.median(res)) < 5 * 1.4826 * np.median(abs(res - np.median(res)))
        x = res - X @ np.linalg.lstsq(X[g], res[g], rcond=None)[0]
        b = [np.median(x[abs(p - u) < 0.0025]) if (abs(p - u) < 0.0025).sum() > 2 else np.nan for u in pm]
        out[str(int(s))][f"{per:.1f} d signal removed"] = float(np.nansum((np.array(b) / z["err"][k][o]) ** 2))
    a.set_title(f"S{int(s)}: {len(rows)} cycles"); a.set_xlabel("orbital phase"); [a.axvline(q, color="0.8", zorder=0) for q in (0, 0.5)]
ax[0].set_ylabel("flux − model (10⁻³), cycles offset")
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=150); json.dump(out, open(sys.argv[2], "w"), indent=1); print(json.dumps(out, indent=1))
