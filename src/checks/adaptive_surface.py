"""Adaptive response-surface sampling of a per-sector fit: rounds of real PHOEBE models, each drawn around the optimum
that the previous rounds predict, so the sampled region follows the chi2 valley and the mesh noise averages out.

usage: adaptive_surface.py STAR NTRI DEADLINE_HHMM(UTC today) [BATCH] [MAX_MODELS]
Output: <des>_persector_design_adapt_n<ntri>_r<round>.npz (all rounds are reused on a restart), then run
response_surface.py and response_surface_sample.py on them.
Each round: weighted surface (linear, then quadratic once there are enough models) on the low-chi2 models, optimum
within a trust radius of the 8 best models that shrinks when a round's median chi2 is worse than the last one's; points = Gaussian around it with
1.8 x the posterior covariance (chi2_red-scaled, widths capped by the trust radius).
"""
import datetime as dt
import glob
import json
import subprocess
import sys
from pathlib import Path

import numpy as np

from scipy.optimize import least_squares

from response_surface import affine_resid, features

ROOT = Path(__file__).resolve().parents[2]
BOX = {"incl": 0.8, "dt0": 0.0004, "rsum": 0.004, "k": 0.012, "teffratio": 0.008, "ecosw": 0.0005, "esinw": 0.006,
       "q": 0.03, "alb2": 0.08}
SCALE = {"J1419": 0.3}   # narrower eclipses: the full box reaches chi2 1430 -> 2500-3700 (12-27)
# designation, raw suffix, adopted fit, chi2_red, fitter options (as in tierA_mesh_noise.sh)
STARS = {
    "J0739": ("J073937.23-363011.8", "raw", "persectorffi_gteff2", "--teff 13856 --distortion roche --fit-q"),
    "J2218": ("J221843.61+544715.0", "raw", "persectorffi_albs_final",
              "--teff 9500 --distortion roche --fit-q --fit-alb secondary --no-smear --ld 0.35 --ld1 0.35 --ld2 0.5 "
              "--sector-dt 16=11.7 --sector-dt 17=10.9"),
    "J2209": ("J220912.52+582025.0", "raw_noS17", "persectorffi6_ld07_ecc_final",
              "--teff 3350 --q 0.9465 --ld 0.7 --distortion roche --eccentric"),
    # as J2209 with the mass ratio free (12-29); starts from the best q-fixed model, whose rounds are reused as r00
    "J2209q": ("J220912.52+582025.0", "raw_noS17", "surface_interim",
               "--teff 3350 --q 0.9465 --ld 0.7 --distortion roche --eccentric --fit-q"),
    "J0459": ("J045912.77+165543.8", "raw", "persectorffi3_ecc", "--teff 13966 --distortion roche --fit-q --eccentric"),
    "J1419": ("J141909.42-565518.1", "raw_localbase3", "persectorffi_lb3_pc_ld025",
              "--teff 10875 --q 0.8 --ld 0.25 --distortion sphere --eccentric --period 16.6338312"),
}


def lobe_fill(free, v, q0):
    """larger of R1, R2 over its Roche-lobe radius at periastron (Eggleton 1983); PHOEBE fails above ~1.01"""
    d = dict(zip(free, v))
    q, e = d.get("q", q0), np.hypot(d.get("ecosw", 0), d.get("esinw", 0))
    rl = lambda x: 0.49 * x ** (2 / 3) / (0.6 * x ** (2 / 3) + np.log(1 + x ** (1 / 3))) * (1 - e)
    r1 = d["rsum"] / (1 + d["k"])
    return max(r1 / rl(1 / q), r1 * d["k"] / rl(q))


def load(pattern):
    zs = [dict(np.load(f)) for f in sorted(glob.glob(pattern))]
    if not zs:
        return None, None, None, None
    return zs[0], *(np.concatenate([z[k] for z in zs]) for k in ("v", "model", "chi2"))


def main():
    star, ntri, hhmm = sys.argv[1:4]
    batch = int(sys.argv[4]) if len(sys.argv) > 4 else 14
    nmax = int(sys.argv[5]) if len(sys.argv) > 5 else 10**6
    des, raw, fit, opts = STARS[star]
    d = ROOT / "outputs" / "candidates" / des
    start = json.load(open(d / f"{des}_persector_{fit}.json"))
    free, center = start["params"], np.array(start["v"])
    roche = "--distortion roche" in opts
    q0 = float(opts.split("--q ")[1].split()[0]) if "--q " in opts else 0.8
    box = np.array([BOX[p] for p in free]) * SCALE.get(star, 1)
    end = dt.datetime.now(dt.timezone.utc).replace(hour=int(hhmm[:2]), minute=int(hhmm[2:]), second=0)
    tag = "adaptq" if star.endswith("q") else "adapt"
    pat = str(d / f"{des}_persector_design_{tag}_n{ntri}_r*.npz")
    rnd = len(glob.glob(pat))
    trust, last_med = 1.0, np.inf
    while (left := (end - dt.datetime.now(dt.timezone.utc)).total_seconds()) > 120:
        z, V, F, C = load(pat)
        n = 0 if V is None else len(V)
        if n >= nmax:
            break
        rng = np.random.default_rng(1000 + rnd)
        if n < 2 * len(free) + 4:   # first round(s): box around the adopted fit, which is the first model
            pts = center + box * rng.uniform(-1, 1, (max(batch, 2 * len(free) + 4), len(free)))
            if n == 0:
                pts[0] = center
        else:
            # weighted surface around the low-chi2 models, optimum bounded by a trust radius (in box units)
            nf = len(free)
            g = np.argsort(C)[:min(90, max(2 * nf + 6, 2 * n // 3))]
            w = np.exp(-(C[g] - C[g[0]]) / (2 * max(np.median(C[g[:nf + 4]]) - C[g[0]], 20)))
            w = np.maximum(w, 0.05)
            mid = np.average(V[g], axis=0, weights=w)
            u = (V[g] - mid) / box
            quad = np.sum(w > 0.1) > 1.4 * (nf + 1) * (nf + 2) / 2
            B = np.linalg.lstsq(features(u, quad) * w[:, None], F[g] * w[:, None], rcond=None)[0]
            a = (V[g[:8]].mean(0) - mid) / box   # step from the mean of the 8 best models, not from the lagging average
            fill = lambda x: lobe_fill(free, mid + box * x, q0) if roche else 0.0
            res = least_squares(lambda x: np.append(affine_resid((features(x[None], quad) @ B)[0], z),
                                                    2e4 * max(0.0, fill(x) - 1.005)), a,
                                bounds=(a - trust, a + trust))
            x = xc = res.x
            dof = F.shape[1] - nf - 2 * len(np.unique(z["sector"]))
            jac = res.jac[:-1]
            cov = np.linalg.inv(jac.T @ jac / max(1, 2 * res.cost / dof) + np.eye(nf) / min(trust, 0.6)**2)
            cand = rng.multivariate_normal(xc, 1.8**2 * cov, 400)
            cand = [x for x in cand if fill(x) < 1.007][:batch - 1]
            pts = mid + box * np.array([xc, *cand])
            print(f"round {rnd}: {n} models, lobe fill {fill(x):.3f}, best {C.min():.1f}, trust {trust:.2f}, {'quadratic' if quad else 'linear'} optimum "
                  + ", ".join(f"{p} {a:.5g}" for p, a in zip(free, mid + box * x)), flush=True)
        pf = d / f"{des}_design_points_{tag}_n{ntri}_r{rnd:02d}.npy"
        np.save(pf, pts)
        cmd = [str(ROOT / ".venv-phoebe/bin/python"), str(ROOT / "src/pipeline/fit_per_sector_dilution.py"),
               "--designation", des, "--raw", str(d / "ffi" / f"{des}_{raw}.txt"),
               "--start-from", str(d / f"{des}_persector_{fit}.json"), "--ntri", ntri, *opts.split(),
               "--design-points", f"{pf}:0:1", "--tag", f"_{tag}_n{ntri}_r{rnd:02d}"]
        try:
            r = subprocess.run(cmd, timeout=left, capture_output=True, text=True)
        except subprocess.TimeoutExpired:
            break
        if not glob.glob(pat.replace("r*", f"r{rnd:02d}")):
            sys.exit(f"round {rnd} produced no models:\n{r.stdout[-1500:]}\n{r.stderr[-1500:]}")
        rnd += 1
        c = np.load(pat.replace("r*", f"r{rnd - 1:02d}"))["chi2"]
        med = float(np.median(c))   # compare round medians: a single lucky low point must not stop the search
        trust = float(np.clip(trust * (1.4 if med < last_med else 0.6), 0.3, 2.0))
        last_med = med
    z, V, F, C = load(pat)
    i = int(np.argmin(C))
    print(f"{star}: {len(V)} models, best real chi2 {C[i]:.1f} at " + ", ".join(f"{p} {a:.5g}" for p, a in zip(free, V[i])))


if __name__ == "__main__":
    main()
