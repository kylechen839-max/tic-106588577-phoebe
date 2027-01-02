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
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

from scipy.optimize import least_squares

from response_surface import affine_resid, depth_scale, features, scale_penalty

ROOT = Path(__file__).resolve().parents[2]
BOX = {"incl": 0.8, "dt0": 0.0004, "rsum": 0.004, "k": 0.012, "teffratio": 0.008, "ecosw": 0.0005, "esinw": 0.006,
       "q": 0.03, "alb1": 0.08, "alb2": 0.08, "u1": 0.08, "u2": 0.12, "fillout": 0.06}
# largest allowed depth scale and its unscaled sigma (0.03 / sqrt(chi2_red)): the binary can't outshine the target (12-30)
BMAX = {"J2312b": (1.0, 0.011), "J2312ld": (1.0, 0.011)}
# Gaussian priors in units of the raw chi2 (sigma / sqrt(chi2_red)): J2218 at the mass ratio of the Gaia K1 (q 0.40 for 2.31 Msun)
# J0739lo / hi: radius ratio held away from the optimum, to look for a second minimum as in J0459 (2027-01-01)
PRIOR = {"J2218rv": {"q": (0.40, 0.006)}, "J0739lo": {"k": (0.38, 0.003)}, "J0739hi": {"k": (0.56, 0.003)},
         "J1419k65": {"k": (0.65, 0.006)}, "J1419k90": {"k": (0.90, 0.006)}}
# depth scale held at a value (sigma as in BMAX): J0459 without third light. The pair gives 0.72 of the star's light on the
# pixels where the light curve's mean depth scale is 0.64 (S1751 is diluted by its aperture), so "whole star" is 0.64 / 0.72.
BFIX = {s: (0.89, 0.016) for s in ("J0459b", "J0459c", "J0459cld", "J0459albw")}
BFIX["J0459no71w"] = (0.87, 0.026)   # the same light without sector 71 (chi2_red 1.2)
SCALE = {"J1419": 0.3, "J1419k65": 0.4, "J1419k90": 0.4, **{"J2209" + t: 1.5 for t in ("sd1a", "sd2a", "sd1cool", "sd1hot", "sd1ld", "sd1m", "sd1t50")}}   # narrower eclipses: the full box reaches chi2 1430 -> 2500-3700 (12-27)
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
    # circular Roche-filling models of J2209 (12-30): hotter / cooler star fills its lobe, or a common envelope
    "J2209sd1": ("J220912.52+582025.0", "raw_noS17", "start_sd1", "--teff 3350 --ld 0.7 --geometry sd1 --phase-grid 300"),
    "J2209sd2": ("J220912.52+582025.0", "raw_noS17", "start_sd2", "--teff 3350 --ld 0.7 --geometry sd2 --phase-grid 300"),
    "J2209ct": ("J220912.52+582025.0", "raw_noS17", "start_contact",
                "--teff 3350 --ld 0.7 --geometry contact --phase-grid 300"),
    # limb darkening of both stars free (12-30)
    "J2218ld": ("J221843.61+544715.0", "raw", "start_ldfree",
                "--teff 9500 --distortion roche --fit-q --fit-alb secondary --no-smear --fit-ld --phase-grid 400 "
                "--sector-dt 16=11.7 --sector-dt 17=10.9"),
    "J0459b": ("J045912.77+165543.8", "raw", "surface_1229",
               "--teff 13966 --distortion roche --fit-q --eccentric --phase-grid 300"),
    # started from the J0459b optimum: held at the whole star's light (c, for ntri 5000; cld with limb darkening free),
    # and with the depth scale free again (cfree)
    "J0459c": ("J045912.77+165543.8", "raw", "surface_1231",
               "--teff 13966 --distortion roche --fit-q --eccentric --phase-grid 300"),
    "J0459cfree": ("J045912.77+165543.8", "raw", "surface_1231",
                   "--teff 13966 --distortion roche --fit-q --eccentric --phase-grid 300"),
    "J0459cld": ("J045912.77+165543.8", "raw", "start_1231ld",
                 "--teff 13966 --distortion roche --fit-q --eccentric --fit-ld --phase-grid 300"),
    # albedo of the secondary free; sector 71 left out (2027-01-01)
    "J0459alb": ("J045912.77+165543.8", "raw", "start_alb",
                 "--teff 13966 --distortion roche --fit-q --eccentric --fit-alb secondary --phase-grid 300"),
    "J0459no71": ("J045912.77+165543.8", "raw_noS71", "surface_1231n5000",
                  "--teff 13966 --distortion roche --fit-q --eccentric --phase-grid 300"),
    # the two above, held at the whole star's light: freed, both ask for depth scales above it (1.09 and 1.16)
    "J0459albw": ("J045912.77+165543.8", "raw", "start_alb",
                  "--teff 13966 --distortion roche --fit-q --eccentric --fit-alb secondary --phase-grid 300"),
    "J0459no71w": ("J045912.77+165543.8", "raw_noS71", "surface_1231n5000",
                   "--teff 13966 --distortion roche --fit-q --eccentric --phase-grid 300"),
    "J2209hotecc": ("J220912.52+582025.0", "raw_noS17", "start_hotecc",
                    "--teff 6800 --distortion roche --eccentric --fit-q --fit-ld --phase-grid 300"),
    # T1 from the reddened SED (12-31), circular, limb darkening free
    "J2209hot": ("J220912.52+582025.0", "raw_noS17", "start_hot",
                 "--teff 6800 --distortion roche --fit-q --fit-ld --phase-grid 300"),
    # reflection and limb darkening of both stars free (2027-01-02): hotter star filling its lobe, or detached and eccentric
    "J2209sd1a": ("J220912.52+582025.0", "raw_noS17", "start_sd1alb",
                  "--teff 6800 --geometry sd1 --fit-alb both --fit-ld --phase-grid 300"),
    # the same with the cooler star filling its lobe, at other T1, and with limb darkening fixed at a 6800 K star's value
    "J2209sd2a": ("J220912.52+582025.0", "raw_noS17", "start_sd2alb",
                  "--teff 6800 --geometry sd2 --fit-alb both --fit-ld --phase-grid 300"),
    "J2209sd1cool": ("J220912.52+582025.0", "raw_noS17", "start_sd1b",
                     "--teff 3350 --geometry sd1 --fit-alb both --fit-ld --phase-grid 300"),
    "J2209sd1hot": ("J220912.52+582025.0", "raw_noS17", "start_sd1b",
                    "--teff 10000 --geometry sd1 --fit-alb both --fit-ld --phase-grid 300"),
    "J2209sd1ld": ("J220912.52+582025.0", "raw_noS17", "start_sd1bnold",
                   "--teff 6800 --ld 0.4 --geometry sd1 --fit-alb both --phase-grid 300"),
    # sd1 from the mass ratio (~2.4) that 3350 K and 10000 K found, at 6800 K and 5000 K, and both ends on a finer mesh
    "J2209sd1m": ("J220912.52+582025.0", "raw_noS17", "start_sd1m",
                "--teff 6800 --geometry sd1 --fit-alb both --fit-ld --phase-grid 300"),
    "J2209sd1t50": ("J220912.52+582025.0", "raw_noS17", "start_sd1m",
                "--teff 5000 --geometry sd1 --fit-alb both --fit-ld --phase-grid 300"),
    "J2209sd1c5": ("J220912.52+582025.0", "raw_noS17", "start_sd1c",
                "--teff 3350 --geometry sd1 --fit-alb both --fit-ld --phase-grid 300"),
    "J2209sd1h5": ("J220912.52+582025.0", "raw_noS17", "start_sd1h",
                "--teff 10000 --geometry sd1 --fit-alb both --fit-ld --phase-grid 300"),
    "J2209ecca": ("J220912.52+582025.0", "raw_noS17", "start_eccalb",
                  "--teff 6800 --distortion roche --eccentric --fit-q --fit-alb both --fit-ld --phase-grid 300"),
    # J1419 from larger, partially eclipsing companions: a second minimum? (2027-01-02)
    **{s: ("J141909.42-565518.1", "raw_localbase3", f"start_{s[5:]}",
           "--teff 10875 --q 0.8 --ld 0.25 --distortion sphere --eccentric --period 16.6338312") for s in ("J1419k65", "J1419k90")},
    "J0739lo": ("J073937.23-363011.8", "raw", "start_lok",
                "--teff 13856 --distortion roche --fit-q --phase-grid 300"),
    "J0739hi": ("J073937.23-363011.8", "raw", "start_hik",
                "--teff 13856 --distortion roche --fit-q --phase-grid 300"),
    "J2218rv": ("J221843.61+544715.0", "raw", "surface_rv",
                "--teff 9500 --distortion roche --fit-q --fit-alb secondary --no-smear --fit-ld --phase-grid 400 "
                "--sector-dt 16=11.7 --sector-dt 17=10.9"),
    "J0459ld": ("J045912.77+165543.8", "raw", "start_ldfree",
                "--teff 13966 --distortion roche --fit-q --eccentric --fit-ld --phase-grid 300"),
    "J0739ld": ("J073937.23-363011.8", "raw", "start_ldfree",
                "--teff 13856 --distortion roche --fit-q --fit-ld --phase-grid 300"),
    # J2312 with the depth scale limited to 1 (12-30): the 12-26 optimum needs 1.36 times the star's light
    "J2312b": ("J231201.40+532028.6", "raw", "s16fit",
               "--teff 9932 --q 0.6 --distortion roche --eccentric --fit-q --no-smear --period 6.8494934 "
               "--ld-func quadratic --ld 0.10,0.30 --sector-dt 16=-4.0 --phase-grid 400"),
    "J2312ld": ("J231201.40+532028.6", "raw", "start_ldfree",
                "--teff 9932 --q 0.6 --distortion roche --eccentric --fit-q --no-smear --period 6.8494934 "
                "--fit-ld --sector-dt 16=-4.0 --phase-grid 600"),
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
    roche = "--distortion roche" in opts and "rsum" in free
    q0 = float(opts.split("--q ")[1].split()[0]) if "--q " in opts else 0.8
    box = np.array([BOX[p] for p in free]) * SCALE.get(star, 1)
    end = dt.datetime.now(dt.timezone.utc).replace(hour=int(hhmm[:2]), minute=int(hhmm[2:]), second=0)
    tag = "adapt" + star[5:]   # J2209q -> adaptq
    pat = str(d / f"{des}_persector_design_{tag}_n{ntri}_r*.npz")
    par = int(os.environ.get("PAR", 1))   # processes per round
    rnd = max([int(f.split("_r")[-1][:2]) for f in glob.glob(pat)], default=-1) + 1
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
            bm, bs = BMAX.get(star, (np.inf, 1))
            fix = (lambda f: (depth_scale(f, z) - BFIX[star][0]) / BFIX[star][1]) if star in BFIX else (lambda f: 0.0)
            C = C + np.array([scale_penalty(f, z, bm, bs) ** 2 + fix(f) ** 2 for f in F])   # rank models with the limit included
            C = C + sum(((V[:, free.index(p)] - m) / sg) ** 2 for p, (m, sg) in PRIOR.get(star, {}).items())
            g = np.argsort(C)[:min(90, max(2 * nf + 6, 2 * n // 3))]
            w = np.exp(-(C[g] - C[g[0]]) / (2 * max(np.median(C[g[:nf + 4]]) - C[g[0]], 20)))
            w = np.maximum(w, 0.05)
            mid = np.average(V[g], axis=0, weights=w)
            u = (V[g] - mid) / box
            quad = np.sum(w > 0.1) > 1.4 * (nf + 1) * (nf + 2) / 2
            B = np.linalg.lstsq(features(u, quad) * w[:, None], F[g] * w[:, None], rcond=None)[0]
            a = (V[g[:8]].mean(0) - mid) / box   # step from the mean of the 8 best models, not from the lagging average
            fill = lambda x: lobe_fill(free, mid + box * x, q0) if roche else 0.0
            def fun(x):
                mod = (features(x[None], quad) @ B)[0]
                pri = [(mid[i] + box[i] * x[i] - PRIOR[star][p][0]) / PRIOR[star][p][1]
                       for i, p in enumerate(free) if p in PRIOR.get(star, {})]
                return np.r_[affine_resid(mod, z), pri, fix(mod), scale_penalty(mod, z, bm, bs), 2e4 * max(0.0, fill(x) - 1.005)]
            # limb darkening and albedo stay within [0, 1]
            unit = np.array([p in ("u1", "u2", "alb1", "alb2") for p in free])
            low = np.where(unit, (0.0 - mid) / box, -np.inf)
            high = np.where(unit, (1.0 - mid) / box, np.inf)
            a = np.clip(a, low + 1e-3, high - 1e-3)
            res = least_squares(fun, a, bounds=(np.maximum(a - trust, low), np.minimum(a + trust, high)))
            x = xc = res.x
            dof = F.shape[1] - nf - 2 * len(np.unique(z["sector"]))
            jac = res.jac[:-1]
            cov = np.linalg.inv(jac.T @ jac / max(1, 2 * res.cost / dof) + np.eye(nf) / min(trust, 0.6)**2)
            cand = rng.multivariate_normal(xc, 1.8**2 * cov, 400)
            cand = [x for x in cand if fill(x) < 1.007 and np.all(x >= low) and np.all(x <= high)][:batch - 1]
            pts = mid + box * np.array([xc, *cand])
            print(f"round {rnd}: {n} models, lobe fill {fill(x):.3f}, depth scale {depth_scale((features(x[None], quad) @ B)[0], z):.3f}, best {C.min():.1f}, trust {trust:.2f}, {'quadratic' if quad else 'linear'} optimum "
                  + ", ".join(f"{p} {a:.5g}" for p, a in zip(free, mid + box * x)), flush=True)
        pf = d / f"{des}_design_points_{tag}_n{ntri}_r{rnd:02d}.npy"
        np.save(pf, pts)
        base = [str(ROOT / ".venv-phoebe/bin/python"), str(ROOT / "src/pipeline/fit_per_sector_dilution.py"),
                "--designation", des, "--raw", str(d / "ffi" / f"{des}_{raw}.txt"),
                "--start-from", str(d / f"{des}_persector_{fit}.json"), "--ntri", ntri, *opts.split()]
        ps = [subprocess.Popen(["timeout", str(int(left)), *base, "--design-points", f"{pf}:{i}:{par}",
                                "--tag", f"_{tag}_n{ntri}_r{rnd:02d}" + (f"_{i}" if par > 1 else "")],
                               stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True) for i in range(par)]
        outs = [q.communicate()[0] for q in ps]
        done = glob.glob(pat.replace("r*", f"r{rnd:02d}*"))
        if not done:
            sys.exit(f"round {rnd} produced no models:\n{outs[0][-3000:]}")
        rnd += 1
        zr, _, Fr, Cr = load(pat.replace("r*", f"r{rnd - 1:02d}*"))
        c = Cr + np.array([scale_penalty(f, zr, *BMAX.get(star, (np.inf, 1))) ** 2 for f in Fr])
        if star in BFIX:
            c = c + np.array([((depth_scale(f, zr) - BFIX[star][0]) / BFIX[star][1]) ** 2 for f in Fr])
        med = float(np.median(c))   # compare round medians: a single lucky low point must not stop the search
        trust = float(np.clip(trust * (1.4 if med < last_med else 0.6), 0.3, 2.0))
        last_med = med
    z, V, F, C = load(pat)
    i = int(np.argmin(C))
    print(f"{star}: {len(V)} models, best real chi2 {C[i]:.1f} at " + ", ".join(f"{p} {a:.5g}" for p, a in zip(free, V[i])))


if __name__ == "__main__":
    main()
