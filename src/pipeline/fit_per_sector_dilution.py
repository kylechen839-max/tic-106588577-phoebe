"""PHOEBE fit with a separate dilution (flux offset and scale) for each TESS sector.

The daily pipeline fits one sector-consensus binned light curve whose errors are the
sector-to-sector scatter. In eclipse that scatter is 3-25x the white noise, because sectors
disagree on the eclipse depth (different apertures / pipelines dilute the eclipse by different
amounts). See docs/DD_EB_CROSSMATCH.md, cloud runs 2026-10-19 and 2026-10-20.

Here each sector is binned on its own (white-noise errors: std/sqrt(n) per bin) and compared with
one PHOEBE model through a sector-specific affine map, flux_s = a_s + b_s * model, solved by
weighted linear least squares at every model evaluation. b_s / mean(b) is the sector's relative
eclipse-depth scale (dilution). The 'common' chi2 uses one shared (a, b) for all sectors, i.e. the
same white-noise errors but no per-sector dilution, for comparison.

Needs per-point data with a sector column: time flux flux_err sector (e.g. fetch_tess_lc.py's
<des>_raw.txt, or J1122's outputs/j1122_tess_multisector_s10_s11_s37/..._LightCurve_multisector.txt).
The model grid is the times of the candidate's _binned.txt (same adaptive phase bins).
Global l3 is not fitted: it is degenerate with the per-sector affine terms.
"""
from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "src" / "pipeline"))
import run_phoebe_candidate as rpc  # noqa: E402

FREE = ["incl", "dt0", "rsum", "k", "teffratio"]
STEP = {"incl": 0.3, "dt0": 0.0005, "rsum": 0.004, "k": 0.03, "teffratio": 0.03, "ecosw": 0.001, "esinw": 0.01, "q": 0.08, "alb1": 0.2, "alb2": 0.2, "u1": 0.1, "u2": 0.1, "fillout": 0.1}
SMEAR = (-1 / 3, 0.0, 1 / 3)  # exposure average: 3 sub-exposures at the centres of its thirds


class GeometryModel(rpc.Model):
    """Adds free linear limb darkening (u1, u2) to rpc.Model, and circular Roche-filling geometries:
    sd1 / sd2: primary / secondary radius = its Roche limit for the current q (k sets the other radius, rsum is unused);
    contact: common envelope with a free fillout factor (rsum and k are unused, both follow from q and fillout)."""

    def setup(self, geometry, free, args):
        self.geometry, self.free = geometry, list(free)
        if geometry == "contact":
            b0, b = self.b, rpc.phoebe.default_binary(contact_binary=True)
            b.add_dataset("lc", times=b0.get_value("times@lc01@dataset"), fluxes=b0.get_value("fluxes@lc01@dataset"),
                          sigmas=b0.get_value("sigmas@lc01@dataset"), dataset="lc01", passband="TESS:T")
            b.set_value_all("atm", "blackbody")
            b.set_value_all("ld_mode_bol", "manual"); b.set_value_all("ld_func_bol", "linear")
            b.set_value_all("ld_coeffs_bol", [0.5])
            b.set_value_all("ld_mode", "manual"); b.set_value_all("ld_func", "linear")
            for q in ("period@binary", "t0_supconj@binary", "sma@binary", "teff@primary"):
                b.set_value(q, b0.get_value(q))
            for q in ("gravb_bol", "irrad_frac_refl_bol"):
                for c in ("primary", "secondary"):
                    b.set_value(f"{q}@{c}", b0.get_value(f"{q}@{c}"))
            b.set_value_all("ntriangles", args.ntri)
            b.flip_constraint("pot", solve_for="requiv@primary")
            b.flip_constraint("fillout_factor", solve_for="pot")
            self.b = b

    def set(self, v):
        d = dict(zip(self.free, v))
        b = self.b
        for key, comp in (("u1", "primary"), ("u2", "secondary")):
            if key in d:
                if not 0.0 <= d[key] <= 1.0:
                    raise ValueError(f"{key} out of [0, 1]")
                b.set_value("ld_coeffs", component=comp, dataset="lc01", value=[d[key]])
        if self.geometry == "detached":
            return super().set(v)
        b.set_value("q@binary", d["q"])
        b.set_value("incl@binary", d["incl"])
        b.set_value("t0_supconj@binary", self.t0 + d["dt0"])
        b.set_value("teff@secondary", self.teff1 * d["teffratio"])
        for key, comp in (("alb1", "primary"), ("alb2", "secondary")):
            if key in d:
                if not 0.0 <= d[key] <= 1.0:
                    raise ValueError(f"{key} out of [0, 1]")
                b.set_value(f"irrad_frac_refl_bol@{comp}", d[key])
        if self.geometry == "contact":
            b.set_value("fillout_factor", d["fillout"])
            return
        lobe, other, f = (("primary", "secondary", d["k"]) if self.geometry == "sd1" else ("secondary", "primary", 1 / d["k"]))
        r = 0.9995 * b.get_value(f"requiv_max@{lobe}@component")
        b.set_value(f"requiv@{lobe}@component", r)
        b.set_value(f"requiv@{other}@component", r * f)


def robust_sigma(x):
    x = np.asarray(x, float)
    return float(1.4826 * np.median(np.abs(x - np.median(x))))


def sector_bins(raw, edges, t0, period, min_points=3):
    """Bin each sector on the same phase edges. Returns {sector: (bin_index, flux, err, n)}."""
    t, f, s = raw[:, 0], raw[:, 1], raw[:, 3]
    ph_all = rpc.phase_values(t, t0, period)
    out = {}
    for sec in np.unique(s):
        m = s == sec
        idx = np.searchsorted(edges, ph_all[m]) - 1
        ok = (idx >= 0) & (idx < len(edges) - 1)
        fi, ii, pi = f[m][ok], idx[ok], ph_all[m][ok]
        rows = []
        for j in np.unique(ii):
            sel = ii == j
            v, pv = fi[sel], pi[sel]
            if len(v) >= min_points:
                med = np.median(v)
                keep = np.abs(v - med) < 5 * max(robust_sigma(v), 1e-6)
                v, pv = v[keep], pv[keep]
                rows.append((pv.mean(), v.mean(), v.std(ddof=1) / np.sqrt(len(v)), len(v)))
        r = np.array(rows)
        # floor at the sector's median bin error, so bins with a few points cannot dominate
        r[:, 2] = np.maximum(r[:, 2], np.median(r[:, 2]))
        # each sector bin is compared with the model at its own mean phase (interpolated from
        # the model grid), not at the grid point, so bin-centre offsets do not bias the fit
        out[int(sec)] = (r[:, 0], r[:, 1], r[:, 2], r[:, 3].astype(int))
    return out


def affine_chi2(pred, bins, common=False, scale_prior=None):
    """chi2 of flux_s = a_s + b_s * model, per sector (or one shared a, b if common).
    pred is a callable sector -> model flux at that sector's bins (exposure-averaged).
    scale_prior = sigma adds a penalty ((mean_s b_s - 1) / sigma)^2, i.e. on average the
    model's own dilution (its l3) is right and sectors only scatter around it; pred must
    then be normalised to 1 out of eclipse."""
    if scale_prior:
        ss = list(bins)
        ncol = 2 * len(ss)
        Xs, ys = [], []
        for i, s in enumerate(ss):
            j, f, e, _ = bins[s]
            X = np.zeros((len(j), ncol))
            X[:, 2 * i] = 1 / e
            X[:, 2 * i + 1] = pred(s) / e
            Xs.append(X); ys.append(f / e)
        prow = np.zeros((1, ncol))
        prow[0, 1::2] = 1 / (len(ss) * scale_prior)
        X = np.vstack(Xs + [prow]); y = np.concatenate(ys + [[1 / scale_prior]])
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        return float(np.sum((y - X @ coef) ** 2)), {s: (coef[2 * i], coef[2 * i + 1]) for i, s in enumerate(ss)}
    if common:
        X = np.concatenate([np.c_[np.ones(len(b[0])), pred(s)] / b[2][:, None] for s, b in bins.items()])
        y = np.concatenate([f / e for _, f, e, _ in bins.values()])
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        return float(np.sum((y - X @ coef) ** 2)), {s: tuple(coef) for s in bins}
    total, coefs = 0.0, {}
    for s, (j, f, e, _) in bins.items():
        X = np.c_[np.ones(len(j)), pred(s)] / e[:, None]
        y = f / e
        coef, *_ = np.linalg.lstsq(X, y, rcond=None)
        total += float(np.sum((y - X @ coef) ** 2))
        coefs[s] = tuple(coef)
    return total, coefs


def plot_sectors(path, name, bins, pred, coefs, res, phase2=0.5):
    """Per-sector data and model (after each sector's affine map) around both eclipses, with
    residuals in units of each bin's error."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    p2 = phase2 if phase2 < 0.8 else phase2 - 1
    fig, axes = plt.subplots(2, 2, figsize=(11, 6.5), sharex="col", gridspec_kw={"height_ratios": [3, 1.3]})
    for col, (centre, lab) in enumerate(((0.0, "primary"), (p2, "secondary"))):
        ax, rx = axes[0, col], axes[1, col]
        for k, (s, (ph, f, e, _)) in enumerate(bins.items()):
            a, b = coefs[s]
            mod = a + b * pred(s)
            o = np.argsort(ph)
            m = np.abs(ph - centre) < 0.08
            off = -0.004 * k
            ax.errorbar(ph[m], f[m] + off, yerr=e[m], fmt=".", ms=3, lw=0.5, color=f"C{k}", label=f"S{s} (scale {b / res['mean_depth_scale_b']:.2f})")
            mo = o[np.abs(ph[o] - centre) < 0.08]
            ax.plot(ph[mo], mod[mo] + off, color=f"C{k}", lw=1.2)
            rx.plot(ph[m], (f[m] - mod[m]) / e[m], ".", ms=3, color=f"C{k}")
        ax.set_title(f"{lab} eclipse")
        rx.axhline(0, color="0.5", lw=0.8)
        rx.set_xlabel("phase"); rx.set_ylabel("resid / err")
    axes[0, 0].set_ylabel("flux (sectors offset)")
    axes[0, 0].legend(fontsize=8)
    fig.suptitle(f"{name}: per-sector dilution fit, chi2_red {res['chi2_red_per_sector']:.2f} "
                 f"(shared dilution {res['chi2_red_common_same_model']:.2f})", fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=110)
    plt.close(fig)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--designation", required=True)
    ap.add_argument("--raw", required=True, help="per-point file: time flux flux_err sector")
    ap.add_argument("--start-from", required=True, help="a _phoebe_result*.json or _localopt*.json to start from")
    ap.add_argument("--teff", type=float, required=True)
    ap.add_argument("--q", type=float, default=0.8)
    ap.add_argument("--ntri", type=int, default=400)
    ap.add_argument("--maxfev", type=int, default=400)
    ap.add_argument("--no-irrad", action="store_true")
    ap.add_argument("--tag", default="_persector")
    ap.add_argument("--distortion", choices=["roche", "sphere"], default=None,
                    help="star shapes (default: roche for P < 3 d, else sphere; spheres have no ellipsoidal variation)")
    ap.add_argument("--eccentric", action="store_true", help="also fit ecosw, esinw (start values from --start-from)")
    ap.add_argument("--fit-q", action="store_true", help="also fit the mass ratio (starts at --q unless --start-from has q)")
    ap.add_argument("--phase-grid", type=int, default=0, metavar="N",
                    help="compute the model at N even phases and interpolate (cubic) to the bins, instead of at every bin; "
                         "several times faster, check chi2 against the exact run once per star")
    ap.add_argument("--geometry", choices=["detached", "sd1", "sd2", "contact"], default="detached",
                    help="circular Roche-filling models: sd1/sd2 = primary/secondary fills its lobe, contact = common "
                         "envelope (rsum, and for contact also k, are then not free; q always is)")
    ap.add_argument("--fit-ld", action="store_true",
                    help="also fit linear limb darkening u1, u2 (start from --start-from, else --ld1/--ld2)")
    ap.add_argument("--no-smear", action="store_true",
                    help="do not average the model over the exposure for sectors with cadence > 5 min")
    ap.add_argument("--fit-alb", choices=["secondary", "both"], default=None,
                    help="also fit the reflection albedo (irrad_frac_refl_bol, 0..1) of the secondary or both stars; "
                         "needs irradiation on (no --no-irrad)")
    ap.add_argument("--alb-start", type=float, default=0.5, help="start albedo for --fit-alb when --start-from has none")
    ap.add_argument("--l3", type=float, default=0.0, help="third-light fraction in the model (e.g. from TIC contamination)")
    ap.add_argument("--scale-prior", type=float, default=None,
                    help="sigma of a prior that the mean per-sector depth scale is 1 (needs a realistic --l3)")
    ap.add_argument("--period", type=float, default=None,
                    help="override the ephemeris period (days), e.g. after a per-sector timing check")
    ap.add_argument("--ld", default=None,
                    help="limb-darkening coefficient(s) for both stars in TESS, comma-separated for two-coefficient laws "
                         "(default: run_phoebe_candidate's linear 0.35 above 9000 K, else 0.5)")
    ap.add_argument("--ld1", default=None,
                    help="limb-darkening coefficient(s) for the primary only (overrides --ld for that star)")
    ap.add_argument("--ld2", default=None,
                    help="limb-darkening coefficient(s) for the secondary only (overrides --ld for that star)")
    ap.add_argument("--ld-func", default="linear", choices=["linear", "quadratic", "logarithmic", "square_root"],
                    help="limb-darkening law used with --ld")
    ap.add_argument("--sector-dt", action="append", default=[], metavar="SECTOR=MIN",
                    help="fixed time offset (minutes) of one sector's model relative to the ephemeris, e.g. 16=-5.2 "
                         "(positive = that sector's eclipses later); repeatable")
    ap.add_argument("--walkers", type=int, default=0, help="emcee walkers after the optimisation (0 = no emcee)")
    ap.add_argument("--steps", type=int, default=0, help="emcee steps per walker")
    ap.add_argument("--procs", type=int, default=1, help="processes for emcee (forked, one model per process)")
    ap.add_argument("--scan", default=None, metavar="PARAM:HALFWIDTH:N",
                    help="only scan chi2 along one parameter around the start values, and report the rms about a "
                         "parabola (mesh noise); no fit, writes <des>_persector_scan<tag>.json")
    ap.add_argument("--design", default=None, metavar="N:SEED:PAR=HALFWIDTH,...",
                    help="only evaluate N random models in a box around the start values and save each one's model flux "
                         "in every sector bin (<des>_persector_design<tag>.npz, rewritten after each model), for a "
                         "response-surface error estimate that averages over mesh noise (src/checks/response_surface.py)")
    ap.add_argument("--design-points", default=None, metavar="FILE.npy:START:STRIDE",
                    help="like --design, but evaluate the parameter rows FILE[START::STRIDE]")
    ap.add_argument("--init-chain", default=None,
                    help="a _persector_chain*.npy whose last walker positions start emcee (same free parameters and walkers)")
    args = ap.parse_args()

    name = args.designation
    cdir, eph, times, flux, sig = rpc.load_inputs(name)
    period = args.period or eph["period"]
    t0 = eph["t0"]
    free = FREE + (["ecosw", "esinw"] if args.eccentric else []) + (["q"] if args.fit_q else [])
    if args.fit_alb:
        if args.no_irrad:
            raise SystemExit("--fit-alb needs irradiation on")
        free += (["alb1"] if args.fit_alb == "both" else []) + ["alb2"]
    if args.geometry != "detached":
        free = ["incl", "dt0", "teffratio", "q"] + (["fillout"] if args.geometry == "contact" else ["k"])
        if args.fit_alb:
            free += (["alb1"] if args.fit_alb == "both" else []) + ["alb2"]
    if args.fit_ld:
        free += ["u1", "u2"]
    rpc.PARAMS[:] = list(free)
    m1, _ = rpc.ms_mass_radius(args.teff)
    distortion = args.distortion or ("roche" if period < 3 else "sphere")
    sf = json.loads(Path(args.start_from).read_text())
    if "v" in sf:
        d = dict(zip(sf["params"], sf["v"]))
    elif isinstance(sf.get("params"), dict):  # a _persector*_partial.json checkpoint
        d = dict(sf["params"])
    else:  # a _phoebe_result json
        d = dict(sf)
        d["dt0"] = sf["t0"] - t0
    d.setdefault("q", args.q)
    d.setdefault("alb1", args.alb_start)
    d.setdefault("alb2", args.alb_start)
    d.setdefault("fillout", 0.1)
    if args.fit_ld:
        d.setdefault("u1", float(args.ld1 or args.ld or 0.5))
        d.setdefault("u2", float(args.ld2 or args.ld or 0.5))
    v0 = np.array([d[n] for n in free], float)

    # phase bins: midpoints between the candidate's adaptive _binned.txt phases
    gph = np.sort(rpc.phase_values(times, t0, period))
    mids = 0.5 * (gph[1:] + gph[:-1])
    edges = np.r_[gph[0] - (mids[0] - gph[0]), mids, gph[-1] + (gph[-1] - mids[-1])]
    raw = np.genfromtxt(args.raw, comments="#")
    raw = raw[np.isfinite(raw).all(axis=1)]
    bins = sector_bins(raw, edges, t0, period)
    # PHOEBE is evaluated exactly at every sector bin's mean phase (no interpolation). For long
    # cadences (> 5 min) the model is averaged over the exposure (sub-exposure offsets SMEAR).
    secs = raw[:, 3]
    cadence = {s: float(np.median(np.diff(np.sort(raw[secs == s, 0])))) for s in bins}
    offs = {s: (np.array(SMEAR) * cadence[s] / period if (cadence[s] > 5 / 1440 and not args.no_smear)
                else np.array([0.0])) for s in bins}
    sdt = {int(k): float(v) / 1440.0 for k, v in (x.split("=") for x in args.sector_dt)}
    want = {s: (bins[s][0][:, None] + offs[s][None, :] - sdt.get(s, 0.0) / period) for s in bins}   # (nbin, nsub)
    allph = np.concatenate([w.ravel() for w in want.values()])
    uph, inv = np.unique(np.round(allph, 8), return_inverse=True)
    starts = np.cumsum([0] + [w.size for w in want.values()])
    where = {s: inv[starts[i]:starts[i + 1]].reshape(want[s].shape) for i, s in enumerate(bins)}
    if args.phase_grid:   # (N + 6 points: three wrapped ones at each end for the interpolation)
        bin_phases, uph = uph, np.arange(-3, args.phase_grid + 3) / args.phase_grid - 0.5
    gt = t0 + uph * period
    m = GeometryModel(gt, np.ones_like(gt), np.full_like(gt, 1e-3), period, t0, args.teff, m1, args.q, distortion,
                  args.ntri, l3=args.l3, irrad=not args.no_irrad)
    m.setup(args.geometry, free, args)
    m.b.set_value("pblum_mode@lc01", "component-coupled")
    if args.ld is not None:
        m.b.set_value_all("ld_func@lc01", args.ld_func)
        m.b.set_value_all("ld_coeffs@lc01", [float(x) for x in str(args.ld).split(",")])
    for comp, val in (("primary", args.ld1), ("secondary", args.ld2)):
        if val is not None:
            m.b.set_value("ld_func", component=comp, dataset="lc01", value=args.ld_func)
            m.b.set_value("ld_coeffs", component=comp, dataset="lc01", value=[float(x) for x in str(val).split(",")])
    oot_idx = np.abs(rpc.phase_values(t0 + bin_phases * period if args.phase_grid else gt, t0, period)) > 0.15   # for normalising to 1 out of eclipse

    def interp_model(pred_grid):
        if args.phase_grid:
            pred_grid = CubicSpline(uph, pred_grid)((bin_phases + 0.5) % 1 - 0.5)
        pg = pred_grid / np.median(pred_grid[oot_idx]) if oot_idx.any() else pred_grid
        return lambda s: pg[where[s]].mean(axis=1)
    nbin = sum(len(j) for j, *_ in bins.values())
    log_path = cdir / f"{name}_phoebe{args.tag}.log"
    logf = log_path.open("a")

    def log(msg):
        print(msg, flush=True)
        logf.write(msg + "\n")
        logf.flush()

    log(f"=== {name} per-sector dilution fit: sectors {sorted(bins)}, {nbin} sector-bins, "
        f"{len(uph)} model phases, Teff1={args.teff:.0f}, l3={args.l3}, scale prior {args.scale_prior}, "
        f"{distortion}, {args.geometry}, free {free}, cadence (min) {({s: round(c * 1440, 1) for s, c in cadence.items()})}, "
        f"smeared {[s for s in bins if len(offs[s]) > 1]}, ld {args.ld_func} {args.ld} (primary {args.ld1}, secondary {args.ld2}), sector dt (min) {args.sector_dt}, start {args.start_from}")
    best = {"chi2": np.inf, "v": v0}
    n = {"evals": 0}

    def model_pred(v):
        m.set(v)
        m.b.run_compute(compute="phoebe01", model="ps", overwrite=True, progressbar=False)
        return interp_model(np.asarray(m.b.get_value("fluxes@lc01@ps@model"), float))

    def objective(v):
        try:
            pred = model_pred(v)
        except Exception:
            return 1e12
        c, _ = affine_chi2(pred, bins, scale_prior=args.scale_prior)
        n["evals"] += 1
        if c < best["chi2"]:
            best.update(chi2=c, v=np.array(v), pred=pred)
        if n["evals"] % 25 == 0:
            log(f"  eval {n['evals']}: best chi2 {best['chi2']:.1f}")
            # best-so-far, so a run stopped at the end of the daily window still leaves its optimum
            (cdir / f"{name}_persector{args.tag}_partial.json").write_text(json.dumps(
                {"evals": n["evals"], "chi2": float(best["chi2"]),
                 "params": dict(zip(free, map(float, best["v"])))}, indent=1))
        return c

    if args.scan:
        par, hw, npt = args.scan.split(":")
        x = np.linspace(-float(hw), float(hw), int(npt))
        c = np.array([affine_chi2(model_pred(v0 + dx * np.eye(len(v0))[free.index(par)]), bins,
                                  scale_prior=args.scale_prior)[0] for dx in x])
        rms = float(np.sqrt(np.sum((c - np.polyval(np.polyfit(x, c, 2), x)) ** 2) / (len(x) - 3)))
        out = {"param": par, "ntri": args.ntri, "dx": x.tolist(), "chi2": c.tolist(), "rms_about_parabola": rms}
        (cdir / f"{name}_persector_scan{args.tag}.json").write_text(json.dumps(out, indent=1))
        log(f"  scan {par} +-{hw} ({npt} points, ntri {args.ntri}): chi2 {c.min():.1f}-{c.max():.1f}, "
            f"rms about parabola {rms:.2f}")
        return
    if args.design or args.design_points:
        if args.design_points:
            pf, start, stride = args.design_points.rsplit(":", 2)
            pts = np.load(pf)
            h = np.ptp(pts, axis=0) / 2
            pts = pts[int(start)::int(stride)]
            nd = len(pts)
        else:
            nd, seed, box = args.design.split(":")
            hw = {k: float(x) for k, x in (y.split("=") for y in box.split(","))}
            if set(hw) != set(free):
                raise SystemExit(f"--design needs a half-width for each of {free}")
            h = np.array([hw[p] for p in free])
            pts = v0 + h * np.random.default_rng(int(seed)).uniform(-1, 1, (int(nd), len(h)))
        V, F, C = [], [], []
        for i, v in enumerate(pts):
            try:
                pred = model_pred(v)
            except Exception as e:   # e.g. a star overflowing its Roche lobe
                log(f"  design {i + 1}/{nd}: failed ({type(e).__name__}) at {np.round(v, 5).tolist()}")
                continue
            V.append(v); F.append(np.concatenate([pred(s) for s in bins])); C.append(affine_chi2(pred, bins)[0])
            np.savez(cdir / f"{name}_persector_design{args.tag}.npz", free=free, v0=v0, halfwidth=h, v=V, model=F, chi2=C,
                     sector=np.concatenate([np.full(len(bins[s][0]), s) for s in bins]),
                     flux=np.concatenate([bins[s][1] for s in bins]), err=np.concatenate([bins[s][2] for s in bins]),
                     phase=np.concatenate([bins[s][0] for s in bins]), ntri=args.ntri)
            log(f"  design {i + 1}/{nd}: chi2 {C[-1]:.1f}")
        return
    t_start = time.time()
    c0 = objective(v0)
    pred0 = best["pred"]
    c0_common, _ = affine_chi2(pred0, bins, common=True)
    log(f"  start: chi2 per-sector {c0:.1f}, common {c0_common:.1f} ({nbin} bins)")
    simplex = np.array([v0] + [v0 + np.eye(len(v0))[i] * STEP[p] for i, p in enumerate(free)])
    if args.maxfev > 1:
        minimize(objective, v0, method="Nelder-Mead",
                 options={"initial_simplex": simplex, "maxfev": args.maxfev, "xatol": 1e-5, "fatol": 0.05})
    v, pred = best["v"], best["pred"]
    c_ps, coefs = affine_chi2(pred, bins, scale_prior=args.scale_prior)
    c_common, coef_c = affine_chi2(pred, bins, common=True)
    nfree_ps = len(free) + 2 * len(bins)
    nfree_c = len(free) + 2
    bmean = np.mean([b for _, b in coefs.values()])
    res = {
        "designation": name, "teff1": args.teff, "params": free, "v": list(map(float, v)),
        "l3": args.l3, "ld_func": args.ld_func, "ld": args.ld, "ld1": args.ld1, "ld2": args.ld2,
        "scale_prior": args.scale_prior, "smeared_sectors": [s for s in bins if len(offs[s]) > 1],
        "mean_depth_scale_b": float(np.mean([b for _, b in coefs.values()])),
        "start_from": args.start_from, "n_sector_bins": nbin, "sectors": sorted(bins),
        "chi2_start_per_sector": c0, "chi2_start_common": c0_common,
        "chi2_per_sector": c_ps, "dof_per_sector": nbin - nfree_ps, "chi2_red_per_sector": c_ps / (nbin - nfree_ps),
        "chi2_common_same_model": c_common, "chi2_red_common_same_model": c_common / (nbin - nfree_c),
        "sector_affine": {str(s): {"a": a, "b": b, "depth_scale": b / bmean} for s, (a, b) in coefs.items()},
        "evals": n["evals"], "runtime_s": time.time() - t_start,
    }
    (cdir / f"{name}_persector{args.tag}.json").write_text(json.dumps(res, indent=1))
    plot_sectors(cdir / f"{name}_persector{args.tag}.png", name, bins, pred, coefs, res, phase2=eph.get("eclipses", {}).get("phase2", 0.5))
    log(f"  done: chi2 per-sector {c_ps:.1f} (red {res['chi2_red_per_sector']:.2f}), "
        f"common {c_common:.1f} (red {res['chi2_red_common_same_model']:.2f}); "
        "depth scales " + ", ".join(f"S{s} {x['depth_scale']:.3f}" for s, x in res['sector_affine'].items()))
    log(f"  params {dict(zip(free, np.round(v, 5)))}; mean b {res['mean_depth_scale_b']:.3f}")
    if args.walkers and args.steps:
        run_mcmc(args, name, cdir, free, v, c_ps, res, bins, model_pred, log)


_LNP = None


def _call_lnp(v):
    """Picklable wrapper: forked emcee workers inherit _LNP (a closure over the PHOEBE bundle)."""
    return _LNP(v)


def run_mcmc(args, name, cdir, free, v_best, chi2_best, res, bins, model_pred, log):
    """emcee around the optimum. The chi2 is divided by max(1, chi2_red) so the posterior width
    reflects the actual misfit, as in run_phoebe_candidate.py. Depth scales are stored as blobs."""
    import emcee
    dof = res["dof_per_sector"]
    scale = max(1.0, chi2_best / dof)
    secs = list(bins)
    lo = {"incl": 60.0, "dt0": -0.05, "rsum": 0.01, "k": 0.02, "teffratio": 0.1, "ecosw": -0.2, "esinw": -0.7, "q": 0.05, "alb1": 0.0, "alb2": 0.0}
    hi = {"incl": 120.0, "dt0": 0.05, "rsum": 0.8, "k": 3.0, "teffratio": 2.0, "ecosw": 0.2, "esinw": 0.7, "q": 5.0, "alb1": 1.0, "alb2": 1.0}
    nblob = len(secs)

    def lnp(v):
        if any(not (lo[p] < x < hi[p]) for p, x in zip(free, v)):
            return -np.inf, np.full(nblob, np.nan)
        try:
            pred = model_pred(v)
        except Exception:
            return -np.inf, np.full(nblob, np.nan)
        c, coefs = affine_chi2(pred, bins, scale_prior=args.scale_prior)
        bs = np.array([coefs[s][1] for s in secs])
        return -0.5 * c / scale, bs / bs.mean()

    rng = np.random.default_rng(3)
    step = np.array([0.2 * STEP[p] for p in free])
    p0 = v_best + step * rng.normal(size=(args.walkers, len(free)))
    if args.init_chain:
        p0 = np.load(args.init_chain)[-1]
        if p0.shape != (args.walkers, len(free)):
            raise SystemExit(f"--init-chain has shape {p0.shape}, need {(args.walkers, len(free))}")
        log(f"  emcee: starting from the last positions of {args.init_chain}")
    # checkpoint the chain every 5 steps; a container restart (10-23) lost three chains at step 20/60.
    # On a rerun with the same tag, the walkers restart from the last saved positions and the
    # saved steps are kept (prepended) in the final chain.
    ck = cdir / f"{name}_persector_chainpart{args.tag}.npz"
    prev_chain = prev_blobs = None
    if ck.exists():
        z = np.load(ck)
        prev_chain, prev_blobs = z["chain"], z["blobs"]
        p0 = prev_chain[-1]
        log(f"  emcee: resuming from {ck.name} ({len(prev_chain)} saved steps)")
    nsteps = args.steps - (0 if prev_chain is None else len(prev_chain))
    t = time.time()
    pool = None
    if args.procs > 1:
        global _LNP
        _LNP = lnp
        import multiprocessing as mp
        pool = mp.get_context("fork").Pool(args.procs)
    sampler = emcee.EnsembleSampler(args.walkers, len(free), _call_lnp if pool else lnp, pool=pool)
    for i, _ in enumerate(sampler.sample(p0, iterations=max(nsteps, 0))):
        if (i + 1) % 5 == 0:
            log(f"  emcee step {i + 1}/{nsteps}, acc {np.mean(sampler.acceptance_fraction):.2f}")
            ch, bl = sampler.get_chain(), sampler.get_blobs()
            if prev_chain is not None:
                ch, bl = np.concatenate([prev_chain, ch]), np.concatenate([prev_blobs, bl])
            np.savez(ck, chain=ch, blobs=bl)
    if pool:
        pool.close()
        pool.join()
    if nsteps > 0:
        full_chain, full_blobs = sampler.get_chain(), sampler.get_blobs()
        if prev_chain is not None:
            full_chain = np.concatenate([prev_chain, full_chain])
            full_blobs = np.concatenate([prev_blobs, full_blobs])
    else:
        full_chain, full_blobs = prev_chain, prev_blobs
    burn = len(full_chain) // 2
    chain = full_chain[burn:].reshape(-1, len(free))
    blobs = full_blobs[burn:].reshape(-1, nblob)
    np.save(cdir / f"{name}_persector_chain{args.tag}.npy", full_chain)
    pct = {p: list(map(float, np.percentile(chain[:, i], [16, 50, 84]))) for i, p in enumerate(free)}
    ok = np.isfinite(blobs).all(axis=1)
    pct.update({f"depth_scale_S{s}": list(map(float, np.percentile(blobs[ok, i], [16, 50, 84])))
                for i, s in enumerate(secs)})
    res["mcmc"] = {"walkers": args.walkers, "steps": args.steps, "burn": burn, "chi2_scale": scale,
                   "acceptance": float(np.mean(sampler.acceptance_fraction)) if nsteps > 0 else float("nan"),
                   "percentiles_16_50_84": pct,
                   "runtime_s": time.time() - t}
    (cdir / f"{name}_persector{args.tag}.json").write_text(json.dumps(res, indent=1))
    log(f"  emcee {args.walkers}x{args.steps} (chi2 scale {scale:.2f}, acc {res['mcmc']['acceptance']:.2f}): "
        + "; ".join(f"{p} {v[1]:.4g} +{v[2] - v[1]:.2g} -{v[1] - v[0]:.2g}" for p, v in pct.items()))


if __name__ == "__main__":
    main()
