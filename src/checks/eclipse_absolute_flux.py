"""How bright is the eclipsing source? Absolute flux lost in eclipse (difference image, sky-free), divided by the model's
eclipse depth, gives the out-of-eclipse TESS magnitude of the binary, to compare with the target's catalog Tmag.

Independent of the aperture's sky and neighbour light: if the fitted model (geometry, depth) belongs to the target, the two
magnitudes agree; if the binary were a fainter blended star, or the model's depth were wrong, they would not.
FFI zero point: Tmag 20.44 at 1 e-/s (TESS Instrument Handbook, sigma 0.05 mag).
Usage (.venv-tess): eclipse_absolute_flux.py CUTOUT_GLOB RA DEC P T0 HALFWIDTH MODEL_DEPTH TMAG [RADIUS_PX=3] [PHASE=0]
MODEL_DEPTH = mean model depth over |phase| < HALFWIDTH relative to the comparison phases (env OOT=lo,hi; default 0.17,0.25).
"""
import glob, os, re, sys, warnings
import numpy as np
warnings.filterwarnings("ignore")
import lightkurve as lk
from astropy.coordinates import SkyCoord

pat, (ra, dec, P, T0, hw, depth, tmag) = sys.argv[1], map(float, sys.argv[2:9])
R = float(sys.argv[9]) if len(sys.argv) > 9 else 3.0
ph0 = float(sys.argv[10]) if len(sys.argv) > 10 else 0.0
lo, hi = map(float, os.environ.get("OOT", "0.17,0.25").split(","))   # comparison phases, both sides
c = SkyCoord(ra, dec, unit="deg")
out = []
for fn in sorted(glob.glob(pat), key=lambda x: int(re.search(r"s0*(\d+)-", x).group(1))):
    s = int(re.search(r"s0*(\d+)-", fn).group(1))
    pf = lk.read(fn); F = pf.flux.value; t = pf.time.value
    ok = np.isfinite(t) & np.all(np.isfinite(F.reshape(len(t), -1)), axis=1) & (pf.quality == 0)
    F, t = F[ok], t[ok]
    x0, y0 = pf.wcs.world_to_pixel(c); yy, xx = np.indices(F.shape[1:]); rr = np.hypot(xx - x0, yy - y0)
    F = F - np.nanmedian(F[:, rr > 4.5], axis=1)[:, None, None]   # frame-to-frame sky level
    d = ((t - T0) / P - ph0 + 0.5) % 1 - 0.5
    cyc = np.round((t - T0) / P - ph0).astype(int)
    dif = []
    for k in np.unique(cyc):   # one difference per eclipse, local comparison
        i = (cyc == k) & (np.abs(d) < hw); o = (cyc == k) & (np.abs(d) > lo) & (np.abs(d) < hi)
        if i.sum() >= 2 and (d[o] < 0).sum() >= 2 and (d[o] > 0).sum() >= 2:
            dif.append(0.5 * (F[o & (d < 0)].mean(0) + F[o & (d > 0)].mean(0)) - F[i].mean(0))
    if not dif:
        print(f"S{s}: too few eclipses"); continue
    dif = np.array(dif); L = dif[:, rr < R].sum(1)
    L = L[np.abs(L - np.median(L)) < 5 * 1.4826 * np.median(np.abs(L - np.median(L))) + 1e-9]
    tot = np.median(F[np.abs(d) > lo], 0)[rr < R].sum()
    lost, e = L.mean(), L.std() / np.sqrt(len(L)); m = 20.44 - 2.5 * np.log10(lost / depth)
    out.append(m)
    print(f"S{s}: {len(L)} eclipses, lost {lost:.0f} +- {e:.0f} e-/s; aperture total {tot:.0f} (Tmag {20.44-2.5*np.log10(max(tot,1)):.2f}); "
          f"binary Tmag {m:.2f}, catalog {tmag:.2f}")
print(f"median binary Tmag {np.median(out):.2f} (scatter {np.std(out):.2f}), catalog - binary {tmag-np.median(out):+.2f}")
