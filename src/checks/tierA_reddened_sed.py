"""Reddened single-blackbody SED (T and A_V free) of the tier-A stars from cached photometry, for use while the Gaia archive is
blocked (src/crossmatch/sed_extinction_fit.py is the online version). BP and RP come from the cached G and BP-RP with
G - RP = 0.64 x - 0.066 x^2 (assumed approximation, +- 0.1 mag, so the optical points carry 0.1 mag). BP..W2 are fitted.
Usage: .venv-phoebe/bin/python src/checks/tierA_reddened_sed.py OUT.csv
"""
import csv, sys
import numpy as np
B = {"BP": (.511, 3552., 1.002), "G": (.622, 3229., .789), "RP": (.777, 2555., .589), "J": (1.235, 1594., .243),
     "H": (1.662, 1024., .131), "K": (2.159, 666.7, .078), "W1": (3.35, 309.54, .039), "W2": (4.60, 171.79, .026),
     "W3": (11.56, 31.674, .04), "W4": (22.09, 8.363, .025)}
L, Z, K = (np.array([b[i] for b in B.values()]) for i in range(3))
bnu = lambda l, T: 1 / (l ** 3 * np.expm1(14387.77 / (l * T)))
T = np.exp(np.linspace(np.log(2500), np.log(40000), 280)); A = np.arange(0, 12.01, .05)
aw = {r["designation"]: r for r in csv.DictReader(open("outputs/crossmatch/dd1_support_cache/allwise.csv"))}
rows = []
for r in csv.DictReader(open("outputs/crossmatch/candidates_all_in_one.csv")):
    if r["tier"] != "A" or r["designation"] not in aw or not r["bp_rp"]: continue
    w, g, x = aw[r["designation"]], float(r["Gmag"]), float(r["bp_rp"]); rp = g - (.64 * x - .066 * x * x)
    m = np.array([rp + x, g, rp] + [float(w[c + "mag"]) for c in ("J", "H", "K", "W1", "W2", "W3", "W4")])
    e = np.array([.1] * 3 + [max(float(w["e_" + c + "mag"] or .1), .03) for c in ("J", "H", "K", "W1", "W2", "W3", "W4")])
    F = Z * 10 ** (-.4 * m); S = F * .921 * e; f = slice(0, 8)
    M = bnu(L[None, None], T[None, :, None]) * 10 ** (-.4 * A[:, None, None] * K)
    a = (M[..., f] * F[f] / S[f] ** 2).sum(-1) / (M[..., f] ** 2 / S[f] ** 2).sum(-1)
    c = (((F[f] - a[..., None] * M[..., f]) / S[f]) ** 2).sum(-1)
    i, j = np.unravel_index(c.argmin(), c.shape); ok = c < c.min() + 2.3 * max(1, c.min() / 5); mod = a[i, j] * M[i, j]
    t1 = float(r["T1_K"] or 0); jt = np.abs(T - t1).argmin(); it = c[:, jt].argmin(); m1 = a[it, jt] * M[it, jt]
    rows.append(dict(designation=r["designation"], T_fit=round(T[j]), T_lo=round(T[ok.any(0)].min()), T_hi=round(T[ok.any(0)].max()), Av=round(A[i], 2),
                     chi2=round(c.min(), 1), W3_ratio=round(F[8] / mod[8], 2), W4_ratio=round(F[9] / mod[9], 2), W4_sigma=round((F[9] - mod[9]) / S[9], 1),
                     T1_used=t1, chi2_at_T1=round(c[:, jt].min(), 1), Av_at_T1=round(A[it], 2), W4_ratio_at_T1=round(F[9] / m1[9], 2), chi2_noext=round(c[0].min(), 1), T_noext=round(T[c[0].argmin()])))
    print(rows[-1])
w = csv.DictWriter(open(sys.argv[1], "w"), rows[0]); w.writeheader(); w.writerows(rows)
