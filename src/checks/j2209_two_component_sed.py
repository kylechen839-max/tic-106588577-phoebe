"""J2209: can the eclipsing pair (27% of the TESS light, 12-30) and a second source explain the blended SED, and which of
them could own the W4 excess? Reddened blackbodies, one A_V for both; BP and RP are reconstructed from G and BP-RP
(G - RP = 1.18 at BP-RP 2.5, assumed +- 0.1), so the optical points carry a 0.1 mag error. T is used only for the light ratio.
Usage: .venv-phoebe/bin/python src/checks/j2209_two_component_sed.py OUT.png OUT.json
"""
import json, sys
import numpy as np
from scipy.optimize import nnls
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

SHARE = 0.27            # pair / total light in the TESS band (outputs/candidates/eclipse_source)
G, BPRP, GRP = 13.3835, 2.5038, 1.18
mag = {"BP": (G - GRP + BPRP, .1), "G": (G, .1), "RP": (G - GRP, .1), "J": (10.05, .03), "H": (9.448, .03), "K": (9.138, .03),
       "W1": (8.817, .03), "W2": (8.647, .03), "W3": (8.175, .03), "W4": (7.191, .093)}
#        lambda (um), zero point (Jy), A_lambda/A_V (Wang & Chen 2019; W3, W4 approximate)
B = {"BP": (.511, 3552., 1.002), "G": (.622, 3229., .789), "RP": (.777, 2555., .589), "J": (1.235, 1594., .243),
     "H": (1.662, 1024., .131), "K": (2.159, 666.7, .078), "W1": (3.35, 309.54, .039), "W2": (4.60, 171.79, .026),
     "W3": (11.56, 31.674, .04), "W4": (22.09, 8.363, .025)}
L, Z, K = (np.array([B[b][i] for b in B]) for i in range(3))
F = Z * 10 ** (-.4 * np.array([mag[b][0] for b in B])); S = F * .921 * np.array([mag[b][1] for b in B])
bnu = lambda l, T: 1 / (l ** 3 * np.expm1(14387.77 / (l * T)))
TESS = (.80, .56)
fit = np.arange(8)      # BP..W2; W3 and W4 are predicted
Tg = np.exp(np.linspace(np.log(2500), np.log(30000), 90)); Avs = np.arange(0, 14.01, .1)

def single():
    best = (np.inf,)
    for av in Avs:
        e = 10 ** (-.4 * av * K)
        for T in Tg:
            m = bnu(L, T) * e; a = np.sum(m[fit] * F[fit] / S[fit] ** 2) / np.sum((m[fit] / S[fit]) ** 2)
            c = np.sum(((F - a * m)[fit] / S[fit]) ** 2)
            if c < best[0]: best = (c, av, T, a * m)
    return best

def double(Tp):
    """pair at temperature Tp with SHARE of the TESS light, second source at T2"""
    best = (np.inf,)
    for av in Avs:
        e, et = 10 ** (-.4 * av * K), 10 ** (-.4 * av * TESS[1])
        mp, tp = bnu(L, Tp) * e, bnu(TESS[0], Tp) * et
        for T in Tg:
            ms, ts = bnu(L, T) * e, bnu(TESS[0], T) * et
            m = SHARE * mp / tp + (1 - SHARE) * ms / ts
            a = np.sum(m[fit] * F[fit] / S[fit] ** 2) / np.sum((m[fit] / S[fit]) ** 2)
            c = np.sum(((F - a * m)[fit] / S[fit]) ** 2)
            if c < best[0]: best = (c, av, T, a * m, a * SHARE * mp / tp)
    return best

s = single(); ex = lambda m: ((F[8] / m[8], (F[8] - m[8]) / S[8]), (F[9] / m[9], (F[9] - m[9]) / S[9]))
print(f"one source: chi2 {s[0]:.1f} (5 dof), A_V {s[1]:.1f}, T {s[2]:.0f} K; W3 {ex(s[3])[0][0]:.2f}x, W4 {ex(s[3])[1][0]:.2f}x ({ex(s[3])[1][1]:.1f} sigma)")
out = {"single": dict(chi2=s[0], Av=s[1], T=s[2], W4_ratio=ex(s[3])[1][0], W4_sigma=ex(s[3])[1][1])}
c = np.sum(((F[3:7] - (lambda m: m * np.sum(m * F[3:7] / S[3:7] ** 2) / np.sum((m / S[3:7]) ** 2))(bnu(L[3:7], 3350))) / S[3:7]) ** 2)
res = []
for Tp in (3000, 3350, 4000, 5000, 6000, 8000, 10000, 15000, 25000):
    d = double(Tp); q = d[4][9]
    res.append(dict(T_pair=Tp, chi2=d[0], Av=d[1], T_second=d[2], pair_share_W1=d[4][6] / d[3][6], pair_share_W4=q / d[3][9],
                    W4_ratio=ex(d[3])[1][0], W4_sigma=ex(d[3])[1][1], W4_excess_over_pair_photosphere=(F[9] - d[3][9]) / q))
    r = res[-1]; print(f"pair {Tp:5d} K: chi2 {d[0]:7.1f}, A_V {d[1]:4.1f}, second {d[2]:6.0f} K; pair share W1 {r['pair_share_W1']:.2f}, W4 {r['pair_share_W4']:.2f}; "
                       f"W4 {r['W4_ratio']:.2f}x ({r['W4_sigma']:.1f} sigma); if the pair owns it: 1 + {r['W4_excess_over_pair_photosphere']:.1f}x")
out["double"] = res; json.dump(out, open(sys.argv[2], "w"), indent=1, default=float)
b = min(res, key=lambda r: r["chi2"]); d = double(b["T_pair"]); av = d[1]
fig, ax = plt.subplots(figsize=(7, 4.2)); l = np.geomspace(.45, 26, 200); kk = np.exp(np.interp(np.log(l), np.log(L), np.log(K)))
def curve(T, at_pair):
    i = 6; ref = d[4][i] if at_pair else (d[3] - d[4])[i]
    return ref * bnu(l, T) / bnu(L[i], T) * 10 ** (-.4 * av * (kk - K[i]))
c1, c2 = curve(b["T_pair"], True), curve(d[2], False)
ax.plot(l, c1 * 1e3, color="#2a78d6", label=f"eclipsing pair, {b['T_pair']} K"); ax.plot(l, c2 * 1e3, color="#eb6834", label=f"second source, {d[2]:.0f} K")
ax.plot(l, (c1 + c2) * 1e3, color="0.3", label=f"sum, A$_V$ {av:.1f}"); ax.errorbar(L, F * 1e3, S * 1e3, fmt="o", color="k", ms=5, label="Gaia, 2MASS, WISE")
ax.set(xscale="log", yscale="log", xlabel="wavelength (µm)", ylabel="flux (mJy)", ylim=(3, 400)); ax.legend(frameon=False, fontsize=9)
ax.set_title(f"J2209: W4 stays {b['W4_ratio']:.1f}× above both stars together", loc="left", fontsize=11); ax.spines[["top", "right"]].set_visible(False)
fig.tight_layout(); fig.savefig(sys.argv[1], dpi=170)
