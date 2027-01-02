"""Figure: eclipsing pair's light over the target's catalog light (eclipse_source_check.csv), before and after the 12-30 J2312 refit."""
import csv, glob, sys
import numpy as np
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
O = "outputs/candidates/"
rows = {r["designation"][:5]: float(r["binary_over_catalog_flux"]) for r in csv.DictReader(open(O + "eclipse_source/eclipse_source_check.csv"))}
def depth(f, i):
    z = np.load(f); m, p = z["model"][i], np.abs(z["phase"]); return m[(p > .08) & (p < .14)].mean() - m[p < .015].mean()
new = rows["J2312"] * 0.1515 / depth(glob.glob(O + "J2312*/*_design_bfinal_n5000.npz")[0], 0)
print(f"J2312 new ratio {new:.3f}")
items = [("J2312, Dec 26 fit", rows["J2312"], 0), ("J2312, Dec 30 fit", new, 1)] + [(s, rows[s], 1) for s in ("J0739", "J1419", "J2218", "J0459", "J2209")]
fig, ax = plt.subplots(figsize=(7.2, 3.6))
for y, (n, v, ok) in enumerate(items[::-1]):
    ax.plot([0, v], [y, y], color="0.8", lw=1.5, zorder=1)
    ax.plot(v, y, "o", ms=9, color="#2a78d6" if ok else "#d03b3b"); ax.text(v + .04, y, f"{v:.2f}", va="center")
ax.axvline(1, color="0.3", lw=1); ax.axvspan(.93, 1.07, color="0.92", zorder=0)
ax.set_yticks(range(len(items)), [i[0] for i in items[::-1]]); ax.set_xlim(0, 1.7)
ax.set_xlabel("light of the eclipsing pair / star's catalog TESS light")
ax.set_title("Above 1 is impossible; below 1 means other light in the image", fontsize=10, loc="left")
ax.spines[["top", "right"]].set_visible(False); fig.tight_layout(); fig.savefig(sys.argv[1], dpi=170)
