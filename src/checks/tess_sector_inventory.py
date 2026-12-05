"""Which TESS sectors cover each tier-A candidate, which have FFI cubes on the public AWS mirror,
and which are already in the candidate's per-sector FFI light curve (ffi/<des>_raw.txt).

usage: .venv-tess/bin/python src/checks/tess_sector_inventory.py [OUT_CSV]
"""
import sys, re
from pathlib import Path
import numpy as np, pandas as pd, requests
from astropy.coordinates import SkyCoord
from tess_stars2px import tess_stars2px_function_entry

ROOT = Path(__file__).resolve().parents[2]
URL = "https://stpubdata.s3.amazonaws.com/tess/public/mast/tess-s{:04d}-{}-{}-cube.fits"
d = pd.read_csv(ROOT / "outputs/crossmatch/candidates_all_in_one.csv")
d = d[d.tier == "A"]
rows = []
for _, r in d.iterrows():
    des = r.designation
    m = re.match(r"J(\d\d)(\d\d)(\d\d\.\d+)([+-]\d\d)(\d\d)(\d\d\.\d+)", des)
    c = SkyCoord(f"{m[1]}h{m[2]}m{m[3]}s {m[4]}d{m[5]}m{m[6]}s")
    tic = int(r.tic) if pd.notna(r.tic) else 0
    res = tess_stars2px_function_entry(tic, c.ra.deg, c.dec.deg)
    have = set()
    raw = ROOT / "outputs/candidates" / des / "ffi" / f"{des}_raw.txt"
    if raw.exists():
        have = set(np.unique(np.genfromtxt(raw, comments="#", usecols=3)).astype(int))
    for sec, cam, ccd in zip(res[3], res[4], res[5]):
        sec, cam, ccd = int(sec), int(cam), int(ccd)
        if sec < 1:
            continue
        try:
            code = requests.head(URL.format(sec, cam, ccd), timeout=15).status_code
        except Exception:
            code = -1
        rows.append(dict(designation=des, sector=sec, camera=cam, ccd=ccd,
                         cube_on_aws=code == 200, in_raw_lc=sec in have, raw_lc_exists=raw.exists()))
        print(des, sec, cam, ccd, code, sec in have, flush=True)
out = pd.DataFrame(rows)
p = Path(sys.argv[1]) if len(sys.argv) > 1 else ROOT / "outputs/crossmatch/tierA_tess_sector_inventory.csv"
out.to_csv(p, index=False)
print("wrote", p)
s = out.groupby("designation").agg(n_sectors=("sector", "size"), on_aws=("cube_on_aws", "sum"),
                                    in_lc=("in_raw_lc", "sum"), lc=("raw_lc_exists", "first"),
                                    max_sector=("sector", "max"))
s["new_on_aws"] = out[out.cube_on_aws & ~out.in_raw_lc & out.raw_lc_exists].groupby("designation").sector.apply(lambda x: ",".join(map(str, x)))
print(s.to_string())
