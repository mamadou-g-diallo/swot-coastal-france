"""Diagnostic: SWOT DEM errors versus the relief of the surrounding *land* (a priori layover risk),
the PIXC water fraction and the predicted sigma.

Land relief = elevation range of the land DEM (LiDAR HD cells above the highest astronomical tide only,
never the flats themselves) within a radius R around each 50-m cell: steep banks and hills near a flat
send radar echoes at the same range as the flat (layover) and bias its height.
Usage: python scripts/diagnostics/layover_check.py brest
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import rasterio
from scipy.ndimage import maximum_filter

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import DATA, TABLES, site  # noqa: E402

from swot_coastal import intertidal, stats  # noqa: E402
from swot_coastal.gridding import block_reduce  # noqa: E402

name = sys.argv[1] if len(sys.argv) > 1 else "brest"
s = site(name)
work = DATA / "work" / name
z = np.load(work / "axis1_swot_arrays.npz")
dem, ref, dom = z["dem1"], z["ref50"], z["dom50"]
with rasterio.open(DATA / "reference" / name / "ref_lidarhd_10m_mean.tif") as src:
    hd10 = src.read(1)
HAT = s["intertidal_range_ign69"][1]
land50 = block_reduce(np.where(hd10 > HAT, hd10, np.nan), 5, np.nanmax, 0.1)[: dem.shape[0], : dem.shape[1]]
fill_hi = np.where(np.isfinite(land50), land50, -99)
rows = []
for R in (100, 250, 500):
    k = 2 * int(R / 50) + 1
    lmax = maximum_filter(fill_hi, size=k)
    relief = np.where(lmax > -99, lmax - HAT, 0.0)  # height of the highest land within R above HAT
    for lo, hi in ((0, 2), (2, 5), (5, 10), (10, 20), (20, 999)):
        m = dom & np.isfinite(dem) & (relief >= lo) & (relief < hi)
        st = stats.error_stats(dem[m], ref[m])
        rows.append({"radius_m": R, "land_above_hat_lo": lo, "land_above_hat_hi": hi, "n": st["n"],
                     "frac_domain": m.sum() / (dom & np.isfinite(dem)).sum(), "median": st["median"],
                     "nmad": st["nmad"], "rmse": st["rmse"],
                     "frac_gt1": float(np.mean(np.abs(dem[m] - ref[m]) > 1)) if st["n"] else np.nan})
t = pd.DataFrame(rows)
t.to_csv(TABLES / f"diagnostic_layover_{name}.csv", index=False)
print(t.round(3).to_string(index=False), flush=True)
# water fraction of the PIXC classification (median over the low-tide passes where the cell emerged)
passes = pd.read_csv(TABLES / f"axis1_passes_{name}.csv")
passes = passes[np.isfinite(passes["tide_ign69"]) & (passes["tide_ign69"] <= s["low_tide_max_ign69"])]
W = []
for r in passes.itertuples():
    q = np.load(work / "passes" / f"{r.granule}.npz", allow_pickle=True)
    em = intertidal.emerged_cells(q["h"], q["nmad"], q["count"], r.tide_ign69, k=2.0, floor=s["emerged_margin_m"])
    W.append(np.where(em, q["water"], np.nan))
import warnings  # noqa: E402

with warnings.catch_warnings():
    warnings.simplefilter("ignore", RuntimeWarning)
    wf = np.nanmedian(np.stack(W), axis=0)
rows = []
for lo, hi in ((0, 0.1), (0.1, 0.5), (0.5, 0.9), (0.9, 1.01)):
    m = dom & np.isfinite(dem) & (wf >= lo) & (wf < hi)
    st = stats.error_stats(dem[m], ref[m])
    rows.append({"water_frac_lo": lo, "water_frac_hi": hi, "n": st["n"], "median": st["median"], "nmad": st["nmad"],
                 "rmse": st["rmse"]})
print(pd.DataFrame(rows).round(3).to_string(index=False), flush=True)
