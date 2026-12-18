"""Step 11 - Axis 1: intertidal DEM from SWOT direct heights, and validation against LiDAR HD.

* A 50-m cell is *emerged* in a pass when its median NGF-IGN69 height exceeds the tide
  level by max(0.20 m, 2 x NMAD/sqrt(n)); its height is then a topographic measurement.
* DEM = median of the emerged heights over all passes (and a stricter version requiring
  at least 2 passes).
* Validation domain: LiDAR HD cells (50 m mean of the 10-m means) between -1.0 m and the
  highest astronomical tide (2.9 m IGN69), excluding cells that were under water at the
  LiDAR flight (flat surfaces) and cells with < 80 % valid LiDAR coverage.
* Error budget per pass: bias/NMAD of emerged cells vs cross-track distance, tide level,
  height above water.
Outputs: results/tables/axis1_swot_*.csv, <DATA>/work/<site>/dem_swot_50m.tif (+ figures data).

Usage: python scripts/11_axis1_dem.py arcachon
"""

import json
import sys

import numpy as np
import pandas as pd
from common import DATA, TABLES, site

from swot_coastal import datum, intertidal, stats
from swot_coastal.gridding import Grid, block_reduce, write_geotiff

name = sys.argv[1] if len(sys.argv) > 1 else "arcachon"
s = site(name)
lo0, la0, lo1, la1 = s["bbox"]
x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
g10 = Grid.from_bounds(min(x), min(y), max(x), max(y), s["grid_res_m"])
f = int(s["swot_res_m"] / s["grid_res_m"])
g = g10.coarsen(f)
work = DATA / "work" / name
import rasterio  # noqa: E402

with rasterio.open(DATA / "reference" / name / "ref_lidarhd_10m_mean.tif") as src:
    ref10 = src.read(1)
with rasterio.open(DATA / "reference" / name / "ref_lidarhd_10m_std.tif") as src:
    std10 = src.read(1)
LO, HI = s.get("validation_low_ign69", -1.0), s["intertidal_range_ign69"][1]
water_at_flight = (std10 < 0.02) & (ref10 < s.get("flight_water_max_ign69", -0.9))
valid10 = np.isfinite(ref10) & ~water_at_flight
ref10_dom = np.where(valid10, ref10, np.nan)
ref50 = block_reduce(ref10_dom, f, np.nanmean, min_valid=0.8)
ref50 = ref50[: g.ny, : g.nx]

def polygon_mask(grid, poly_lonlat):
    from shapely import contains_xy
    from shapely.geometry import Polygon

    px, py = datum.to_lambert93([p[0] for p in poly_lonlat], [p[1] for p in poly_lonlat])
    X, Y = grid.centers()
    return contains_xy(Polygon(zip(px, py)), X, Y)


lagoon50 = polygon_mask(g, s["lagoon_polygon"])
dom50 = np.isfinite(ref50) & (ref50 >= LO) & (ref50 <= HI) & lagoon50
T_LOW = s["low_tide_max_ign69"]
MARGIN = s["emerged_margin_m"]

passes = pd.read_csv(TABLES / f"axis1_passes_{name}.csv")
H, E, CT, LV, WF, SG = [], [], [], [], [], []
keep = []
for r in passes.itertuples():
    z = np.load(work / "passes" / f"{r.granule}.npz", allow_pickle=True)
    if not np.isfinite(r.tide_ign69):
        continue
    h, nm, cn = z["h"], z["nmad"], z["count"]
    em = intertidal.emerged_cells(h, nm, cn, r.tide_ign69, k=2.0, floor=MARGIN)
    H.append(h.astype(np.float32))
    E.append(em)
    CT.append(z["ct"].astype(np.float32))
    WF.append(z["water"].astype(np.float32))
    SG.append(z["sigma"].astype(np.float32) if "sigma" in z.files else np.full(h.shape, np.nan, np.float32))
    LV.append(r.tide_ign69)
    keep.append(r)
H, E, CT = np.stack(H), np.stack(E), np.stack(CT)
LV = np.array(LV)
low = LV <= T_LOW
dem1, n_em = intertidal.combine_passes(H[low], E[low], min_passes=1)
dem2, _ = intertidal.combine_passes(H[low], E[low], min_passes=2)
# filtered variant (fixed rule, same for all sites): per pass, predicted sigma <= 0.3 m; per cell, the PIXC
# classifies the emerged surface as water (bright wet sediment) in the majority of the emerged passes. It
# removes the land-like cells (rocky shores, banks, layover from nearby slopes), see scripts/diagnostics
WF, SG = np.stack(WF), np.stack(SG)
import warnings  # noqa: E402

with warnings.catch_warnings():
    warnings.simplefilter("ignore", RuntimeWarning)
    wet_frac = np.nanmedian(np.where(E[low], WF[low], np.nan), axis=0)
SIG_MAX, WET_MIN = 0.3, 0.5
demf, _ = intertidal.combine_passes(H[low], E[low] & ~(SG[low] > SIG_MAX), min_passes=1)
demf = np.where(wet_frac >= WET_MIN, demf, np.nan)

# sensitivity of the DEM to the low-tide threshold (all other settings fixed)
sens = []
for T in s.get("sensitivity_tide_levels", (-1.0, -0.75, -0.5, -0.25, 0.0, 0.25, 0.5, 1.0, 9.9)):
    sel = LV <= T
    if sel.sum() == 0:
        continue
    d_, _ = intertidal.combine_passes(H[sel], E[sel], min_passes=1)
    m_ = dom50 & np.isfinite(d_)
    st_ = stats.error_stats(d_[m_], ref50[m_])
    sens.append({"tide_max_ign69": T, "n_passes": int(sel.sum()), "coverage": m_.sum() / dom50.sum(),
                 "bias": st_["bias"], "median": st_["median"], "std": st_["std"], "rmse": st_["rmse"],
                 "nmad": st_["nmad"]})
pd.DataFrame(sens).to_csv(TABLES / f"axis1_swot_sensitivity_tide_{name}.csv", index=False)
print(pd.DataFrame(sens).round(3).to_string(index=False), flush=True)
write_geotiff(work / "dem_swot_50m.tif", dem1.astype(np.float32), g)
write_geotiff(work / "dem_swot_50m_n.tif", n_em.astype(np.float32), g)
np.savez_compressed(work / "axis1_swot_arrays.npz", dem1=dem1, dem2=dem2, demf=demf, wet_frac=wet_frac, n_em=n_em,
                    ref50=ref50, dom50=dom50)

# --- global validation
res = {}
for label, dem in (("swot_direct_min1pass", dem1), ("swot_direct_min2pass", dem2), ("swot_direct_filtered", demf)):
    m = dom50 & np.isfinite(dem)
    st = stats.error_stats(dem[m], ref50[m])
    st["coverage_of_domain"] = float(m.sum() / dom50.sum())
    st["frac_abs_gt_1m"] = float(np.mean(np.abs(dem[m] - ref50[m]) > 1)) if m.any() else np.nan
    res[label] = st
# reference-elevation dependent errors
m = dom50 & np.isfinite(dem1)
bins = stats.binned_stats(ref50[m], dem1[m] - ref50[m], np.arange(LO, HI + 0.6, 0.5))
pd.DataFrame(bins).to_csv(TABLES / f"axis1_swot_error_vs_elevation_{name}.csv", index=False)

# --- per-pass error budget (emerged cells only)
rows = []
for k, r in enumerate(keep):
    m = E[k] & dom50
    st = stats.error_stats(H[k][m], ref50[m])
    rows.append({"granule": r.granule, "pass": r._2, "time": r.time, "tide_ign69": r.tide_ign69,
                 "emerged_cells": int(m.sum()), "emerged_frac_domain": float(m.sum() / dom50.sum()),
                 "bias": st["bias"], "nmad": st["nmad"], "rmse": st["rmse"], "median": st["median"]})
pp = pd.DataFrame(rows)
pp.to_csv(TABLES / f"axis1_swot_per_pass_{name}.csv", index=False)

# --- error vs cross-track (emerged cells of the low-tide passes used in the DEM)
allm = E[low] & dom50[None]
d = (H[low] - ref50[None])[allm]
ct = CT[low][allm] / 1000
ctb = stats.binned_stats(ct, d, np.arange(0, 66, 5))
pd.DataFrame(ctb).to_csv(TABLES / f"axis1_swot_error_vs_crosstrack_{name}.csv", index=False)
# --- error vs height above the water level
above = (H[low] - LV[low][:, None, None])[allm]
ab = stats.binned_stats(above, d, np.array([0.2, 0.4, 0.6, 0.8, 1.0, 1.5, 2.0, 3.0, 5.0]))
pd.DataFrame(ab).to_csv(TABLES / f"axis1_swot_error_vs_above_water_{name}.csv", index=False)

# --- error vs sub-cell relief (std of the 10-m LiDAR values inside each 50-m cell)
relief = block_reduce(ref10_dom, f, np.nanstd, min_valid=0.5)[: g.ny, : g.nx]
m = dom50 & np.isfinite(dem1)
rb = []
for a_, b_ in ((0, 0.1), (0.1, 0.25), (0.25, 0.5), (0.5, 1.0), (1.0, 99)):
    k = m & (relief >= a_) & (relief < b_)
    st = stats.error_stats(dem1[k], ref50[k])
    rb.append({"relief_lo": a_, "relief_hi": b_, "n": st["n"], "median": st["median"], "nmad": st["nmad"],
               "rmse": st["rmse"], "frac_abs_gt_1m": float(np.mean(np.abs(dem1[k] - ref50[k]) > 1)) if st["n"] else np.nan})
pd.DataFrame(rb).to_csv(TABLES / f"axis1_swot_error_vs_relief_{name}.csv", index=False)
print(pd.DataFrame(rb).round(3).to_string(index=False), flush=True)
d_all = (dem1 - ref50)[m]
outl = {"frac_abs_gt_0p5": float(np.mean(np.abs(d_all) > 0.5)), "frac_abs_gt_1": float(np.mean(np.abs(d_all) > 1)),
        "frac_abs_gt_2": float(np.mean(np.abs(d_all) > 2))}

# --- emerged cells that are actually below the tide (classification check): fraction of all cells
summary = {"site": name, "n_passes": len(keep), "n_passes_used": int(low.sum()), "tide_max": T_LOW,
           "n_passes_low_tide_below_0m": int((LV < 0).sum()),
           "domain_cells_50m": int(dom50.sum()), "validation": res, "outliers": outl}
(TABLES / f"axis1_swot_summary_{name}.json").write_text(json.dumps(summary, indent=1))
pd.DataFrame(res).T.to_csv(TABLES / f"axis1_swot_validation_{name}.csv")
print(json.dumps(summary, indent=1), flush=True)
print(pp.sort_values("tide_ign69").to_string(index=False), flush=True)
print(pd.DataFrame(ctb).to_string(index=False), flush=True)
print(pd.DataFrame(ab).to_string(index=False), flush=True)
