"""Step 15 - Second reference: Litto3D (SHOM/IGN topo-bathymetric LiDAR) versus LiDAR HD and the SWOT/S2 DEMs.

* LiDAR HD and Litto3D are compared on the intertidal domain (10 m and 50 m): their difference measures
  the reference uncertainty plus the real morphological change between the two surveys;
* the SWOT direct DEM (50 m) and the Sentinel-2 DEMs (10 m) are validated against Litto3D on the same
  cells as against LiDAR HD, and against Litto3D alone on the cells LiDAR HD does not cover (water at
  the LiDAR HD flight), which Litto3D sees with its bathymetric channel.
Outputs: results/tables/litto3d_*_<site>.csv/json

Usage: python scripts/15_second_reference.py arcachon
"""

import json
import sys

import numpy as np
import pandas as pd
import rasterio
from common import DATA, TABLES, site

from swot_coastal import stats
from swot_coastal.gridding import block_reduce

name = sys.argv[1] if len(sys.argv) > 1 else "arcachon"
s = site(name)
f = int(s["swot_res_m"] / s["grid_res_m"])
work = DATA / "work" / name
rd = DATA / "reference" / name
with rasterio.open(rd / "ref_litto3d_10m_mean.tif") as src:
    lit10 = src.read(1)
with rasterio.open(rd / "ref_litto3d_10m_std.tif") as src:
    lstd10 = src.read(1)
with rasterio.open(rd / "ref_lidarhd_10m_mean.tif") as src:
    hd10 = src.read(1)
sw = np.load(work / "axis1_swot_arrays.npz")
dem1, ref50, dom50 = sw["dem1"], sw["ref50"], sw["dom50"]
s2 = np.load(work / "axis1_s2_arrays.npz") if (work / "axis1_s2_arrays.npz").exists() else None
LO, HI = s.get("validation_low_ign69", -1.0), s["intertidal_range_ign69"][1]
lit50 = block_reduce(np.where(np.isfinite(lit10), lit10, np.nan), f, np.nanmean, min_valid=0.8)[: dem1.shape[0], : dem1.shape[1]]
relief50 = block_reduce(lit10, f, np.nanstd, min_valid=0.8)[: dem1.shape[0], : dem1.shape[1]]
out = {"site": name}
rows = []


def add(label, est, ref, mask):
    m = mask & np.isfinite(est) & np.isfinite(ref)
    st = stats.error_stats(est[m], ref[m])
    rows.append({"comparison": label, **st, "frac_abs_gt_1m": float(np.mean(np.abs(est[m] - ref[m]) > 1)) if m.any() else np.nan})
    return st


# 1. reference against reference (domain of the LiDAR HD validation, 50 m and 10 m)
add("lidarhd_minus_litto3d_50m_domain", ref50, lit50, dom50)
dom10 = s2["dom10"] if s2 is not None else None
if dom10 is not None:
    add("lidarhd_minus_litto3d_10m_domain", hd10, lit10, dom10)
flat50 = dom50 & (relief50 < 0.1)
add("lidarhd_minus_litto3d_50m_flat", ref50, lit50, flat50)
# 2. SWOT direct DEM against both references on the same cells
common = dom50 & np.isfinite(lit50)
out["swot_vs_lidarhd_common"] = add("swot_minus_lidarhd_common", dem1, ref50, common)
out["swot_vs_litto3d_common"] = add("swot_minus_litto3d_common", dem1, lit50, common)
add("swot_minus_litto3d_common_flat", dem1, lit50, common & (relief50 < 0.1))
# 2b. consensus reference: cells where the two LiDAR surveys agree within 0.5 m (both saw the same ground,
# no water at either flight, no change between the surveys); reference = mean of the two
cons = common & (np.abs(ref50 - lit50) < 0.5)
refc = 0.5 * (ref50 + lit50)
out["consensus_fraction_of_domain"] = float(cons.sum() / max(1, common.sum()))
out["swot_vs_consensus"] = add("swot_minus_consensus", dem1, refc, cons)
if "demf" in sw.files:
    out["swot_filtered_vs_consensus"] = add("swot_filtered_minus_consensus", sw["demf"], refc, cons)
    out["swot_filtered_vs_lidarhd"] = add("swot_filtered_minus_lidarhd_common", sw["demf"], ref50, common)
add("swot_minus_consensus_flat", dem1, refc, cons & (relief50 < 0.1))
# 3. cells without LiDAR HD validation (water at the HD flight) but inside the intertidal range in Litto3D
# lower bound: lowest astronomical tide (the LiDAR HD domain starts at LO, Litto3D sees below it)
lag = np.isfinite(dem1) & ~dom50 & np.isfinite(lit50) & (lit50 >= s["intertidal_range_ign69"][0]) & (lit50 <= HI)
if "lagoon_polygon" in s:
    from shapely import contains_xy
    from shapely.geometry import Polygon

    from swot_coastal import datum
    from swot_coastal.gridding import Grid

    lo0, la0, lo1, la1 = s["bbox"]
    x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
    g50 = Grid.from_bounds(min(x), min(y), max(x), max(y), s["grid_res_m"]).coarsen(f)
    poly = s["lagoon_polygon"]
    px, py = datum.to_lambert93([p[0] for p in poly], [p[1] for p in poly])
    X, Y = g50.centers()
    lag &= contains_xy(Polygon(zip(px, py)), X, Y)[: dem1.shape[0], : dem1.shape[1]]
out["swot_vs_litto3d_outside_lidarhd"] = add("swot_minus_litto3d_cells_not_in_lidarhd_domain", dem1, lit50, lag)
out["n_cells_added_by_litto3d"] = int(lag.sum())
out["n_cells_domain"] = int(dom50.sum())
# 4. Sentinel-2 DEMs (10 m)
if s2 is not None:
    for k in ("z_wl", "z_cal"):
        add(f"s2_{k}_minus_lidarhd_10m", s2[k], hd10, dom10 & np.isfinite(lit10))
        add(f"s2_{k}_minus_litto3d_10m", s2[k], lit10, dom10 & np.isfinite(lit10))
tab = pd.DataFrame(rows)
tab.to_csv(TABLES / f"litto3d_validation_{name}.csv", index=False)
out["litto3d_cover_of_domain"] = float((dom50 & np.isfinite(lit50)).sum() / dom50.sum())
(TABLES / f"litto3d_summary_{name}.json").write_text(json.dumps(out, indent=1, default=float))
np.savez_compressed(work / "litto3d_arrays.npz", lit50=lit50.astype(np.float32), relief50=relief50.astype(np.float32))
print(tab.round(3).to_string(index=False), flush=True)
print(json.dumps({k: v for k, v in out.items() if not isinstance(v, dict)}, indent=1), flush=True)
