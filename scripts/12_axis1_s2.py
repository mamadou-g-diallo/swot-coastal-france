"""Step 12 - Axis 1: Sentinel-2 waterline DEMs and SWOT/Sentinel-2 fusion, validated against LiDAR HD.

Two 10-m DEMs are derived from the stack of NDWI water masks:
  (a) waterline threshold: per pixel, the tide level (REFMAR gauge at the S2 overpass time)
      that best separates wet from dry observations -> needs a tide gauge;
  (b) inundation frequency calibrated by SWOT: isotonic mapping frequency -> elevation learned
      on the 50-m cells where the SWOT direct DEM exists -> no tide gauge needed.
Scenes are kept when >= 50 % of the lagoon intertidal domain is cloud-free.

Usage: python scripts/12_axis1_s2.py arcachon
"""

import json
import sys

import numpy as np
import pandas as pd
import rasterio
from common import DATA, TABLES, site

from swot_coastal import datum, intertidal, stats, tide
from swot_coastal.gridding import Grid, block_reduce, write_geotiff
from swot_coastal.progress import Progress

name = sys.argv[1] if len(sys.argv) > 1 else "arcachon"
s = site(name)
lo0, la0, lo1, la1 = s["bbox"]
x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
g10 = Grid.from_bounds(min(x), min(y), max(x), max(y), s["grid_res_m"])
f = int(s["swot_res_m"] / s["grid_res_m"])
g50 = g10.coarsen(f)
work = DATA / "work" / name

with rasterio.open(DATA / "reference" / name / "ref_lidarhd_10m_mean.tif") as src:
    ref10 = src.read(1)
with rasterio.open(DATA / "reference" / name / "ref_lidarhd_10m_std.tif") as src:
    std10 = src.read(1)


def polygon_mask(grid, poly_lonlat):
    from shapely import contains_xy
    from shapely.geometry import Polygon

    px, py = datum.to_lambert93([p[0] for p in poly_lonlat], [p[1] for p in poly_lonlat])
    X, Y = grid.centers()
    return contains_xy(Polygon(zip(px, py)), X, Y)


lagoon10 = polygon_mask(g10, s["lagoon_polygon"])
LO, HI = s.get("validation_low_ign69", -1.0), s["intertidal_range_ign69"][1]
water_at_flight = (std10 < 0.02) & (ref10 < s.get("flight_water_max_ign69", -0.9))
dom10 = np.isfinite(ref10) & ~water_at_flight & (ref10 >= LO) & (ref10 <= HI) & lagoon10
# pixels processed: the lagoon below HAT + 0.5 m (includes channels and flats never seen by LiDAR)
proc10 = lagoon10 & np.isfinite(ref10) & (ref10 <= HI + 0.5)
idx = np.flatnonzero(proc10.ravel())
dom_in_proc = dom10.ravel()[idx]

ser = pd.read_parquet(DATA / "tide" / f"{s['tide_gauge']}.parquet")
inv = pd.read_csv(TABLES / f"inventory_{name}_s2.csv")
# one acquisition = one satellite and day; the tiles (MGRS) of the same acquisition are merged
inv["acq"] = inv["id"].str.split("_").str[0] + "_" + inv["id"].str.split("_").str[2].str[:8]
files = []
for acq, grp in inv.groupby("acq", sort=True):
    ps = [DATA / "s2" / name / f"{i}.npz" for i in grp["id"]]
    ps = [p for p in ps if p.exists()]
    if ps:
        files.append((";".join(grp["id"]), ps))
wet, levels, meta = [], [], []
prog = Progress(len(files), "masques S2")
for k, (iid, ps) in enumerate(files, 1):
    zs = [np.load(p) for p in ps]
    z = zs[0]
    m = zs[0]["mask"].astype(np.float32).ravel()[idx]
    for z_ in zs[1:]:
        m = np.fmax(m, z_["mask"].astype(np.float32).ravel()[idx])  # NaN-aware union of the tiles
    valid_dom = np.isfinite(m[dom_in_proc]).mean()
    t = pd.Timestamp(str(z["datetime"])).tz_localize(None)
    lvl = float(tide.level_at(ser, [t])[0])
    use = bool(valid_dom >= 0.5 and np.isfinite(lvl))
    meta.append({"id": iid, "time": t, "tide_ign69": lvl, "valid_fraction_domain": float(valid_dom),
                 "ndwi_threshold": float(z["threshold"]), "used": use,
                 "water_fraction_domain": float(np.nanmean(m[dom_in_proc])) if valid_dom > 0 else np.nan})
    if use:
        wet.append(m.astype(np.float16))
        levels.append(lvl)
    prog(k, f"{iid} marée {lvl:+.2f} valide {valid_dom:.0%}")
meta = pd.DataFrame(meta)
meta.to_csv(TABLES / f"axis1_s2_scenes_{name}.csv", index=False)
W = np.stack(wet)
L = np.array(levels)
print(f"{len(L)} scènes retenues sur {len(files)}; niveaux {L.min():.2f} .. {L.max():.2f} m", flush=True)

# (a) waterline threshold, in chunks
z_wl = np.full(idx.size, np.nan)
freq = np.full(idx.size, np.nan)
err = np.zeros(idx.size, np.int16)
status = np.zeros(idx.size, np.int8)
nval = np.zeros(idx.size, np.int16)
step = 100_000
for a in range(0, idx.size, step):
    o = intertidal.waterline_threshold(W[:, a:a + step], L)
    z_wl[a:a + step], err[a:a + step] = o["z"], o["errors"]
    status[a:a + step], nval[a:a + step] = o["status"], o["n"]
    freq[a:a + step], _ = intertidal.inundation_frequency(W[:, a:a + step])


def to_grid(v, fill=np.nan, dtype=np.float32):
    out = np.full(g10.ny * g10.nx, fill, dtype=dtype)
    out[idx] = v
    return out.reshape(g10.shape)


Z_wl = to_grid(z_wl)
F = to_grid(freq)
ERR = to_grid(err, 0, np.float32)
NV = to_grid(nval, 0, np.float32)
# consistency: misclassification rate at the optimum (clouds/turbidity/wet sand); keep <= 15 %
with np.errstate(invalid="ignore", divide="ignore"):
    err_rate = ERR / np.maximum(NV, 1)
Z_wl_clean = np.where(err_rate <= 0.15, Z_wl, np.nan)

# (b) frequency calibrated by SWOT direct DEM (50 m)
sw = np.load(work / "axis1_swot_arrays.npz")
dem50 = sw["demf"] if "demf" in sw.files else sw["dem1"]  # filtered SWOT DEM (step 11) as calibration
F50 = block_reduce(F, f, np.nanmean, 0.8)[: g50.ny, : g50.nx]
lagoon50 = polygon_mask(g50, s["lagoon_polygon"])
train = np.isfinite(F50) & np.isfinite(dem50) & lagoon50 & (F50 > 0.02) & (F50 < 0.98)
model, Z_cal = intertidal.calibrate_frequency(F50[train], dem50[train], freq_all=F)
# frequencies 0 or 1 are outside the observable range (always dry / always wet): no elevation
Z_cal = np.where((F > 0.0) & (F < 1.0), Z_cal, np.nan)
# same calibration but with the gauge levels (empirical quantile of the S2 sampling) for reference
for nm_, arr in (("wl", Z_wl_clean), ("cal", Z_cal), ("freq", F)):
    write_geotiff(work / f"s2_{nm_}_10m.tif", arr.astype(np.float32), g10)

res = {}
for label, arr in (("s2_waterline_gauge", Z_wl_clean), ("s2_frequency_swot_calibrated", Z_cal)):
    m = dom10 & np.isfinite(arr)
    st = stats.error_stats(arr[m], ref10[m])
    st["coverage_of_domain"] = float(m.sum() / dom10.sum())
    res[label] = st
    eb = stats.binned_stats(ref10[m], arr[m] - ref10[m], np.arange(LO, HI + 0.6, 0.5))
    pd.DataFrame(eb).to_csv(TABLES / f"axis1_{label}_error_vs_elevation_{name}.csv", index=False)
# restricted to the elevation range actually sampled by the S2 tide levels (a waterline method cannot
# resolve elevations above the highest level observed), for a fair comparison of the methods
obs = dom10 & (ref10 >= L.min()) & (ref10 <= L.max())
for label, arr in (("s2_waterline_gauge_observable_range", Z_wl_clean),
                   ("s2_frequency_swot_calibrated_observable_range", Z_cal)):
    m = obs & np.isfinite(arr)
    st = stats.error_stats(arr[m], ref10[m])
    st["coverage_of_domain"] = float(m.sum() / obs.sum())
    res[label] = st
# SWOT direct at 10 m-equivalent domain for a like-for-like comparison at 50 m
ref50 = sw["ref50"]
dom50 = sw["dom50"]
for label, arr in (("s2_waterline_gauge_at50m", Z_wl_clean), ("s2_frequency_swot_calibrated_at50m", Z_cal)):
    a50 = block_reduce(arr, f, np.nanmean, 0.5)[: g50.ny, : g50.nx]
    m = dom50 & np.isfinite(a50)
    st = stats.error_stats(a50[m], ref50[m])
    st["coverage_of_domain"] = float(m.sum() / dom50.sum())
    res[label] = st
calib = pd.DataFrame({"freq": np.linspace(0.01, 0.99, 50)})
calib["z_swot_calibrated"] = model.predict(calib["freq"])
calib.to_csv(TABLES / f"axis1_s2_frequency_calibration_{name}.csv", index=False)
pd.DataFrame(res).T.to_csv(TABLES / f"axis1_s2_validation_{name}.csv")
np.savez_compressed(work / "axis1_s2_arrays.npz", z_wl=Z_wl_clean, z_cal=Z_cal, freq=F, dom10=dom10,
                    ref10=np.where(np.isfinite(ref10), ref10, np.nan))
summary = {"n_scenes_total": len(files), "n_scenes_used": int(len(L)),
           "tide_levels_min_max": [float(L.min()), float(L.max())], "n_train_cells_50m": int(train.sum()),
           "validation": res}
(TABLES / f"axis1_s2_summary_{name}.json").write_text(json.dumps(summary, indent=1, default=float))
print(json.dumps(summary, indent=1, default=float), flush=True)
