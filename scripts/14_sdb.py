"""Step 14 - Link with Sentinel-2 bathymetry: SDB calibrated on SWOT intertidal heights, validated on Litto3D.

For Sentinel-2 scenes acquired near high tide (tide >= ``sdb.min_tide_ign69``) with a clear water body:
  * Stumpf log-ratio pseudo-depth pSDB = ln(1000 B02) / ln(1000 B03) on optically usable water pixels;
  * calibration depths from SWOT only: depth = tide(t_S2) - z_SWOT on the submerged intertidal cells of the
    SWOT direct DEM (50 m, repeated on the 10-m grid), robust linear fit depth = m1 pSDB - m0;
  * application to all water pixels, elevation z = tide - depth, validation against Litto3D (10 m) per depth
    class, separately on the calibration (intertidal) cells and on the subtidal zone SWOT cannot see;
  * benchmark: the same model fitted on the Litto3D depths of the same cells ("oracle" calibration).
The per-pixel median over the scenes gives a composite SDB elevation model.
Outputs: results/tables/sdb_*_<site>.csv/json, <DATA>/work/<site>/sdb_arrays.npz

Usage: python scripts/14_sdb.py brest
"""

import json
import sys

import numpy as np
import pandas as pd
import rasterio
from common import DATA, TABLES, site

from swot_coastal import bathymetry, datum, sentinel2, stats, tide
from swot_coastal.gridding import Grid
from swot_coastal.progress import Progress

name = sys.argv[1] if len(sys.argv) > 1 else "brest"
s = site(name)
cfg = s.get("sdb", {})
MIN_TIDE = cfg.get("min_tide_ign69", 2.0)
MAX_SCENES = cfg.get("max_scenes", 12)
MAX_CLOUD = cfg.get("max_cloud", 20)
MIN_DEPTH_CAL = 0.3
lo0, la0, lo1, la1 = s["bbox"]
x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
g10 = Grid.from_bounds(min(x), min(y), max(x), max(y), s["grid_res_m"])
f = int(s["swot_res_m"] / s["grid_res_m"])
work = DATA / "work" / name

with rasterio.open(DATA / "reference" / name / "ref_litto3d_10m_mean.tif") as src:
    lit = src.read(1)
sw = np.load(work / "axis1_swot_arrays.npz")
dem50 = sw["demf"] if "demf" in sw.files else sw["dem1"]  # filtered SWOT DEM (step 11) as calibration source
z_swot = np.repeat(np.repeat(dem50, f, axis=0), f, axis=1)[: g10.ny, : g10.nx]
pad = ((0, g10.ny - z_swot.shape[0]), (0, g10.nx - z_swot.shape[1]))
z_swot = np.pad(z_swot, pad, constant_values=np.nan)


def polygon_mask(grid, poly_lonlat):
    from shapely import contains_xy
    from shapely.geometry import Polygon

    px, py = datum.to_lambert93([p[0] for p in poly_lonlat], [p[1] for p in poly_lonlat])
    X, Y = grid.centers()
    return contains_xy(Polygon(zip(px, py)), X, Y)


inside = polygon_mask(g10, s["lagoon_polygon"])
z_low_swot = float(np.nanpercentile(dem50[np.isfinite(dem50)], 1))  # lowest elevations SWOT resolves
ser = pd.read_parquet(DATA / "tide" / f"{s['tide_gauge']}.parquet")
inv = pd.read_csv(TABLES / f"inventory_{name}_s2.csv", parse_dates=["datetime"])
inv["time"] = inv["datetime"].dt.tz_localize(None) if inv["datetime"].dt.tz is not None else inv["datetime"]
inv["tide_ign69"] = tide.level_at(ser, inv["time"].to_numpy())
inv["acq"] = inv["id"].str.split("_").str[0] + "_" + inv["id"].str.split("_").str[2].str[:8]
cand = inv[(inv["tide_ign69"] >= MIN_TIDE) & (inv["cloud"] <= MAX_CLOUD)]
# one acquisition = one satellite and day: its MGRS tiles are merged
cand = (cand.groupby("acq").agg(ids=("id", list), time=("time", "first"), tide_ign69=("tide_ign69", "mean"),
                                cloud=("cloud", "max")).reset_index().sort_values("cloud"))
print(f"{len(cand)} scènes candidates (marée >= {MIN_TIDE} m, nuages <= {MAX_CLOUD} %)", flush=True)
items = {it.id: it for it in sentinel2.search(s["bbox"], s["sentinel2"]["start"], s["sentinel2"]["end"], 21)}
cache = work / "sdb_scenes"
cache.mkdir(parents=True, exist_ok=True)

DEPTH_BINS = [0, 1, 2, 3, 4, 6, 8, 10, 15]


def by_depth(z_est, z_ref, depth_ref, mask):
    rows = []
    for a, b in zip(DEPTH_BINS[:-1], DEPTH_BINS[1:]):
        k = mask & (depth_ref >= a) & (depth_ref < b) & np.isfinite(z_est) & np.isfinite(z_ref)
        st = stats.error_stats(z_est[k], z_ref[k])
        rows.append({"depth_lo": a, "depth_hi": b, **{k_: st[k_] for k_ in ("n", "median", "nmad", "rmse")}})
    return rows


scene_rows, val_rows, Zs = [], [], []
prog = Progress(len(cand), f"SDB {name}")
for i, r in enumerate(cand.itertuples(), 1):
    if len(Zs) >= MAX_SCENES:
        break
    its = [items[i_] for i_ in r.ids if i_ in items]
    if not its:
        continue
    npz = cache / f"{r.acq}.npz"
    if npz.exists():
        R = dict(np.load(npz))
    else:
        R = None
        for it in its:
            Ri = sentinel2.read_reflectance(it, g10)
            R = Ri if R is None else {k: np.where(np.isfinite(R[k]), R[k], Ri[k]) for k in R}
        np.savez_compressed(npz, **{k: v.astype(np.float32) for k, v in R.items()})
    lvl = float(r.tide_ign69)
    water = bathymetry.water_pixels(R["green"], R["nir"]) & inside
    valid_water = water.sum() / max(1, (inside & np.isfinite(lit) & (lit < lvl - 0.3)).sum())
    if valid_water < 0.5:
        prog(i, f"{r.acq} rejetée (eau exploitable {valid_water:.0%})")
        continue
    depth_swot = lvl - z_swot
    # two log-ratio indices: blue/green (Stumpf et al. 2003) and green/red (Caballero & Stumpf 2020, turbid
    # shallow water); the index kept is the one best correlated with the SWOT depths (satellite-only choice)
    best = None
    for ratio, (b1, b2) in (("blue_green", ("blue", "green")), ("green_red", ("green", "red"))):
        p_ = bathymetry.psdb(R[b1], R[b2])
        cal_ = water & np.isfinite(p_) & np.isfinite(depth_swot) & (depth_swot >= MIN_DEPTH_CAL)
        m_ = bathymetry.fit_linear(p_[cal_], depth_swot[cal_])
        if best is None or (np.isfinite(m_["r"]) and m_["r"] > best[3]["r"]):
            best = (ratio, p_, cal_, m_)
    ratio, p, cal, model = best
    depth_lit = lvl - lit
    oracle = bathymetry.fit_linear(p[cal], depth_lit[cal])  # same cells, Litto3D depths
    z = lvl - bathymetry.apply_linear(p, model)
    z_or = lvl - bathymetry.apply_linear(p, oracle)
    z = np.where(water, z, np.nan)
    z_or = np.where(water, z_or, np.nan)
    sub = water & np.isfinite(lit) & (lit < z_low_swot)
    st_sub = stats.error_stats(z[sub & (depth_lit < 10)], lit[sub & (depth_lit < 10)])
    st_cal = stats.error_stats(z[cal], lit[cal])
    red_med = float(np.nanmedian(R["red"][water]))
    scene_rows.append({"id": r.acq, "ratio": ratio, "time": r.time, "tide_ign69": lvl, "cloud": r.cloud,
                       "usable_water_fraction": float(valid_water), "red_median": red_med,
                       "n_cal": model["n"], "r_cal": model["r"],
                       "cal_depth_p95": float(np.percentile(depth_swot[cal], 95)) if cal.any() else np.nan, "m1": model["m1"], "m0": model["m0"],
                       "m1_oracle": oracle["m1"], "m0_oracle": oracle["m0"], "r_oracle": oracle["r"],
                       "cal_cells_nmad_vs_litto3d": st_cal["nmad"], "sub_median": st_sub["median"],
                       "sub_nmad": st_sub["nmad"], "sub_rmse": st_sub["rmse"], "sub_n": st_sub["n"]})
    for lab, arr in (("swot_calibrated", z), ("litto3d_oracle", z_or)):
        for row in by_depth(arr, lit, depth_lit, water):
            val_rows.append({"id": r.acq, "calibration": lab, **row})
    Zs.append(z)
    prog(i, f"{r.acq} {ratio} marée {lvl:+.2f} m, r_cal {model['r']:.2f}, sous-marin NMAD {st_sub['nmad']:.2f} m")

sc = pd.DataFrame(scene_rows)
sc.to_csv(TABLES / f"sdb_scenes_{name}.csv", index=False)
pd.DataFrame(val_rows).to_csv(TABLES / f"sdb_validation_by_depth_scenes_{name}.csv", index=False)
import warnings  # noqa: E402

with warnings.catch_warnings():
    warnings.simplefilter("ignore", RuntimeWarning)
    Zc = np.nanmedian(np.stack(Zs), axis=0)
    nsc = np.isfinite(np.stack(Zs)).sum(axis=0)
Zc[nsc < max(2, len(Zs) // 3)] = np.nan
lvl_ref = float(np.median(sc["tide_ign69"]))
depth_ref = lvl_ref - lit
comp = pd.DataFrame(by_depth(Zc, lit, depth_ref, inside & np.isfinite(Zc)))
comp.to_csv(TABLES / f"sdb_validation_by_depth_{name}.csv", index=False)
sub = inside & np.isfinite(Zc) & np.isfinite(lit) & (lit < z_low_swot)
inter = inside & np.isfinite(Zc) & np.isfinite(lit) & (lit >= z_low_swot) & np.isfinite(z_swot)
summary = {"site": name, "min_tide": MIN_TIDE, "n_scenes_used": int(len(sc)), "z_low_swot_p1": z_low_swot,
           "median_r_cal": float(sc["r_cal"].median()),
           "cal_depth_p95": float(sc["cal_depth_p95"].median()), "median_r_oracle": float(sc["r_oracle"].median()),
           "composite_subtidal_0_10m": stats.error_stats(Zc[sub & (depth_ref < 10)], lit[sub & (depth_ref < 10)]),
           "composite_subtidal_0_5m": stats.error_stats(Zc[sub & (depth_ref < 5)], lit[sub & (depth_ref < 5)]),
           "composite_intertidal": stats.error_stats(Zc[inter], lit[inter]),
           "swot_dem_vs_sdb_composite_on_overlap": stats.error_stats(Zc[inter], z_swot[inter])}
(TABLES / f"sdb_summary_{name}.json").write_text(json.dumps(summary, indent=1, default=float))
np.savez_compressed(work / "sdb_arrays.npz", z_sdb=Zc.astype(np.float32), n_scenes=nsc.astype(np.int16),
                    litto3d=lit.astype(np.float32), z_swot=z_swot.astype(np.float32), inside=inside)
print(sc.drop(columns=['time']).round(3).to_string(index=False), flush=True)
print(comp.round(3).to_string(index=False), flush=True)
print(json.dumps(summary, indent=1, default=float), flush=True)
