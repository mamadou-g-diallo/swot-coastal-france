"""Step 20 - Axis 2: water-surface elevations along the Gironde estuary from SWOT Raster 100 m.

Per acquisition:
  * filter: wse_qual <= 1 (nominal/suspect), water_frac >= 0.5, n_wse_pix >= 10, dark_frac < 0.5,
    |cross-track| in [10, 60] km, pixel within max_distance_to_axis of the channel axis;
  * NGF-IGN69 altitude: H = wse + geoid(EGM2008) - N_RAF20 (wse already has the solid-earth,
    load and pole tides removed);
  * along-channel abscissa s from the mouth; robust 2-km profile (median, NMAD), outliers beyond
    max(0.5 m, 3 NMAD) from the bin median removed;
  * validation against every REFMAR gauge seen by the pass: median of SWOT pixels within 3 km;
  * slope of the profile (cm/km) and tide phase at Richard.
Outputs: results/tables/axis2_*.csv, <DATA>/work/<site>/axis2_profiles.parquet

Usage: python scripts/20_axis2_estuary.py gironde
"""

import json
import sys

import numpy as np
import pandas as pd
from common import DATA, TABLES, site
from pyproj import Transformer

from swot_coastal import datum, estuary, stats, tide, uncertainty
from swot_coastal.progress import Progress

name = sys.argv[1] if len(sys.argv) > 1 else "gironde"
s = site(name)
work = DATA / "work" / name
work.mkdir(parents=True, exist_ok=True)
raf = datum.GeoidGrid(DATA / "ref" / "datum" / "fr_ign_RAF20.tif")
line = estuary.centerline(s["centerline"])
L_km = line.length / 1000
gauges = pd.read_csv(TABLES / "tide_gauges.csv")
gauges = gauges[gauges["site"] == name].copy()
gx, gy = datum.to_lambert93(gauges["lon"].to_numpy(), gauges["lat"].to_numpy())
gauges["s_km"], gauges["n_m"] = [v for v in estuary.along_channel(line, gx, gy)]
gauges["s_km"] /= 1000
series = {}
for sid in gauges["station"]:
    ser = pd.read_parquet(DATA / "tide" / f"{sid}.parquet")
    # physical plausibility bounds for the estuary (m IGN69) against sensor glitches
    series[sid] = ser[(ser["h_ign69"] > -3.5) & (ser["h_ign69"] < 6.0)]
inv = pd.read_csv(TABLES / f"inventory_{name}_raster.csv")
tr_utm = Transformer.from_crs(s["epsg_utm"], 2154, always_xy=True)
prof_rows, val_rows, slope_rows = [], [], []
# the consecutive Raster scenes (e.g. 117F + 118F) of one pass are merged into a single profile
groups = list(inv.groupby(["cycle", "pass"]))
prog = Progress(len(groups), f"axe 2 {name}")
for i, ((cyc, pas), grp) in enumerate(groups, 1):
    parts = [DATA / "raster" / name / f"{g_}.parquet" for g_ in grp["granule"]]
    parts = [p for p in parts if p.exists()]
    if not parts:
        continue
    df = pd.concat([pd.read_parquet(p) for p in parts], ignore_index=True)
    df = df.drop_duplicates(subset=["x", "y"])
    r = grp.iloc[0].rename({"pass": "_4"})
    r["granule"] = ";".join(grp["granule"])  # all scenes merged in this acquisition
    m = ((df["wse_qual"] <= 1) & (df["water_frac"] >= 0.5) & (df["n_wse_pix"] >= 10)
         & (df["dark_frac"].fillna(0) < 0.5) & (df["cross_track"].abs().between(10_000, 60_000)))
    df = df[m]
    if len(df) < 50:
        prog(i, f"cycle {cyc} passe {pas} : trop peu de pixels")
        continue
    X, Y = tr_utm.transform(df["x"].to_numpy(), df["y"].to_numpy())
    sx, nx = estuary.along_channel(line, X, Y)
    keep = (nx <= s["max_distance_to_axis_m"]) & (sx > s["reach_km"][0] * 1000) & (sx < s["reach_km"][1] * 1000)
    df = df[keep].copy()
    if len(df) < 50:
        continue
    df["s"] = sx[keep]
    df["X"], df["Y"] = X[keep], Y[keep]
    df["H"] = df["wse"] + df["geoid"] - raf(df["longitude"].to_numpy(), df["latitude"].to_numpy())
    # robust outlier rejection per 2-km bin
    b = (df["s"] // 2000).astype(int)
    med = df.groupby(b)["H"].transform("median")
    nmad = df.groupby(b)["H"].transform(lambda v: 1.4826 * np.median(np.abs(v - np.median(v))))
    df = df[(df["H"] - med).abs() <= np.maximum(0.5, 3 * nmad)]
    t = df["time"].iloc[len(df) // 2]
    pr = estuary.profile(df["s"], df["H"], bin_km=2.0, min_count=5, s_max=s["reach_km"][1])
    if len(pr) < 3:
        continue
    pr["granule"] = r.granule
    pr["pass"] = r._4
    pr["time"] = t
    ph = tide.tide_phase(series[150], t) if 150 in series else {}
    pr["rising_richard"] = ph.get("rising")
    # gauge-interpolated water line at the same time (piecewise linear in s)
    gl = []
    for g in gauges.itertuples():
        lv = tide.level_at(series[g.station], [t])[0]
        gl.append((g.s_km, lv, g))
    gl_ok = sorted([(a, b) for a, b, _ in gl if np.isfinite(b)])
    if len(gl_ok) >= 2:
        pr["h_gauges_interp"] = np.interp(pr["s_km"], [a for a, _ in gl_ok], [b for _, b in gl_ok],
                                          left=np.nan, right=np.nan)
    else:
        pr["h_gauges_interp"] = np.nan
    prof_rows.append(pr)
    for s_g, lv, g in gl:
        if not np.isfinite(lv):
            continue
        gxx, gyy = datum.to_lambert93([g.lon], [g.lat])
        d = np.hypot(df["X"] - gxx[0], df["Y"] - gyy[0])
        near = df[d <= 3000]
        if len(near) < 5:
            continue
        val_rows.append({"granule": r.granule, "pass": r._4, "time": t, "station": g.station, "name": g.name,
                         "s_km": s_g, "h_gauge": lv, "h_swot": float(near["H"].median()),
                         "h_swot_nmad": float(1.4826 * np.median(np.abs(near["H"] - near["H"].median()))),
                         "n_pix": len(near), "cross_track_km": float(near["cross_track"].abs().median() / 1000),
                         # predicted uncertainties: per pixel (wse_uncert) and of the median of the pixels
                         "wse_uncert_median": float(near["wse_uncert"].median()),
                         "sigma_pred": float(uncertainty.sigma_of_median((near["wse_uncert"] ** 2).mean(),
                                                                         len(near)))})
    sl = estuary.slope(pr, robust=True)
    # like-for-like slope comparison on the bins bracketed by gauges (span >= 30 km, >= 10 bins)
    both = pr.dropna(subset=["h_gauges_interp"])
    if len(both) >= 10 and both["s_km"].max() - both["s_km"].min() >= 30:
        sl_b = estuary.slope(both, robust=True)
        gsl = estuary.slope(both, robust=True, column="h_gauges_interp")["slope_cm_per_km"]
    else:
        sl_b = {"slope_cm_per_km": np.nan}
        gsl = np.nan
    slope_rows.append({"granule": r.granule, "pass": r._4, "time": t, "s_min": pr["s_km"].min(),
                       "s_max": pr["s_km"].max(), "n_bins": len(pr), **sl,
                       "swot_slope_gauge_span_cm_per_km": sl_b["slope_cm_per_km"], "gauge_slope_cm_per_km": gsl,
                       "rising_richard": ph.get("rising"), "fraction_richard": ph.get("fraction"),
                       "level_richard": tide.level_at(series[150], [t])[0] if 150 in series else np.nan})
    prog(i, f"{str(t)[:16]} passe {pas} {len(df)} pixels, pente {sl['slope_cm_per_km']:+.1f} cm/km")

prof = pd.concat(prof_rows, ignore_index=True)
prof.to_parquet(work / "axis2_profiles.parquet", index=False)
prof.to_csv(TABLES / "axis2_profiles.csv", index=False)
val = pd.DataFrame(val_rows)
val["diff"] = val["h_swot"] - val["h_gauge"]
val["gross"] = val["diff"].abs() > 1.0  # gross errors (SWOT or gauge), reported separately
val.to_csv(TABLES / "axis2_gauge_matchups.csv", index=False)
slopes = pd.DataFrame(slope_rows)
slopes.to_csv(TABLES / "axis2_slopes.csv", index=False)
gauges.to_csv(TABLES / "axis2_gauges_along_channel.csv", index=False)

per_gauge = []
for (sid, gname), v in val.groupby(["station", "name"]):
    st = stats.error_stats(v["h_swot"], v["h_gauge"])
    per_gauge.append({"station": sid, "name": gname, "s_km": v["s_km"].iloc[0], **st})
st_all = stats.error_stats(val["h_swot"], val["h_gauge"])
per_gauge.append({"station": "all", "name": "ALL", "s_km": np.nan, **st_all})
vc = val[~val["gross"]]
st_clean = stats.error_stats(vc["h_swot"], vc["h_gauge"])
per_gauge.append({"station": "all_without_gross", "name": "ALL (|d| <= 1 m)", "s_km": np.nan, **st_clean})
pg = pd.DataFrame(per_gauge)
pg.to_csv(TABLES / "axis2_validation_per_gauge.csv", index=False)
# profile vs gauge-interpolated line (bins between the outermost gauges)
pv = prof.dropna(subset=["h_gauges_interp"])
st_prof = stats.error_stats(pv["h_median"], pv["h_gauges_interp"])
summary = {"n_acquisitions_with_profile": int(prof["granule"].nunique()), "n_matchups": int(len(val)),
           "validation_all_gauges": st_all, "validation_without_gross": st_clean,
           "n_gross_errors": int(val["gross"].sum()), "profile_vs_gauge_interpolation": st_prof,
           "slope_cm_per_km_median_abs": float(slopes["slope_cm_per_km"].abs().median()),
           "slope_corr_swot_vs_gauges": float(
               slopes[["swot_slope_gauge_span_cm_per_km", "gauge_slope_cm_per_km"]].corr().iloc[0, 1]),
           "slope_spearman_swot_vs_gauges": float(
               slopes[["swot_slope_gauge_span_cm_per_km", "gauge_slope_cm_per_km"]].corr("spearman").iloc[0, 1]),
           "slope_error_stats": stats.error_stats(slopes["swot_slope_gauge_span_cm_per_km"],
                                                  slopes["gauge_slope_cm_per_km"])}
fit = stats.linear_fit(slopes["gauge_slope_cm_per_km"], slopes["swot_slope_gauge_span_cm_per_km"])
summary["slope_regression_swot_on_gauges"] = fit
(TABLES / f"axis2_summary_{name}.json").write_text(json.dumps(summary, indent=1, default=float))
print(pg.round(3).to_string(index=False), flush=True)
print(json.dumps(summary, indent=1, default=float), flush=True)
