"""Step 13 - Are the SWOT per-sample uncertainties calibrated? PIXC (axis 1) and Raster (axis 2).

Axis 1 (site with LiDAR HD), low-tide passes used for the DEM, emerged cells of the validation domain:
  * predicted 1-sigma of each 50-m cell median, from the per-pixel phase-noise uncertainty
    (|dheight_dphase| x phase_noise_std, step 10), versus the error against LiDAR HD
    (global median bias removed, i.e. the vertical-datum offset is not counted as random error);
  * internal check: observed pixel scatter inside the cells (NMAD) versus the median per-pixel sigma;
  * reliability table by classes of predicted sigma, fit sigma_obs^2 = (a sigma_pred)^2 + b^2,
    normalised-error statistics (raw and with the fitted model), dependence on cross-track distance;
  * usefulness: DEM rebuilt after filtering cells with a large predicted sigma, and with an
    inverse-variance weighted median instead of the plain median; DEM uncertainty map and its check.
Axis 2 (Gironde): matchup errors versus gauges against the predicted sigma of the median of the Raster
  pixels within 3 km (from wse_uncert), and pixel scatter versus the median wse_uncert.
Outputs: results/tables/uncertainty_*.csv / .json, <DATA>/work/<site>/dem_sigma_50m.tif

Usage: python scripts/13_uncertainty.py arcachon [gironde]
"""

import json
import sys

import numpy as np
import pandas as pd
from common import DATA, TABLES, site

from swot_coastal import datum, intertidal, stats, uncertainty
from swot_coastal.gridding import Grid, write_geotiff

SIG_EDGES = np.array([0.0, 0.05, 0.1, 0.15, 0.2, 0.3, 0.5, 1.0, 5.0])


def axis1(name):
    s = site(name)
    lo0, la0, lo1, la1 = s["bbox"]
    x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
    g = Grid.from_bounds(min(x), min(y), max(x), max(y), s["grid_res_m"]).coarsen(int(s["swot_res_m"] / s["grid_res_m"]))
    work = DATA / "work" / name
    arr = np.load(work / "axis1_swot_arrays.npz")
    ref50, dom50 = arr["ref50"], arr["dom50"]
    passes = pd.read_csv(TABLES / f"axis1_passes_{name}.csv")
    passes = passes[np.isfinite(passes["tide_ign69"]) & (passes["tide_ign69"] <= s["low_tide_max_ign69"])]
    H, SG, SP, NM, CT, E = [], [], [], [], [], []
    missing = []
    for r in passes.itertuples():
        z = np.load(work / "passes" / f"{r.granule}.npz", allow_pickle=True)
        if "sigma" not in z.files:  # subset extracted without dheight_dphase (see step 2, --tag _v2)
            missing.append(r.granule)
            continue
        em = intertidal.emerged_cells(z["h"], z["nmad"], z["count"], r.tide_ign69, k=2.0, floor=s["emerged_margin_m"])
        H.append(z["h"])
        SG.append(z["sigma"])
        SP.append(z["sigma_pix"])
        NM.append(z["nmad"])
        CT.append(z["ct"])
        E.append(em & dom50)
    H, SG, SP, NM, CT, E = map(np.stack, (H, SG, SP, NM, CT, E))
    err = (H - ref50[None])[E]
    bias = float(np.median(err))
    e0 = err - bias
    sg, sp, nm, ct = SG[E], SP[E], NM[E], CT[E] / 1000
    out = {"site": name, "n_passes": int(len(passes) - len(missing)), "passes_without_sigma": missing,
           "n_cell_obs": int(err.size), "datum_bias_removed": bias,
           "sigma_pred_median": float(np.nanmedian(sg)), "sigma_pix_median": float(np.nanmedian(sp)),
           "obs_nmad": float(stats.nmad(e0)), "obs_rmse": float(np.sqrt(np.mean(e0**2)))}
    out["internal_pixel_scatter_over_sigma_pix"] = float(np.nanmedian(nm / sp))
    cal = pd.DataFrame(uncertainty.calibration_table(e0, sg, SIG_EDGES))
    cal.to_csv(TABLES / f"uncertainty_axis1_reliability_{name}.csv", index=False)
    ok = cal["n"] >= 30
    fit = uncertainty.fit_scale_floor(cal.loc[ok, "sigma_pred_rms"], cal.loc[ok, "obs_nmad"], cal.loc[ok, "n"])
    out["fit_nmad"] = fit
    fit_rmse = uncertainty.fit_scale_floor(cal.loc[ok, "sigma_pred_rms"], cal.loc[ok, "obs_rmse"], cal.loc[ok, "n"])
    out["fit_rmse"] = fit_rmse
    out["z_raw"] = uncertainty.zscore_stats(e0, sg)
    sig_cal = np.sqrt((fit["scale"] * sg) ** 2 + fit["floor"] ** 2)
    out["z_calibrated"] = uncertainty.zscore_stats(e0, sig_cal)
    # dependence on cross-track distance: predicted vs observed
    rows = []
    for a in range(0, 65, 5):
        k = (ct >= a) & (ct < a + 5) & np.isfinite(sg)
        if k.sum() < 30:
            continue
        rows.append({"ct_lo_km": a, "ct_hi_km": a + 5, "n": int(k.sum()), "sigma_pred_median": float(np.median(sg[k])),
                     "obs_nmad": float(stats.nmad(e0[k])), "obs_rmse": float(np.sqrt(np.mean(e0[k] ** 2))),
                     "pixel_scatter_median": float(np.nanmedian(nm[k]))})
    pd.DataFrame(rows).to_csv(TABLES / f"uncertainty_axis1_crosstrack_{name}.csv", index=False)

    # usefulness 1: filtering on predicted sigma, then median over passes
    Hm = np.where(E, H, np.nan)
    SGc = np.sqrt((fit["scale"] * SG) ** 2 + fit["floor"] ** 2)
    use = []
    base = None
    for thr in (np.inf, 1.0, 0.5, 0.3, 0.2, 0.15, 0.1):
        Hf = np.where(SG <= thr, Hm, np.nan) if np.isfinite(thr) else Hm
        dem, n = intertidal.combine_passes(Hf, np.isfinite(Hf), min_passes=1)
        m = dom50 & np.isfinite(dem)
        st = stats.error_stats(dem[m], ref50[m])
        base = base or m.sum()
        use.append({"method": "median, sigma <= threshold", "threshold_m": thr, "coverage_rel": float(m.sum() / base),
                    "median": st["median"], "nmad": st["nmad"], "rmse": st["rmse"],
                    "frac_abs_gt_1m": float(np.mean(np.abs(dem[m] - ref50[m]) > 1))})
    # usefulness 2: inverse-variance weighted median (calibrated sigma)
    wdem = uncertainty.weighted_median(Hm, 1.0 / SGc**2, axis=0)
    m = dom50 & np.isfinite(wdem)
    st = stats.error_stats(wdem[m], ref50[m])
    use.append({"method": "weighted median 1/sigma_cal^2", "threshold_m": np.inf, "coverage_rel": float(m.sum() / base),
                "median": st["median"], "nmad": st["nmad"], "rmse": st["rmse"],
                "frac_abs_gt_1m": float(np.mean(np.abs(wdem[m] - ref50[m]) > 1))})
    pd.DataFrame(use).to_csv(TABLES / f"uncertainty_axis1_filtering_{name}.csv", index=False)

    # DEM uncertainty map (median of k passes, calibrated per-pass sigma) and its check against LiDAR
    k_ = np.isfinite(Hm).sum(axis=0)
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        var_cal = np.nanmean(np.where(np.isfinite(Hm), SGc**2, np.nan), axis=0)
        var_rand = np.nanmean(np.where(np.isfinite(Hm), (fit["scale"] * SG) ** 2, np.nan), axis=0)
    # two hypotheses on the floor b: (i) independent between passes (averages out with k),
    # (ii) systematic per cell (sub-cell relief, edges: does not average out)
    sig_dem_indep = uncertainty.sigma_of_median(var_cal, k_)
    sig_dem = np.sqrt(uncertainty.sigma_of_median(var_rand, k_) ** 2 + fit["floor"] ** 2)
    dem1 = arr["dem1"]
    m = dom50 & np.isfinite(dem1) & np.isfinite(sig_dem)
    out["dem_sigma_median"] = float(np.median(sig_dem[m]))
    out["dem_z"] = uncertainty.zscore_stats((dem1 - ref50)[m], sig_dem[m], bias=bias)
    out["dem_sigma_indep_median"] = float(np.median(sig_dem_indep[m]))
    out["dem_z_indep"] = uncertainty.zscore_stats((dem1 - ref50)[m], sig_dem_indep[m], bias=bias)
    # empirical alternative: spread between passes / sqrt(k)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        med = np.nanmedian(Hm, axis=0)
        mad = 1.4826 * np.nanmedian(np.abs(Hm - med[None]), axis=0)
    sig_emp = np.sqrt(np.pi / 2) * mad / np.sqrt(np.maximum(k_, 1))
    m2 = m & (k_ >= 3) & np.isfinite(sig_emp) & (sig_emp > 0)
    out["dem_sigma_empirical_median"] = float(np.median(sig_emp[m2]))
    out["dem_z_empirical"] = uncertainty.zscore_stats((dem1 - ref50)[m2], sig_emp[m2], bias=bias)
    write_geotiff(work / "dem_sigma_50m.tif", sig_dem.astype(np.float32), g)
    np.savez_compressed(work / "uncertainty_arrays.npz", sig_dem=sig_dem.astype(np.float32),
                        sig_dem_indep=sig_dem_indep.astype(np.float32),
                        sig_emp=sig_emp.astype(np.float32), k=k_.astype(np.int16),
                        e0_sample=e0[:: max(1, e0.size // 200000)], sg_sample=sg[:: max(1, e0.size // 200000)])
    (TABLES / f"uncertainty_axis1_summary_{name}.json").write_text(json.dumps(out, indent=1, default=float))
    print(cal.round(3).to_string(index=False), flush=True)
    print(pd.DataFrame(use).round(3).to_string(index=False), flush=True)
    print(json.dumps(out, indent=1, default=float), flush=True)


def axis2(name):
    v = pd.read_csv(TABLES / "axis2_gauge_matchups.csv")
    v = v[~v["gross"] & np.isfinite(v["sigma_pred"])]
    # per-gauge bias removed (datum/position offsets are not random errors)
    v["e0"] = v["diff"] - v.groupby("station")["diff"].transform("median")
    out = {"n": int(len(v)), "sigma_pred_median": float(v["sigma_pred"].median()),
           "wse_uncert_median": float(v["wse_uncert_median"].median()),
           "pixel_scatter_median": float(v["h_swot_nmad"].median()),
           "pixel_scatter_over_wse_uncert": float((v["h_swot_nmad"] / v["wse_uncert_median"]).median()),
           "obs_nmad": float(stats.nmad(v["e0"])), "obs_rmse": float(np.sqrt(np.mean(v["e0"] ** 2))),
           "z_raw": uncertainty.zscore_stats(v["e0"], v["sigma_pred"])}
    edges = np.quantile(v["sigma_pred"], np.linspace(0, 1, 7))
    edges[-1] += 1e-9
    cal = pd.DataFrame(uncertainty.calibration_table(v["e0"], v["sigma_pred"], edges))
    cal.to_csv(TABLES / f"uncertainty_axis2_reliability_{name}.csv", index=False)
    fit = uncertainty.fit_scale_floor(cal["sigma_pred_rms"], cal["obs_nmad"], cal["n"])
    out["fit_nmad"] = fit
    out["z_calibrated"] = uncertainty.zscore_stats(v["e0"], np.sqrt((fit["scale"] * v["sigma_pred"]) ** 2
                                                                    + fit["floor"] ** 2))
    # pixel level: observed scatter of the pixels around their median vs per-pixel wse_uncert, by class
    pe = np.quantile(v["wse_uncert_median"], np.linspace(0, 1, 7))
    pe[-1] += 1e-9
    rows = []
    for a, b in zip(pe[:-1], pe[1:]):
        k = (v["wse_uncert_median"] >= a) & (v["wse_uncert_median"] < b)
        rows.append({"wse_uncert_lo": a, "wse_uncert_hi": b, "n": int(k.sum()),
                     "wse_uncert_median": float(v.loc[k, "wse_uncert_median"].median()),
                     "pixel_scatter_median": float(v.loc[k, "h_swot_nmad"].median())})
    pd.DataFrame(rows).to_csv(TABLES / f"uncertainty_axis2_pixel_{name}.csv", index=False)
    (TABLES / f"uncertainty_axis2_summary_{name}.json").write_text(json.dumps(out, indent=1, default=float))
    print(cal.round(4).to_string(index=False), flush=True)
    print(pd.DataFrame(rows).round(4).to_string(index=False), flush=True)
    print(json.dumps(out, indent=1, default=float), flush=True)


for n in sys.argv[1:] or ["arcachon", "gironde"]:
    (axis2 if site(n)["axis"] == 2 else axis1)(n)
