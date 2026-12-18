"""Step 16 - Monitoring the intertidal morphology through time with SWOT: per-period DEMs and change detection.

* The low-tide passes are split chronologically into periods with the same number of passes (so that the
  noise is comparable), plus a seasonal split (winter Oct-Mar / summer Apr-Sep, all years pooled).
* Per-period DEM = median of the emerged heights (>= 2 passes per cell).
* Noise model of a difference of two DEMs: sigma_D = sqrt(sigma_1^2 + sigma_2^2), with sigma_p the
  random part of the calibrated SWOT uncertainty (step 13) for the median of k passes; the systematic
  per-cell floor (sub-cell relief, edges) cancels in a difference of two SWOT DEMs.
* Null test: passes of the same period are split at random into two halves (20 draws); the differences
  between halves contain no real change, so the fraction of |D| > 1.96 sigma_D there is the empirical
  false-alarm rate, and its 95th percentile of |D|/sigma_D gives an empirical detection threshold.
* Between periods: fraction of cells with a significant change (above the empirical threshold), mean
  elevation change of the domain with a 1-km block-bootstrap confidence interval.
Outputs: results/tables/temporal_*_<site>.csv/json, <DATA>/work/<site>/temporal_arrays.npz

Usage: python scripts/16_temporal.py arcachon [n_periods]
"""

import json
import sys
import warnings

import numpy as np
import pandas as pd
from common import DATA, TABLES, site

from swot_coastal import intertidal, stats, uncertainty

name = sys.argv[1] if len(sys.argv) > 1 else "arcachon"
NP = int(sys.argv[2]) if len(sys.argv) > 2 else 3
s = site(name)
work = DATA / "work" / name
arr = np.load(work / "axis1_swot_arrays.npz")
ref50, dom50 = arr["ref50"], arr["dom50"]
unc = json.loads((TABLES / f"uncertainty_axis1_summary_{name}.json").read_text())
A = unc["fit_nmad"]["scale"]
passes = pd.read_csv(TABLES / f"axis1_passes_{name}.csv", parse_dates=["time"])
passes = passes[np.isfinite(passes["tide_ign69"]) & (passes["tide_ign69"] <= s["low_tide_max_ign69"])]
passes = passes.sort_values("time").reset_index(drop=True)
H, V, keep = [], [], []
for r in passes.itertuples():
    z = np.load(work / "passes" / f"{r.granule}.npz", allow_pickle=True)
    keep.append("sigma" in z.files)  # passes extracted without the uncertainty variables are skipped
    if not keep[-1]:
        continue
    em = intertidal.emerged_cells(z["h"], z["nmad"], z["count"], r.tide_ign69, k=2.0, floor=s["emerged_margin_m"])
    # same filtered variant as the DEM of step 11: sigma <= 0.3 m per pass, cells classified wet (majority)
    em &= (z["sigma"] <= 0.3) & (arr["wet_frac"] >= 0.5)
    H.append(np.where(em & dom50, z["h"], np.nan))
    V.append((A * z["sigma"]) ** 2)
H, V = np.stack(H), np.stack(V)
passes = passes[keep].reset_index(drop=True)


def period_dem(idx, min_passes=2):
    h = H[idx]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        dem = np.nanmedian(h, axis=0)
        var = np.nanmean(np.where(np.isfinite(h), V[idx], np.nan), axis=0)
    k = np.isfinite(h).sum(axis=0)
    sig = uncertainty.sigma_of_median(var, k)
    dem[k < min_passes] = np.nan
    return dem, sig, k


def block_bootstrap(d, mask, block=20, n=300, seed=0):
    """Median and mean of d over mask, with 95 % intervals from a block bootstrap (20 x 20 cells = 1 km).

    Resampling whole 1-km blocks keeps the spatial correlation of the errors inside a block.
    """
    rng = np.random.default_rng(seed)
    ny, nx = d.shape
    by, bx = np.arange(ny) // block, np.arange(nx) // block
    B = (by[:, None] * (bx.max() + 1) + bx[None, :])[mask]
    v = d[mask]
    order = np.argsort(B, kind="stable")
    B, v = B[order], v[order]
    ids, start = np.unique(B, return_index=True)
    chunks = np.split(v, start[1:])
    meds, means = [], []
    for _ in range(n):
        k = rng.integers(0, ids.size, ids.size)
        vv = np.concatenate([chunks[i] for i in k])
        meds.append(np.median(vv))
        means.append(vv.mean())
    return {"median": float(np.median(v)), "median_lo": float(np.percentile(meds, 2.5)),
            "median_hi": float(np.percentile(meds, 97.5)), "mean": float(v.mean()),
            "mean_lo": float(np.percentile(means, 2.5)), "mean_hi": float(np.percentile(means, 97.5))}


# --- periods with equal numbers of passes
groups = np.array_split(np.arange(len(passes)), NP)
periods, dems = [], []
for j, idx in enumerate(groups):
    dem, sig, k = period_dem(idx)
    m = dom50 & np.isfinite(dem)
    st = stats.error_stats(dem[m], ref50[m])
    periods.append({"period": j + 1, "start": passes["time"].iloc[idx[0]].date(), "end": passes["time"].iloc[idx[-1]].date(),
                    "n_passes": len(idx), "coverage": float(m.sum() / dom50.sum()), "median_vs_lidar": st["median"],
                    "nmad_vs_lidar": st["nmad"], "sigma_random_median": float(np.nanmedian(sig[m]))})
    dems.append((dem, sig))
seasons = {"winter": passes["time"].dt.month.isin([10, 11, 12, 1, 2, 3]).to_numpy()}
seasons["summer"] = ~seasons["winter"]
for lab, sel in seasons.items():
    dem, sig, k = period_dem(np.flatnonzero(sel))
    m = dom50 & np.isfinite(dem)
    st = stats.error_stats(dem[m], ref50[m])
    periods.append({"period": lab, "start": None, "end": None, "n_passes": int(sel.sum()),
                    "coverage": float(m.sum() / dom50.sum()), "median_vs_lidar": st["median"],
                    "nmad_vs_lidar": st["nmad"], "sigma_random_median": float(np.nanmedian(sig[m]))})
    dems.append((dem, sig))
pd.DataFrame(periods).to_csv(TABLES / f"temporal_periods_{name}.csv", index=False)

# --- null test: random halves inside each period
rng = np.random.default_rng(1)
zs_null, d_null = [], []
for idx in groups:
    for _ in range(20):
        p = rng.permutation(idx)
        a, b = p[: len(p) // 2], p[len(p) // 2:]
        da, sa, _ = period_dem(a, 1)
        db, sb, _ = period_dem(b, 1)
        d = da - db
        sd = np.sqrt(sa**2 + sb**2)
        m = dom50 & np.isfinite(d) & np.isfinite(sd) & (sd > 0)
        zs_null.append(d[m] / sd[m])
        d_null.append(d[m])
zn = np.concatenate(zs_null)
dn = np.concatenate(d_null)
null = {"false_alarm_rate_1.96sigma": float(np.mean(np.abs(zn) > 1.96)), "nmad_z_null": float(stats.nmad(zn)),
        "z95_empirical": float(np.percentile(np.abs(zn), 95)), "nmad_d_null_m": float(stats.nmad(dn)),
        "abs_d95_null_m": float(np.percentile(np.abs(dn), 95))}
Z95 = null["z95_empirical"]

# --- changes between consecutive periods and first/last, and winter/summer
pairs = [(i, i + 1) for i in range(NP - 1)] + ([(0, NP - 1)] if NP > 2 else []) + [(NP, NP + 1)]
labels = [str(p["period"]) for p in periods]
rows, maps = [], {}
for i, j in pairs:
    (d1, s1), (d2, s2) = dems[i], dems[j]
    d = d2 - d1
    sd = np.sqrt(s1**2 + s2**2)
    m = dom50 & np.isfinite(d) & np.isfinite(sd) & (sd > 0)
    z = np.where(m, d / np.where(sd > 0, sd, np.nan), np.nan)
    sig = m & (np.abs(z) > Z95)
    bb = block_bootstrap(d, m)
    rows.append({"from": labels[i], "to": labels[j], "n_cells": int(m.sum()),
                 "median_change_m": bb["median"], "median_ci95_lo": bb["median_lo"], "median_ci95_hi": bb["median_hi"],
                 "mean_change_m": bb["mean"], "mean_ci95_lo": bb["mean_lo"], "mean_ci95_hi": bb["mean_hi"],
                 "nmad_change_m": float(stats.nmad(d[m])),
                 "detectable_change_cell_m": float(Z95 * np.median(sd[m])),
                 "frac_significant": float(sig.sum() / m.sum()), "frac_significant_null": 0.05,
                 "frac_erosion_sig": float((sig & (d < 0)).sum() / m.sum()),
                 "frac_accretion_sig": float((sig & (d > 0)).sum() / m.sum())})
    maps[f"d_{labels[i]}_{labels[j]}"] = np.where(m, d, np.nan).astype(np.float32)
    maps[f"sig_{labels[i]}_{labels[j]}"] = sig
ch = pd.DataFrame(rows)
ch.to_csv(TABLES / f"temporal_changes_{name}.csv", index=False)
np.savez_compressed(work / "temporal_arrays.npz", **maps,
                    **{f"dem_{labels[k]}": dems[k][0].astype(np.float32) for k in range(len(dems))})
summary = {"site": name, "n_low_tide_passes": int(len(passes)), "n_periods": NP, "random_scale_a": A,
           "null_test": null, "periods": periods, "changes": rows}
(TABLES / f"temporal_summary_{name}.json").write_text(json.dumps(summary, indent=1, default=str))
print(pd.DataFrame(periods).round(3).to_string(index=False), flush=True)
print(json.dumps(null, indent=1), flush=True)
print(ch.round(3).to_string(index=False), flush=True)
