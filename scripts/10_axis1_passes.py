"""Step 10 - Axis 1: per-pass processing of the PIXC subsets over the intertidal site (resumable).

For each acquisition:
  * quality filter (geolocation_qual bad/degraded bits, dark water, |cross-track| window);
  * crust-fixed height (solid-earth, load and pole tides removed) -> NGF-IGN69 with RAF20;
  * tide level from the REFMAR gauge at the acquisition time (+ tide phase);
  * robust binning on the 50-m grid (median, NMAD, count, median cross-track, water fraction
    of the PIXC classification).
Outputs <DATA>/work/<site>/passes/<granule>.npz and results/tables/axis1_passes_<site>.csv.

Usage: python scripts/10_axis1_passes.py arcachon
"""

import sys

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from common import DATA, TABLES, site

from swot_coastal import datum, pixc, tide
from swot_coastal import uncertainty
from swot_coastal.gridding import Grid, bin_mean, bin_points
from swot_coastal.progress import Progress

name = sys.argv[1] if len(sys.argv) > 1 else "arcachon"
s = site(name)
lo0, la0, lo1, la1 = s["bbox"]
x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
g10 = Grid.from_bounds(min(x), min(y), max(x), max(y), s["grid_res_m"])
g = g10.coarsen(int(s["swot_res_m"] / s["grid_res_m"]))
raf = datum.GeoidGrid(datum.download_raf20(DATA / "ref" / "datum" / "fr_ign_RAF20.tif"))
ser = pd.read_parquet(DATA / "tide" / f"{s['tide_gauge']}.parquet")
inv = pd.read_csv(TABLES / f"inventory_{name}_pixc.csv")
inv = inv[inv["tile"].isin(s["pixc"]["tiles"])]
out = DATA / "work" / name / "passes"
out.mkdir(parents=True, exist_ok=True)
rows = []
prog = Progress(len(inv), f"axe 1 {name}")
for i, r in enumerate(inv.itertuples(), 1):
    f = DATA / "pixc" / name / f"{r.granule}.parquet"
    npz = out / f"{r.granule}.npz"
    if not f.exists():
        prog(i, f"{r.granule} absent")
        continue
    if npz.exists() and "sigma" not in np.load(npz, allow_pickle=True).files and (
            "dheight_dphase" in pq.read_schema(f).names):
        npz.unlink()  # re-extracted with the uncertainty variables: recompute this pass
    if npz.exists():
        meta = dict(np.load(npz, allow_pickle=True)["meta"].item())
        rows.append(meta)
        prog(i, f"{r.granule} (déjà fait)")
        continue
    df = pd.read_parquet(f)
    if len(df) < 1000:
        prog(i, f"{r.granule} trop peu de points")
        continue
    t = pixc.acquisition_time(df)
    lvl = float(tide.level_at(ser, [t])[0])
    ph = tide.tide_phase(ser, t)
    h = datum.ellipsoid_to_ign69(pixc.corrected_height(df), df["longitude"], df["latitude"], raf)
    m = pixc.quality_mask(df, min_cross_track=3000.0, max_cross_track=64000.0)
    xx, yy = datum.to_lambert93(df["longitude"].to_numpy()[m], df["latitude"].to_numpy()[m])
    b = bin_points(g, xx, yy, h[m], min_count=3)
    ct = bin_points(g, xx, yy, np.abs(df["cross_track"].to_numpy()[m]), min_count=3)["median"]
    wat = bin_points(g, xx, yy, np.isin(df["classification"].to_numpy()[m], pixc.WATER_CLASSES).astype(float),
                     min_count=3)
    sig0 = bin_points(g, xx, yy, df["sig0"].to_numpy()[m], min_count=3)["median"]
    # predicted 1-sigma of the cell median from the per-pixel phase-noise uncertainty
    sig_pix = pixc.height_uncertainty(df)[m]
    var_mean = bin_mean(g, xx, yy, sig_pix**2)
    sigma = uncertainty.sigma_of_median(var_mean, b["count"])
    sig_med = bin_points(g, xx, yy, sig_pix, min_count=3)["median"]
    qual_frac = float(m.mean())
    meta = {"granule": r.granule, "pass": r._4, "tile": r.tile, "cycle": r.cycle, "time": str(t)[:19],
            "tide_ign69": lvl, "rising": ph["rising"], "tide_fraction": ph["fraction"],
            "lw": ph["lw"], "hw": ph["hw"], "n_points": len(df), "kept_fraction": qual_frac,
            "n_cells": int(np.isfinite(b["median"]).sum())}
    np.savez_compressed(out / f"{r.granule}.part.npz", h=b["median"].astype(np.float32),
                        nmad=b["nmad"].astype(np.float32), count=b["count"].astype(np.int32),
                        ct=ct.astype(np.float32), water=wat["median"].astype(np.float32),
                        sig0=sig0.astype(np.float32), sigma=sigma.astype(np.float32),
                        sigma_pix=sig_med.astype(np.float32), meta=np.array(meta, dtype=object))
    (out / f"{r.granule}.part.npz").rename(npz)
    rows.append(meta)
    prog(i, f"{r.granule} marée {lvl:+.2f} m, {meta['n_cells']} cellules")
pd.DataFrame(rows).sort_values("time").to_csv(TABLES / f"axis1_passes_{name}.csv", index=False)
print("grille SWOT", g, flush=True)
