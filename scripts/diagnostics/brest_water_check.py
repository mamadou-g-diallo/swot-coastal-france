"""Diagnostic (Brest): SWOT open-water height minus gauge level per pass, and error structure of the DEM.

Open water = PIXC classes 4/7 inside the rade polygon, |cross-track| 10-60 km, quality-filtered; for each
pass, median(H_IGN69 - tide) should be ~0 if the gauge level, timing and datum chain are right.
Usage: python scripts/diagnostics/brest_water_check.py brest
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import DATA, TABLES, site  # noqa: E402

from swot_coastal import datum, pixc  # noqa: E402

name = sys.argv[1] if len(sys.argv) > 1 else "brest"
s = site(name)
raf = datum.GeoidGrid(DATA / "ref" / "datum" / "fr_ign_RAF20.tif")
passes = pd.read_csv(TABLES / f"axis1_passes_{name}.csv")
from shapely import contains_xy  # noqa: E402
from shapely.geometry import Polygon  # noqa: E402

poly = Polygon(s["lagoon_polygon"])
rows = []
for r in passes.itertuples():
    f = DATA / "pixc" / name / f"{r.granule}.parquet"
    if not f.exists() or not np.isfinite(r.tide_ign69):
        continue
    df = pd.read_parquet(f, columns=["latitude", "longitude", "height", "classification", "geolocation_qual",
                                     "cross_track", "solid_earth_tide", "load_tide_fes", "pole_tide"])
    m = pixc.quality_mask(df, classes=(4, 7), min_cross_track=10_000, max_cross_track=60_000)
    m &= contains_xy(poly, df["longitude"].to_numpy(), df["latitude"].to_numpy())
    if m.sum() < 200:
        continue
    d = df[m]
    H = datum.ellipsoid_to_ign69(pixc.corrected_height(d), d["longitude"], d["latitude"], raf)
    e = H - r.tide_ign69
    rows.append({"granule": r.granule, "pass": r._2, "tile": r.tile, "tide": r.tide_ign69, "n": int(m.sum()),
                 "median": float(np.median(e)), "nmad": float(1.4826 * np.median(np.abs(e - np.median(e)))),
                 "ct_km": float(np.median(np.abs(d["cross_track"])) / 1000)})
out = pd.DataFrame(rows)
out.to_csv(TABLES / f"diagnostic_open_water_{name}.csv", index=False)
print(out.groupby("tile")[["median", "nmad", "ct_km"]].median().round(3).to_string(), flush=True)
print(out.sort_values("tide").round(3).to_string(index=False), flush=True)
