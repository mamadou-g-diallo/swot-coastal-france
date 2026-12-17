"""Step 6 - Sentinel-2 L2A NDWI water masks on the 10-m analysis grid (Earth Search COGs), resumable.

Usage: python scripts/06_fetch_s2.py arcachon [--workers 3]
Each scene -> <DATA>/s2/<site>/<item>.npz (mask 1/0/NaN, ndwi, Otsu threshold, valid fraction).
"""

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd
from common import DATA, TABLES, site

from swot_coastal import datum, sentinel2
from swot_coastal.gridding import Grid
from swot_coastal.progress import Progress

ap = argparse.ArgumentParser()
ap.add_argument("site")
ap.add_argument("--workers", type=int, default=3)
a = ap.parse_args()
s = site(a.site)
cfg = s["sentinel2"]
lo0, la0, lo1, la1 = s["bbox"]
x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
grid = Grid.from_bounds(min(x), min(y), max(x), max(y), s["grid_res_m"])
items = sentinel2.search(s["bbox"], cfg["start"], cfg["end"], cfg["max_cloud"])
pd.DataFrame([{"id": it.id, "datetime": it.datetime, "cloud": it.properties.get("eo:cloud_cover"),
               "baseline": it.properties.get("s2:processing_baseline")} for it in items]).to_csv(
    TABLES / f"inventory_{a.site}_s2.csv", index=False)
out = DATA / "s2" / a.site
prog = Progress(len(items), f"S2 {a.site}")
with ThreadPoolExecutor(a.workers) as ex:
    futs = {ex.submit(sentinel2.cache_scene, it, grid, out): it for it in items}
    for i, f in enumerate(as_completed(futs), 1):
        it = futs[f]
        try:
            f.result()
            prog(i, it.id)
        except Exception as e:
            prog(i, f"{it.id} ÉCHEC {e}")
