"""Step 5 - Server-side subsetting of SWOT Raster (100 m) granules over a site, resumable.

Usage: python scripts/05_fetch_raster.py gironde [--workers 2]
Valid water pixels of each granule are stored as points in <DATA>/raster/<site>/<granule>.parquet
"""

import argparse
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import numpy as np
import pandas as pd
from common import DATA, TABLES, site
from pyproj import Transformer

from swot_coastal import opendap
from swot_coastal.pixc import SWOT_EPOCH
from swot_coastal.progress import Progress, StepState

VARS = ["wse", "wse_qual", "wse_uncert", "water_frac", "n_wse_pix", "cross_track", "illumination_time",
        "geoid", "dark_frac", "sig0", "layover_impact", "latitude", "longitude"]

ap = argparse.ArgumentParser()
ap.add_argument("site")
ap.add_argument("--workers", type=int, default=2)
ap.add_argument("--limit", type=int, default=None)
a = ap.parse_args()
s = site(a.site)
inv = pd.read_csv(TABLES / f"inventory_{a.site}_raster.csv")
tr = Transformer.from_crs(4326, s["epsg_utm"], always_xy=True)
lo0, la0, lo1, la1 = s["bbox"]
xs, ys = tr.transform([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
bbox_xy = (min(xs), min(ys), max(xs), max(ys))
out_dir = DATA / "raster" / a.site
out_dir.mkdir(parents=True, exist_ok=True)
state = StepState(DATA / "logs" / f"fetch_raster_{a.site}.json")
todo = [r for r in inv.itertuples() if not state.is_done(r.granule)]
if a.limit:
    todo = todo[: a.limit]
print(f"{len(inv)} acquisitions, {len(todo)} à extraire", flush=True)
local = threading.local()
lock = threading.Lock()


def session():
    if getattr(local, "sess", None) is None or time.time() - local.t > 3000:
        local.sess = opendap.make_session()
        local.t = time.time()
    return local.sess


def one(r):
    data, x, y, _ = opendap.subset_raster(session(), opendap.granule_url(r.collection, r.granule), bbox_xy, VARS)
    if data is None:
        return 0
    X, Y = np.meshgrid(x, y)
    ok = np.isfinite(data["wse"])
    if ok.sum() == 0:
        return 0
    df = pd.DataFrame({"x": X[ok], "y": Y[ok]} | {k: v[ok] for k, v in data.items()})
    df["time"] = SWOT_EPOCH + (df["illumination_time"].to_numpy() * 1e6).astype("timedelta64[us]")
    tmp = out_dir / f"{r.granule}.part.parquet"
    df.to_parquet(tmp, compression="zstd", index=False)
    tmp.rename(out_dir / f"{r.granule}.parquet")
    return int(ok.sum())


prog = Progress(len(todo), f"Raster {a.site}")
with ThreadPoolExecutor(a.workers) as ex:
    futs = {ex.submit(one, r): r for r in todo}
    for i, f in enumerate(as_completed(futs), 1):
        r = futs[f]
        try:
            n = f.result()
            with lock:
                state.mark(r.granule, {"pixels": n})
            prog(i, f"{r.granule} {n} pixels")
        except Exception as e:
            prog(i, f"{r.granule} ÉCHEC {e}")
