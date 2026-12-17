"""Step 2 - Server-side subsetting of PIXC granules over a site (OPeNDAP), resumable.

Usage: python scripts/02_fetch_pixc.py arcachon [--workers 3] [--limit N]
Each granule becomes <DATA>/pixc/<site>/<granule>.parquet ; progress i/N is printed.
Granules already listed in <DATA>/logs/fetch_pixc_<site>.json are skipped.
"""

import argparse
import json
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed

import pandas as pd
from common import DATA, TABLES, site

from swot_coastal import opendap, pixc
from swot_coastal.progress import Progress, StepState

ap = argparse.ArgumentParser()
ap.add_argument("site")
ap.add_argument("--limit", type=int, default=None)
ap.add_argument("--workers", type=int, default=3)
ap.add_argument("--inventory", default="pixc")
ap.add_argument("--bbox", type=float, nargs=4, default=None)
ap.add_argument("--tag", default="", help="state-file suffix, e.g. _v2 to re-extract with new variables")
a = ap.parse_args()

s = site(a.site)
bbox = a.bbox or s["bbox"]
inv = pd.read_csv(TABLES / f"inventory_{a.site}_{a.inventory}.csv")
tiles = s.get("pixc", {}).get("tiles")
if tiles:
    inv = inv[inv["tile"].isin(tiles)]
out_dir = DATA / "pixc" / a.site
out_dir.mkdir(parents=True, exist_ok=True)
state = StepState(DATA / "logs" / f"fetch_pixc_{a.site}{a.tag}.json")
todo = [r for r in inv.itertuples() if not state.is_done(r.granule)]
if a.limit:
    todo = todo[: a.limit]
print(f"{len(inv)} acquisitions, {len(todo)} à extraire", flush=True)
lock = threading.Lock()
local = threading.local()


def session():
    if getattr(local, "sess", None) is None or time.time() - local.t > 3000:
        local.sess = opendap.make_session()
        local.t = time.time()
    return local.sess


def one(r):
    url = opendap.granule_url(r.collection, r.granule)
    data, attrs = opendap.subset_pixc(session(), url, bbox, pixc.PIXC_VARIABLES)
    attrs_path = out_dir / "_attributes.json"
    with lock:
        if not attrs_path.exists():
            attrs_path.write_text(json.dumps(attrs, indent=1))
    if data is None or len(data["latitude"]) == 0:
        return 0
    df = pixc.to_frame(data)
    tmp = out_dir / f"{r.granule}.part.parquet"
    df.to_parquet(tmp, compression="zstd", index=False)
    tmp.rename(out_dir / f"{r.granule}.parquet")
    return len(df)


prog = Progress(len(todo), f"PIXC {a.site}")
with ThreadPoolExecutor(a.workers) as ex:
    futs = {ex.submit(one, r): r for r in todo}
    for i, f in enumerate(as_completed(futs), 1):
        r = futs[f]
        try:
            n = f.result()
            with lock:
                state.mark(r.granule, {"points": n})
            prog(i, f"{r.granule} {n} points")
        except Exception as e:  # failed granules are retried on the next run
            prog(i, f"{r.granule} ÉCHEC {e}")
