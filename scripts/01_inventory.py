"""Step 1 - Inventory of SWOT acquisitions over each site (CMR search, one granule per acquisition).

Usage: python scripts/01_inventory.py [arcachon gironde]
Writes results/tables/inventory_<site>_<product>.csv
"""

import sys

import pandas as pd
from common import TABLES, site

from swot_coastal import granules


def run(name):
    s = site(name)
    for key in ("pixc", "raster"):
        if key not in s:
            continue
        cfg = s[key]
        names, ccid = granules.search(cfg["short_name"], s["bbox"])
        best = granules.best_granules(names, tiles=set(cfg["tiles"]) if "tiles" in cfg else None)
        if key == "raster":
            best = [g for g in best if cfg.get("grid", "") in g.name]
        rows = [{"granule": g.name, "product": g.product, "cycle": g.cycle, "pass": g.pass_number,
                 "tile": g.tile, "start": g.start, "crid": g.crid, "counter": g.counter,
                 "collection": ccid} for g in best]
        df = pd.DataFrame(rows)
        out = TABLES / f"inventory_{name}_{key}.csv"
        df.to_csv(out, index=False)
        print(f"{name} {key}: {len(names)} granules CMR -> {len(df)} acquisitions -> {out.name}", flush=True)
        if len(df):
            print(df.groupby(["pass", "tile"]).size().to_string(), flush=True)


if __name__ == "__main__":
    for n in sys.argv[1:] or ["arcachon", "gironde"]:
        run(n)
