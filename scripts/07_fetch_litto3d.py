"""Step 7 - Litto3D (SHOM/IGN) topo-bathymetric DTM over a site, aggregated to the 10-m grid (resumable).

Usage: python scripts/07_fetch_litto3d.py brest finistere2014 [--keep-archives]
Only the 5-km packages that contain intertidal or subtidal cells of the site polygon are downloaded
(SHOM INSPIRE download service, open licence). Outputs, Lambert-93, NGF-IGN69:
  <DATA>/reference/<site>/ref_litto3d_10m_mean.tif and ref_litto3d_10m_std.tif
"""

import argparse
import shutil

import numpy as np
from common import DATA, site

from swot_coastal import datum, litto3d
from swot_coastal.gridding import Grid, write_geotiff
from swot_coastal.progress import Progress, StepState

ap = argparse.ArgumentParser()
ap.add_argument("site")
ap.add_argument("product", choices=sorted(litto3d.PRODUCTS))
ap.add_argument("--keep-archives", action="store_true")
a = ap.parse_args()
s = site(a.site)
lo0, la0, lo1, la1 = s["bbox"]
x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
g10 = Grid.from_bounds(min(x), min(y), max(x), max(y), s["grid_res_m"])

# packages selected on the site polygon (1-km mask, all elevations: the polygon is mostly water/flats)
from shapely import contains_xy  # noqa: E402
from shapely.geometry import Polygon  # noqa: E402

poly = s["lagoon_polygon"]
px, py = datum.to_lambert93([p[0] for p in poly], [p[1] for p in poly])
g1k = Grid.from_bounds(min(x), min(y), max(x), max(y), 500.0)
X, Y = g1k.centers()
mask = contains_xy(Polygon(zip(px, py)), X, Y)
names = litto3d.select_packages(litto3d.list_packages(a.product), g1k, mask)
print(f"{len(names)} paquets Litto3D {a.product} sur {a.site}: {names}", flush=True)

out = DATA / "reference" / a.site / "litto3d"
out.mkdir(parents=True, exist_ok=True)
state = StepState(DATA / "logs" / f"litto3d_{a.site}.json")
acc = out / "accumulators.npz"
if acc.exists():
    z = np.load(acc)
    mean, std, count = z["mean"], z["std"], z["count"]
else:
    mean = np.full(g10.shape, np.nan, np.float32)
    std = np.full(g10.shape, np.nan, np.float32)
    count = np.zeros(g10.shape, np.int16)
prog = Progress(len(names), f"Litto3D {a.site}")
for i, n in enumerate(names, 1):
    if state.is_done(n):
        prog(i, f"{n} (déjà fait)")
        continue
    arc = litto3d.download_package(a.product, n, out / "archives")
    tmp = out / "extract" / n
    files = litto3d.extract_dtm(arc, tmp)
    litto3d.aggregate_into(files, g10, mean, std, count)
    np.savez(out / "accumulators.part.npz", mean=mean, std=std, count=count)
    (out / "accumulators.part.npz").replace(acc)
    shutil.rmtree(tmp, ignore_errors=True)
    if not a.keep_archives:
        arc.unlink()
    state.mark(n, {"subtiles": len(files), "valid_cells": int(np.isfinite(mean).sum())})
    prog(i, f"{n}: {len(files)} dalles 1 km, {np.isfinite(mean).sum()} cellules 10 m valides")
write_geotiff(DATA / "reference" / a.site / "ref_litto3d_10m_mean.tif", mean, g10)
write_geotiff(DATA / "reference" / a.site / "ref_litto3d_10m_std.tif", std, g10)
print("grille", g10, flush=True)
