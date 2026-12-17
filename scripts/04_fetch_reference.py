"""Step 4 - Reference DTM (IGN LiDAR HD, NGF-IGN69) over the intertidal site, aggregated to 10 m.

Usage: python scripts/04_fetch_reference.py arcachon [--layer lidarhd]
2-m tiles are cached in <DATA>/reference/<site>/tiles ; outputs (10 m, Lambert-93):
  ref_<layer>_10m_mean.tif, ref_<layer>_10m_std.tif (std of the 2-m values in each 10-m cell)
"""

import argparse

import numpy as np
from common import DATA, site

from swot_coastal import datum, reference
from swot_coastal.gridding import Grid, block_reduce, write_geotiff
from swot_coastal.progress import Progress

ap = argparse.ArgumentParser()
ap.add_argument("site")
ap.add_argument("--layer", default="lidarhd")
ap.add_argument("--fine", type=float, default=2.0)
a = ap.parse_args()
s = site(a.site)
lo0, la0, lo1, la1 = s["bbox"]
x, y = datum.to_lambert93([lo0, lo1, lo0, lo1], [la0, la0, la1, la1])
g10 = Grid.from_bounds(min(x), min(y), max(x), max(y), s["grid_res_m"])
factor = int(round(g10.res / a.fine))
tile_px = 2000
span = tile_px * a.fine
out = DATA / "reference" / a.site
mean = np.full(g10.shape, np.nan, np.float32)
std = np.full(g10.shape, np.nan, np.float32)
xs = np.arange(g10.x0, g10.x0 + g10.nx * g10.res, span)
ys = np.arange(g10.y0, g10.y0 - g10.ny * g10.res, -span)
prog = Progress(len(xs) * len(ys), f"{a.layer} {a.site}")
i = 0
for tx in xs:
    for ty in ys:  # ty = top edge
        i += 1
        p = out / "tiles" / f"{a.layer}_{a.fine:g}m_{int(tx)}_{int(ty)}.tif"
        reference.fetch_tile(a.layer, (tx, ty - span, tx + span, ty), tile_px, p)
        import rasterio

        with rasterio.open(p) as src:
            t = src.read(1)
        m = block_reduce(t, factor, np.nanmean, 0.5)
        sd = block_reduce(t, factor, np.nanstd, 0.5)
        c0 = int(round((tx - g10.x0) / g10.res))
        r0 = int(round((g10.y0 - ty) / g10.res))
        h = min(m.shape[0], g10.ny - r0)
        w = min(m.shape[1], g10.nx - c0)
        mean[r0:r0 + h, c0:c0 + w] = m[:h, :w]
        std[r0:r0 + h, c0:c0 + w] = sd[:h, :w]
        prog(i, p.name)
write_geotiff(out / f"ref_{a.layer}_10m_mean.tif", mean, g10)
write_geotiff(out / f"ref_{a.layer}_10m_std.tif", std, g10)
print("grid", g10, flush=True)
