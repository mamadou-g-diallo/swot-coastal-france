"""Reference elevation models from the IGN Géoplateforme (WMS-R raw elevation).

``IGNF_LIDAR-HD_MNT_ELEVATION.ELEVATIONGRIDCOVERAGE.LAMB93`` serves the LiDAR HD
digital terrain model (NGF-IGN69 altitudes, Lambert-93) as 32-bit floats
(``image/x-bil;bits=32``). ``ELEVATION.ELEVATIONGRIDCOVERAGE.HIGHRES`` serves RGE ALTI
(1 m, which includes Litto3D on the coast where it exists). Tiles are cached as
GeoTIFF so that interrupted downloads resume.

Over tidal flats a LiDAR DTM only measures the *emerged* part at flight time; the
areas under water appear as flat surfaces (water level or interpolation). They must be
masked before validation (``flat_water_mask``).
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .gridding import Grid

WMS_R = "https://data.geopf.fr/wms-r"
LAYERS = {
    "lidarhd": "IGNF_LIDAR-HD_MNT_ELEVATION.ELEVATIONGRIDCOVERAGE.LAMB93",
    "rgealti": "ELEVATION.ELEVATIONGRIDCOVERAGE.HIGHRES",
}


def fetch_tile(layer, bbox, size, path):
    """Fetch one raw-elevation tile; ``bbox`` in Lambert-93, ``size`` in pixels."""
    import requests

    from .gridding import write_geotiff

    path = Path(path)
    if path.exists():
        return path
    params = {
        "SERVICE": "WMS", "VERSION": "1.3.0", "REQUEST": "GetMap", "LAYERS": LAYERS.get(layer, layer),
        "STYLES": "", "CRS": "EPSG:2154", "BBOX": ",".join(f"{v:.3f}" for v in bbox),
        "WIDTH": size, "HEIGHT": size, "FORMAT": "image/x-bil;bits=32",
    }
    for attempt in range(5):
        try:
            r = requests.get(WMS_R, params=params, timeout=300)
            r.raise_for_status()
            if len(r.content) == size * size * 4:
                break
            raise RuntimeError(f"unexpected payload ({r.headers.get('content-type')})")
        except Exception:
            if attempt == 4:
                raise
    a = np.frombuffer(r.content, "<f4").reshape(size, size).astype(np.float32)
    a = np.where(a < -900, np.nan, a)
    res = (bbox[2] - bbox[0]) / size
    g = Grid(bbox[0], bbox[3], res, size, size)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".part.tif")
    write_geotiff(tmp, a, g)
    tmp.rename(path)
    return path


def fetch_mosaic(layer, grid: Grid, out_dir, tile_px=2000, progress=None):
    """Fetch tiles covering ``grid`` at its resolution; returns list of tile paths."""
    span = tile_px * grid.res
    xmin, ymin, xmax, ymax = grid.bounds
    xs = np.arange(xmin, xmax, span)
    ys = np.arange(ymin, ymax, span)
    paths = []
    n = len(xs) * len(ys)
    i = 0
    for x in xs:
        for y in ys:
            i += 1
            p = Path(out_dir) / f"{layer}_{grid.res:g}m_{int(x)}_{int(y)}.tif"
            paths.append(fetch_tile(layer, (x, y, x + span, y + span), tile_px, p))
            if progress:
                progress(i, n)
    return paths


def build_vrt(paths, out):
    from osgeo import gdal

    gdal.BuildVRT(str(out), [str(p) for p in paths])
    return out


def flat_water_mask(dem, res, window_m=30.0, max_std=0.03, below=None):
    """Mask of locally flat areas (std < ``max_std`` over ``window_m``), optionally below a level.

    Flat surfaces at the bottom of the tidal range are water at LiDAR flight time.
    """
    from scipy.ndimage import uniform_filter

    a = np.asarray(dem, float)
    w = max(3, int(round(window_m / res)) | 1)
    fill = np.where(np.isfinite(a), a, np.nanmean(a))
    m1 = uniform_filter(fill, w)
    m2 = uniform_filter(fill**2, w)
    std = np.sqrt(np.maximum(m2 - m1**2, 0))
    mask = std < max_std
    if below is not None:
        mask &= a < below
    return mask | ~np.isfinite(a)
