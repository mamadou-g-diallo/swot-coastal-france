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
    """Fetch one raw-elevation tile from the IGN WMS-R service and cache it.

    Parameters
    ----------
    layer : str
        ``"lidarhd"``, ``"rgealti"`` or a full layer name.
    bbox : sequence of float
        Lambert-93 bounds ``(xmin, ymin, xmax, ymax)``.
    size : int
        Tile size in pixels (square).
    path : str or Path
        GeoTIFF cache file; returned at once if it exists.

    Returns
    -------
    Path
    """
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
    """Fetch the tiles covering a grid at its resolution.

    Parameters
    ----------
    layer : str
    grid : Grid
    out_dir : str or Path
    tile_px : int, optional
        Tile size in pixels (default 2000).
    progress : callable, optional
        Called as ``progress(i, n)``.

    Returns
    -------
    list of Path
    """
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
    """Build a GDAL virtual mosaic of tiles.

    Parameters
    ----------
    paths : iterable of Path
    out : str or Path

    Returns
    -------
    str or Path
        ``out``.
    """
    from osgeo import gdal

    gdal.BuildVRT(str(out), [str(p) for p in paths])
    return out


def flat_water_mask(dem, res, window_m=30.0, max_std=0.03, below=None):
    """Locally flat areas of a DTM, i.e. water at the LiDAR flight time.

    Parameters
    ----------
    dem : array_like
    res : float
        Cell size (m).
    window_m : float, optional
        Window of the local standard deviation (default 30 m).
    max_std : float, optional
        Flatness threshold (default 0.03 m).
    below : float, optional
        Only flag flat areas below this elevation.

    Returns
    -------
    ndarray of bool
        Also True where the DTM has no data.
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
