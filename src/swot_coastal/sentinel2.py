"""Sentinel-2 L2A water masks (NDWI) from the Earth Search STAC catalogue (public COGs).

Each scene is read directly from its cloud-optimised GeoTIFFs over the area of
interest, reprojected on the analysis grid, and reduced to a ternary mask
(1 water, 0 dry, NaN cloud/shadow/no data) cached as a compressed ``.npz``.

Water is detected with the McFeeters NDWI = (B03 − B08) / (B03 + B08). The threshold is
computed per scene with Otsu's method over valid pixels, bounded to [−0.15, 0.25] to
remain stable on scenes dominated by one class.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

from .gridding import Grid

EARTH_SEARCH = "https://earth-search.aws.element84.com/v1"
COLLECTION = "sentinel-2-c1-l2a"
VALID_SCL = (2, 4, 5, 6, 7)  # dark area, vegetation, bare soil, water, unclassified


def search(bbox, start, end, max_cloud=60, collection=COLLECTION):
    """Sentinel-2 L2A items over a box from the Earth Search STAC catalogue.

    Parameters
    ----------
    bbox : sequence of float
        ``(lon_min, lat_min, lon_max, lat_max)``.
    start, end : str
        ISO dates.
    max_cloud : float, optional
        Maximum scene cloud cover in percent (default 60).
    collection : str, optional

    Returns
    -------
    list of pystac.Item
        Sorted by date.
    """
    from pystac_client import Client

    c = Client.open(EARTH_SEARCH)
    items = c.search(collections=[collection], bbox=bbox, datetime=f"{start}/{end}",
                     query={"eo:cloud_cover": {"lt": max_cloud}}).item_collection()
    return sorted(items, key=lambda it: it.datetime)


def _asset_href(item, *names):
    for n in names:
        if n in item.assets:
            return item.assets[n].href
    raise KeyError(f"none of {names} in {item.id}")


def _read(href, grid: Grid, resampling):
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.vrt import WarpedVRT

    with rasterio.Env(GDAL_DISABLE_READDIR_ON_OPEN="EMPTY_DIR", GDAL_HTTP_MAX_RETRY="5",
                      GDAL_HTTP_RETRY_DELAY="3"):
        with rasterio.open(href) as src:
            with WarpedVRT(src, crs=grid.crs, transform=grid.transform, width=grid.nx, height=grid.ny,
                           resampling=getattr(Resampling, resampling)) as vrt:
                return vrt.read(1), src.nodata


def otsu(values, bounds=(-0.15, 0.25)):
    """Otsu threshold of a set of index values, bounded.

    Parameters
    ----------
    values : array_like
        NDWI values; non-finite values are ignored.
    bounds : tuple of float, optional
        Clipping interval of the threshold (default -0.15 to 0.25).

    Returns
    -------
    float
        0 if fewer than 100 valid values.
    """
    from skimage.filters import threshold_otsu

    v = values[np.isfinite(values)]
    if v.size < 100:
        return 0.0
    t = float(threshold_otsu(np.clip(v, -1, 1)))
    return float(np.clip(t, *bounds))


def scene_mask(item, grid: Grid, offset=None):
    """NDWI water mask of one scene on a grid.

    Parameters
    ----------
    item : pystac.Item
    grid : Grid
    offset : float, optional
        Reflectance offset (see `item_offset`).

    Returns
    -------
    mask : ndarray
        1 water, 0 dry, NaN cloud, shadow or no data.
    ndwi : ndarray
    threshold : float
    valid_fraction : float
    """
    g, nod = _read(_asset_href(item, "green", "B03"), grid, "bilinear")
    n, _ = _read(_asset_href(item, "nir", "B08"), grid, "bilinear")
    scl, _ = _read(_asset_href(item, "scl", "SCL"), grid, "nearest")
    g = g.astype(np.float32)
    n = n.astype(np.float32)
    if offset is None:
        offset = 0.0
    valid = np.isin(scl, VALID_SCL) & (g > 0) & (n > 0)
    gr = g * 1e-4 + offset
    nr = n * 1e-4 + offset
    with np.errstate(invalid="ignore", divide="ignore"):
        ndwi = (gr - nr) / (gr + nr)
    ndwi[~valid] = np.nan
    thr = otsu(ndwi)
    mask = np.where(valid, (ndwi > thr).astype(np.float32), np.nan)
    return mask, ndwi, thr, float(valid.mean())


def item_offset(item) -> float:
    """Reflectance offset of a scene.

    Collection-1 products and processing baselines 04.00 and later carry a
    -0.1 offset on the bottom-of-atmosphere reflectances.

    Parameters
    ----------
    item : pystac.Item

    Returns
    -------
    float
    """
    for name in ("green", "B03"):
        a = item.assets.get(name)
        if a is not None:
            bands = a.extra_fields.get("raster:bands") or []
            if bands and "offset" in bands[0]:
                return float(bands[0]["offset"])
    pb = item.properties.get("s2:processing_baseline")
    try:
        return -0.1 if float(pb) >= 4.0 else 0.0
    except (TypeError, ValueError):
        return 0.0


def cache_scene(item, grid: Grid, out_dir):
    """Compute and cache the water mask of one scene.

    Parameters
    ----------
    item : pystac.Item
    grid : Grid
    out_dir : str or Path

    Returns
    -------
    Path
        ``<out_dir>/<item id>.npz`` with the mask, NDWI, threshold and date.
    """
    out = Path(out_dir) / f"{item.id}.npz"
    if out.exists():
        return out
    mask, ndwi, thr, vf = scene_mask(item, grid, offset=item_offset(item))
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".part.npz")
    np.savez_compressed(tmp, mask=mask.astype(np.float16), ndwi=ndwi.astype(np.float16),
                        threshold=thr, valid_fraction=vf, datetime=str(item.datetime))
    tmp.rename(out)
    return out


def read_reflectance(item, grid: Grid, bands=("blue", "green", "red", "nir")) -> dict:
    """Bottom-of-atmosphere reflectances of a scene on a grid.

    Parameters
    ----------
    item : pystac.Item
    grid : Grid
    bands : sequence of str, optional
        Common band names (default blue, green, red, nir).

    Returns
    -------
    dict
        Band name to float32 array, offset applied; NaN outside the valid
        scene classes (clouds, shadows, no data).
    """
    off = item_offset(item)
    scl, _ = _read(_asset_href(item, "scl", "SCL"), grid, "nearest")
    valid = np.isin(scl, VALID_SCL)
    out = {}
    for b in bands:
        alias = {"blue": "B02", "green": "B03", "red": "B04", "nir": "B08"}.get(b, b)
        a, _ = _read(_asset_href(item, b, alias), grid, "bilinear")
        a = a.astype(np.float32)
        r = a * 1e-4 + off
        r[(~valid) | (a <= 0)] = np.nan
        out[b] = r
    return out
