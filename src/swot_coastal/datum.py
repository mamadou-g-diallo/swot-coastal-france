"""Vertical datums: ellipsoidal heights to NGF-IGN69 altitudes (mainland France).

The IGN RAF20 grid gives the height of the IGN69 reference surface above the
GRS80 ellipsoid (RGF93): ``H_IGN69 = h_ellipsoid - N_RAF20``. The grid is
distributed by the PROJ data CDN (``https://cdn.proj.org/fr_ign_RAF20.tif``).

WGS84 (SWOT, ITRF2014 realisation) and GRS80/RGF93 differ by about 1 mm in
ellipsoid shape and a few centimetres in frame (ETRF vs ITRF drift since 1993);
this is below the SWOT pixel noise and is neglected here.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np

RAF20_URL = "https://cdn.proj.org/fr_ign_RAF20.tif"


def download_raf20(path: str | Path) -> Path:
    path = Path(path)
    if not path.exists():
        import requests

        path.parent.mkdir(parents=True, exist_ok=True)
        r = requests.get(RAF20_URL, timeout=300)
        r.raise_for_status()
        path.write_bytes(r.content)
    return path


class GeoidGrid:
    """Bilinear interpolator over a geographic geoid/quasi-geoid GeoTIFF."""

    def __init__(self, path: str | Path):
        import rasterio
        from scipy.interpolate import RegularGridInterpolator

        with rasterio.open(path) as src:
            a = src.read(1).astype(float)
            t = src.transform
            nod = src.nodata
        if nod is not None:
            a[a == nod] = np.nan
        lon = t.c + t.a * (np.arange(a.shape[1]) + 0.5)
        lat = t.f + t.e * (np.arange(a.shape[0]) + 0.5)
        if lat[0] > lat[-1]:
            lat, a = lat[::-1], a[::-1]
        self._f = RegularGridInterpolator((lat, lon), a, bounds_error=False, fill_value=np.nan)

    def __call__(self, lon, lat) -> np.ndarray:
        lon = np.asarray(lon, dtype=float)
        lat = np.asarray(lat, dtype=float)
        return self._f(np.column_stack([lat.ravel(), lon.ravel()])).reshape(lon.shape)


def ellipsoid_to_ign69(h, lon, lat, grid: GeoidGrid) -> np.ndarray:
    """Convert ellipsoidal heights to NGF-IGN69 altitudes with RAF20."""
    return np.asarray(h, dtype=float) - grid(lon, lat)


def to_lambert93(lon, lat):
    """Project geographic coordinates to RGF93 / Lambert-93 (EPSG:2154)."""
    from pyproj import Transformer

    tr = Transformer.from_crs(4326, 2154, always_xy=True)
    return tr.transform(np.asarray(lon), np.asarray(lat))
