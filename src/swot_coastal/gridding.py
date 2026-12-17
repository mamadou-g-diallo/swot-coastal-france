"""Regular grids and robust binning of scattered points (e.g. PIXC) onto them."""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
import pandas as pd


@dataclass(frozen=True)
class Grid:
    """North-up regular grid: ``x0, y0`` is the upper-left corner, ``res`` in metres."""

    x0: float
    y0: float
    res: float
    nx: int
    ny: int
    crs: str = "EPSG:2154"

    @classmethod
    def from_bounds(cls, xmin, ymin, xmax, ymax, res, crs="EPSG:2154"):
        x0 = np.floor(xmin / res) * res
        y0 = np.ceil(ymax / res) * res
        nx = int(np.ceil((xmax - x0) / res))
        ny = int(np.ceil((y0 - ymin) / res))
        return cls(float(x0), float(y0), float(res), nx, ny, crs)

    @property
    def shape(self):
        return (self.ny, self.nx)

    @property
    def transform(self):
        from affine import Affine

        return Affine(self.res, 0, self.x0, 0, -self.res, self.y0)

    @property
    def bounds(self):
        return (self.x0, self.y0 - self.ny * self.res, self.x0 + self.nx * self.res, self.y0)

    def centers(self):
        x = self.x0 + (np.arange(self.nx) + 0.5) * self.res
        y = self.y0 - (np.arange(self.ny) + 0.5) * self.res
        return np.meshgrid(x, y)

    def index(self, x, y):
        """Row/col of points; ``-1`` outside the grid."""
        col = np.floor((np.asarray(x) - self.x0) / self.res).astype(np.int64)
        row = np.floor((self.y0 - np.asarray(y)) / self.res).astype(np.int64)
        out = (col < 0) | (col >= self.nx) | (row < 0) | (row >= self.ny)
        row[out] = -1
        col[out] = -1
        return row, col

    def coarsen(self, factor: int) -> Grid:
        return Grid(self.x0, self.y0, self.res * factor, int(np.ceil(self.nx / factor)),
                    int(np.ceil(self.ny / factor)), self.crs)


def bin_points(grid: Grid, x, y, z, min_count=1) -> dict:
    """Per-cell median, count and NMAD of ``z``. Cells with < ``min_count`` points are NaN."""
    row, col = grid.index(x, y)
    z = np.asarray(z, dtype=float)
    ok = (row >= 0) & np.isfinite(z)
    flat = row[ok] * grid.nx + col[ok]
    med = np.full(grid.ny * grid.nx, np.nan)
    cnt = np.zeros(grid.ny * grid.nx, dtype=np.int32)
    nmad = np.full(grid.ny * grid.nx, np.nan)
    if flat.size:
        s = pd.DataFrame({"c": flat, "z": z[ok]})
        g = s.groupby("c")["z"]
        m = g.median()
        n = g.size()
        s["ad"] = (s["z"] - m.reindex(s["c"]).to_numpy()).abs()
        mad = s.groupby("c")["ad"].median() * 1.4826
        med[m.index] = m.to_numpy()
        cnt[n.index] = n.to_numpy()
        nmad[mad.index] = mad.to_numpy()
    sparse = cnt < min_count
    med[sparse] = np.nan
    nmad[sparse] = np.nan
    return {"median": med.reshape(grid.shape), "count": cnt.reshape(grid.shape),
            "nmad": nmad.reshape(grid.shape)}


def bin_mean(grid: Grid, x, y, z) -> np.ndarray:
    """Per-cell mean of ``z`` (NaN where no finite value)."""
    row, col = grid.index(x, y)
    z = np.asarray(z, dtype=float)
    ok = (row >= 0) & np.isfinite(z)
    flat = row[ok] * grid.nx + col[ok]
    s = np.bincount(flat, weights=z[ok], minlength=grid.ny * grid.nx)
    n = np.bincount(flat, minlength=grid.ny * grid.nx)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.where(n > 0, s / n, np.nan)
    return out.reshape(grid.shape)


def block_reduce(a, factor: int, func=np.nanmean, min_valid=0.5):
    """Aggregate a 2-D array by ``factor``×``factor`` blocks (pads with NaN)."""
    a = np.asarray(a, dtype=float)
    ny, nx = a.shape
    py, px = (-ny) % factor, (-nx) % factor
    a = np.pad(a, ((0, py), (0, px)), constant_values=np.nan)
    b = a.reshape(a.shape[0] // factor, factor, a.shape[1] // factor, factor).swapaxes(1, 2)
    b = b.reshape(b.shape[0], b.shape[1], -1)
    valid = np.isfinite(b).mean(axis=2)
    import warnings

    with warnings.catch_warnings():
        warnings.simplefilter("ignore", RuntimeWarning)
        out = func(b, axis=2)
    out[valid < min_valid] = np.nan
    return out


def write_geotiff(path, array, grid: Grid, nodata=np.nan):
    import rasterio

    a = np.asarray(array)
    with rasterio.open(path, "w", driver="GTiff", height=grid.ny, width=grid.nx, count=1,
                       dtype=a.dtype, crs=grid.crs, transform=grid.transform, nodata=nodata,
                       compress="deflate") as dst:
        dst.write(a, 1)


def read_on_grid(path, grid: Grid, resampling="average"):
    """Read any raster resampled onto ``grid`` (float32, NaN for nodata)."""
    import rasterio
    from rasterio.enums import Resampling
    from rasterio.vrt import WarpedVRT

    with rasterio.open(path) as src:
        with WarpedVRT(src, crs=grid.crs, transform=grid.transform, width=grid.nx, height=grid.ny,
                       resampling=getattr(Resampling, resampling), src_nodata=src.nodata,
                       nodata=np.nan, dtype="float32") as vrt:
            return vrt.read(1)
