"""Litto3D (SHOM/IGN) topo-bathymetric DTM: open download, extraction and aggregation.

Litto3D is the French national coastal land-sea elevation model (topographic and
bathymetric airborne LiDAR, NGF-IGN69 altitudes, Lambert-93, 1-m DTM). It is open data
(Licence Ouverte 2.0) and distributed by the SHOM INSPIRE download service as 7z
"pre-packages" of 5 km x 5 km, named ``XXXX_YYYY`` after the upper-left corner in km
(the package covers ``[X, X+5] x [Y-5, Y]`` km). Each package holds 1-km sub-tiles with
point clouds, 1-m and 5-m DTMs (ESRI ASCII grids) and source/distance masks. Only the
1-m DTM is extracted here; the archive is deleted after aggregation to save disk space.

Note: the SHOM WMS-R service only renders Litto3D as colour images (RGBA, even when a
``image/x-bil;bits=32`` format is requested), so it cannot be used for elevations.
"""

from __future__ import annotations

import hashlib
import subprocess
from pathlib import Path

import numpy as np

from .gridding import Grid

SERVICE = "https://services.data.shom.fr/INSPIRE/telechargement/prepackageGroup"
PRODUCTS = {
    "finistere2014": "LITTO3D_FINISTR_2014_PACK_DL",
    "bretagne2018": "LITTO3D_BZH_2018_2021_PACK_DL",
    "naq2020": "LITTO3D_NAQ_2020_2022_PACK_DL",
}


def list_packages(product: str) -> list[str]:
    """Names of the downloadable packages of a Litto3D product.

    Parameters
    ----------
    product : str
        Key of `PRODUCTS` (e.g. ``"naq2020"``) or a SHOM package-group name.

    Returns
    -------
    list of str
        Package names ``XXXX_YYYY`` (upper-left corner in km, Lambert-93).
    """
    import requests

    r = requests.get(f"{SERVICE}/{PRODUCTS.get(product, product)}", timeout=120)
    r.raise_for_status()
    return sorted(p["prepackageName"] for p in r.json()["prepackageResources"])


def package_bounds(name: str) -> tuple[float, float, float, float]:
    """Lambert-93 bounds of a package.

    Parameters
    ----------
    name : str
        ``XXXX_YYYY`` package name.

    Returns
    -------
    tuple of float
        ``(xmin, ymin, xmax, ymax)`` in metres; a package covers 5 km x 5 km.
    """
    x, y = (int(v) * 1000 for v in name.split("_"))
    return (x, y - 5000, x + 5000, y)


def select_packages(names, mask_grid: Grid, mask: np.ndarray) -> list[str]:
    """Packages that contain at least one selected cell.

    Parameters
    ----------
    names : iterable of str
        Candidate package names.
    mask_grid : Grid
        Grid of the selection mask.
    mask : ndarray of bool
        Cells to cover (tested at their centres).

    Returns
    -------
    list of str
    """
    X, Y = mask_grid.centers()
    xs, ys = X[mask], Y[mask]
    out = []
    for n in names:
        x0, y0, x1, y1 = package_bounds(n)
        if np.any((xs >= x0) & (xs < x1) & (ys >= y0) & (ys < y1)):
            out.append(n)
    return out


def _md5(path, chunk=1 << 22):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(chunk), b""):
            h.update(b)
    return h.hexdigest()


def download_package(product: str, name: str, out_dir) -> Path:
    """Download one package, resuming partial files.

    Parameters
    ----------
    product : str
        See `list_packages`.
    name : str
        Package name.
    out_dir : str or Path

    Returns
    -------
    Path
        The 7z archive, checked against the published size and MD5.

    Raises
    ------
    RuntimeError
        After five failed attempts.
    """
    import requests

    base = f"{SERVICE}/{PRODUCTS.get(product, product)}/prepackage/{name}"
    info = requests.get(base, timeout=120).json()["downloadFiles"][0]
    out = Path(out_dir) / info["fileName"]
    out.parent.mkdir(parents=True, exist_ok=True)
    for _ in range(5):
        done = out.stat().st_size if out.exists() else 0
        if done < info["fileSize"]:
            headers = {"Range": f"bytes={done}-"} if done else {}
            with requests.get(f"{base}/file/{info['fileName']}", headers=headers, stream=True, timeout=600) as r:
                r.raise_for_status()
                mode = "ab" if r.status_code == 206 else "wb"
                with open(out, mode) as f:
                    for b in r.iter_content(1 << 22):
                        f.write(b)
        if out.stat().st_size == info["fileSize"] and _md5(out) == info["fileMd5"]:
            return out
        out.unlink(missing_ok=True)
    raise RuntimeError(f"Litto3D package {name}: download failed or MD5 mismatch")


def extract_dtm(archive, out_dir) -> list[Path]:
    """Extract the 1-m DTM ASCII grids of a package with the ``7z`` command.

    Parameters
    ----------
    archive : str or Path
    out_dir : str or Path

    Returns
    -------
    list of Path
        Extracted ``*_MNT_*.asc`` files (1-km sub-tiles).
    """
    out_dir = Path(out_dir)
    subprocess.run(["7z", "x", "-y", "-bd", f"-o{out_dir}", str(archive), "*/MNT1m/*.asc", "-r"],
                   check=True, stdout=subprocess.DEVNULL)
    return sorted(out_dir.rglob("*_MNT_*.asc"))


def aggregate_into(asc_files, grid: Grid, mean, std, count, min_valid=0.5):
    """Aggregate 1-m DTM tiles onto a coarser grid, in place.

    The sub-tiles are aligned on whole metres, so each cell gathers the
    ``res x res`` one-metre pixels whose centres fall inside it.

    Parameters
    ----------
    asc_files : iterable of Path
        ESRI ASCII grids of 1 m.
    grid : Grid
        Target grid (integer resolution in metres).
    mean, std : ndarray
        Output arrays of shape ``grid.shape``, updated where a tile has data.
    count : ndarray of int
        Number of tiles that wrote each cell, incremented.
    min_valid : float, optional
        Minimum fraction of valid 1-m pixels in a cell (default 0.5).
    """
    import rasterio

    f = int(round(grid.res))
    for p in asc_files:
        with rasterio.open(p) as src:
            a = src.read(1).astype(np.float64)
            nod = src.nodata if src.nodata is not None else -99999
            a[(a == nod) | (a < -9000)] = np.nan
            cx, cy = src.bounds.left + 0.5, src.bounds.top - 0.5  # centre of the first 1-m pixel
        # target cell of the first pixel centre, and its offset (in pixels) inside that cell
        c0 = int(np.floor((cx - grid.x0) / grid.res))
        r0 = int(np.floor((grid.y0 - cy) / grid.res))
        off_x = int(round(cx - grid.x0 - c0 * grid.res))
        off_y = int(round(grid.y0 - cy - r0 * grid.res))
        a = np.pad(a, ((off_y, (-(a.shape[0] + off_y)) % f), (off_x, (-(a.shape[1] + off_x)) % f)),
                   constant_values=np.nan)
        ny, nx = a.shape[0] // f, a.shape[1] // f
        b = a.reshape(ny, f, nx, f).swapaxes(1, 2).reshape(ny, nx, -1)
        valid = np.isfinite(b).mean(axis=2)
        with np.errstate(all="ignore"):
            import warnings

            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                m = np.nanmean(b, axis=2)
                s = np.nanstd(b, axis=2)
        m[valid < min_valid] = np.nan
        s[valid < min_valid] = np.nan
        for i in range(m.shape[0]):
            r = r0 + i
            if not 0 <= r < grid.ny:
                continue
            j0, j1 = max(0, -c0), min(m.shape[1], grid.nx - c0)
            if j1 <= j0:
                continue
            row_m, row_s = m[i, j0:j1], s[i, j0:j1]
            ok = np.isfinite(row_m)
            cols = np.arange(c0 + j0, c0 + j1)[ok]
            mean[r, cols] = row_m[ok]
            std[r, cols] = row_s[ok]
            count[r, cols] += 1
