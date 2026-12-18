"""Server-side subsetting of SWOT granules through the NASA Earthdata OPeNDAP (Hyrax) service.

A full PIXC tile weighs about 0.9 GB. Over a coastal site only a few percent of
the points are needed, so instead of downloading whole granules we:

1. read the dataset structure (``.dmr.xml``) to get the size of the point dimension;
2. read a strided sample of latitude/longitude to locate the contiguous index range
   covering the area of interest (PIXC points are stored line by line along track);
3. request only the needed variables over that index range, in blocks, and keep the
   points that fall inside the bounding box.

Authentication uses an Earthdata Login bearer token obtained by ``earthaccess``
from the user's ``~/.netrc``; the token is never written to disk or logged.
Every request is retried with exponential back-off.
"""

from __future__ import annotations

import io
import time
import xml.etree.ElementTree as ET

import numpy as np

OPENDAP_ROOT = "https://opendap.earthdata.nasa.gov/collections/{ccid}/granules/{granule}"
_DAP4_NS = "{http://xml.opendap.org/ns/DAP/4.0#}"


def make_session():
    """HTTP session authenticated on NASA Earthdata.

    Returns
    -------
    requests.Session
        Session carrying a bearer token obtained by earthaccess from
        ``~/.netrc``; the token is kept in memory only.
    """
    import earthaccess
    import requests

    auth = earthaccess.login(strategy="netrc")
    s = requests.Session()
    s.headers["Authorization"] = "Bearer " + auth.token["access_token"]
    return s


def granule_url(ccid: str, granule: str) -> str:
    """OPeNDAP URL of a granule.

    Parameters
    ----------
    ccid : str
        Collection concept id.
    granule : str
        Granule name.

    Returns
    -------
    str
    """
    return OPENDAP_ROOT.format(ccid=ccid, granule=granule)


def _get(session, url, params=None, timeout=600, retries=6):
    delay = 5.0
    last = None
    for _ in range(retries):
        try:
            r = session.get(url, params=params, timeout=timeout)
            if r.status_code == 200:
                return r
            last = RuntimeError(f"HTTP {r.status_code} for {url.split('/')[-1]}")
            if r.status_code in (400, 401, 403, 404):
                break
        except Exception as e:  # network errors: retry
            last = e
        time.sleep(delay)
        delay = min(delay * 2, 120)
    raise RuntimeError(f"OPeNDAP request failed: {last}")


def parse_dmr(xml_text: str) -> dict:
    """Parse a DAP4 dataset description (DMR).

    Parameters
    ----------
    xml_text : str

    Returns
    -------
    dict
        ``{"dims": {name: size}, "vars": {"/group/var": {"type", "dims", "attrs"}}}``.
    """
    root = ET.fromstring(xml_text)
    out = {"dims": {}, "vars": {}}
    numeric = {"Float32", "Float64", "Int8", "Int16", "Int32", "Int64",
               "UInt8", "UInt16", "UInt32", "UInt64", "Byte", "Char"}

    def walk(node, path):
        for c in node:
            tag = c.tag.replace(_DAP4_NS, "")
            if tag == "Dimension":
                out["dims"][(path + "/" + c.get("name")).lstrip("/")] = int(c.get("size"))
            elif tag == "Group":
                walk(c, path + "/" + c.get("name"))
            elif tag in numeric:
                attrs = {}
                dims = []
                for a in c:
                    atag = a.tag.replace(_DAP4_NS, "")
                    if atag == "Attribute":
                        vals = [v.text for v in a if v.tag.endswith("Value")]
                        attrs[a.get("name")] = vals[0] if len(vals) == 1 else vals
                    elif atag == "Dim":
                        dims.append(a.get("name"))
                out["vars"][path + "/" + c.get("name")] = {"type": tag, "dims": dims, "attrs": attrs}

    walk(root, "")
    return out


def get_dmr(session, url) -> dict:
    """Download and parse the DMR of a granule.

    Parameters
    ----------
    session : requests.Session
    url : str
        OPeNDAP URL of the granule.

    Returns
    -------
    dict
        See `parse_dmr`.
    """
    return parse_dmr(_get(session, url + ".dmr.xml", timeout=180).text)


def fetch_vars(session, url, variables, slices=None) -> dict:
    """Fetch variables, optionally over index slices.

    Parameters
    ----------
    session : requests.Session
    url : str
    variables : list of str
        DAP4 paths, e.g. ``"/pixel_cloud/height"``.
    slices : dict, optional
        Path to a constraint such as ``"[100:1:200]"`` (inclusive bounds).

    Returns
    -------
    dict
        Path to ``(array, fill_value)``.
    """
    import h5py

    slices = slices or {}
    ce = ";".join(v + slices.get(v, "") for v in variables)
    r = _get(session, url + ".dap.nc4", params={"dap4.ce": ce})
    out = {}
    with h5py.File(io.BytesIO(r.content), "r") as h:
        for v in variables:
            ds = h[v.lstrip("/")]
            arr = ds[()]
            fill = ds.attrs.get("_FillValue")
            out[v] = (arr, fill)
    return out


def bbox_index_range(lat, lon, bbox, stride, n_total, pad=2):
    """Index range of a strided sample that intersects a bounding box.

    Parameters
    ----------
    lat, lon : ndarray
        Strided sample of the point coordinates.
    bbox : sequence of float
        ``(lon_min, lat_min, lon_max, lat_max)``.
    stride : int
        Sampling step of ``lat``/``lon`` in the full point dimension.
    n_total : int
        Size of the point dimension.
    pad : int, optional
        Padding in strides on each side (default 2).

    Returns
    -------
    tuple of int or None
        ``(i0, i1)`` inclusive, or None if no sampled point is in the box.
    """
    lon_min, lat_min, lon_max, lat_max = bbox
    m = (lat >= lat_min) & (lat <= lat_max) & (lon >= lon_min) & (lon <= lon_max)
    idx = np.flatnonzero(m)
    if idx.size == 0:
        return None
    i0 = max(0, (idx.min() - pad) * stride)
    i1 = min(n_total - 1, (idx.max() + pad) * stride)
    return int(i0), int(i1)


def subset_pixc(session, url, bbox, variables, group="pixel_cloud", stride=200,
                block=1_500_000, progress=None):
    """Subset a PIXC granule over a bounding box.

    A strided read of latitude and longitude locates the index range of the
    box, then only the requested variables are read over that range, in blocks.

    Parameters
    ----------
    session : requests.Session
    url : str
    bbox : sequence of float
        ``(lon_min, lat_min, lon_max, lat_max)``.
    variables : list of str
        Variable names of the group (latitude and longitude are always added).
    group : str, optional
        Default ``"pixel_cloud"``.
    stride : int, optional
        Sampling step used to locate the box (default 200).
    block : int, optional
        Points per request (default 1 500 000).
    progress : callable, optional
        Called as ``progress(i, n)`` after each block.

    Returns
    -------
    data : dict or None
        Variable name to array, restricted to the box; fill values of float
        variables become NaN. None if the granule misses the box.
    attrs : dict
        Variable attributes from the DMR (flag meanings, units).
    """
    dmr = get_dmr(session, url)
    n = dmr["dims"].get(f"{group}/points") or dmr["dims"].get("points")
    if n is None:
        raise RuntimeError("point dimension not found in DMR")
    lat_v, lon_v = f"/{group}/latitude", f"/{group}/longitude"
    s = fetch_vars(session, url, [lat_v, lon_v],
                   {lat_v: f"[0:{stride}:{n - 1}]", lon_v: f"[0:{stride}:{n - 1}]"})
    rng = bbox_index_range(s[lat_v][0], s[lon_v][0], bbox, stride, n)
    attrs = {k.split("/")[-1]: v["attrs"] for k, v in dmr["vars"].items() if k.startswith(f"/{group}/")}
    if rng is None:
        return None, attrs
    i0, i1 = rng
    paths = [f"/{group}/{v}" for v in variables]
    for p in (lat_v, lon_v):
        if p not in paths:
            paths.insert(0, p)
    chunks = {p: [] for p in paths}
    starts = list(range(i0, i1 + 1, block))
    for k, a in enumerate(starts):
        b = min(a + block - 1, i1)
        got = fetch_vars(session, url, paths, {p: f"[{a}:1:{b}]" for p in paths})
        lat, lon = got[lat_v][0], got[lon_v][0]
        keep = (lat >= bbox[1]) & (lat <= bbox[3]) & (lon >= bbox[0]) & (lon <= bbox[2])
        for p in paths:
            arr, fill = got[p]
            arr = arr[keep]
            if fill is not None and np.issubdtype(arr.dtype, np.floating):
                arr = np.where(arr == fill, np.nan, arr)
            chunks[p].append(arr)
        if progress:
            progress(k + 1, len(starts))
    data = {p.split("/")[-1]: np.concatenate(v) for p, v in chunks.items()}
    return data, attrs


def subset_raster(session, url, bbox_xy, variables, x_name="x", y_name="y"):
    """Subset a SWOT Raster granule over a box in its native UTM projection.

    Parameters
    ----------
    session : requests.Session
    url : str
    bbox_xy : sequence of float
        ``(xmin, ymin, xmax, ymax)`` in metres.
    variables : list of str
    x_name, y_name : str, optional
        Names of the coordinate variables.

    Returns
    -------
    data : dict or None
    x, y : ndarray or None
        Coordinates of the subset.
    attrs : dict
    """
    dmr = get_dmr(session, url)
    xs = fetch_vars(session, url, [f"/{x_name}", f"/{y_name}"])
    x, y = xs[f"/{x_name}"][0], xs[f"/{y_name}"][0]
    ix = np.flatnonzero((x >= bbox_xy[0]) & (x <= bbox_xy[2]))
    iy = np.flatnonzero((y >= bbox_xy[1]) & (y <= bbox_xy[3]))
    attrs = {k.lstrip("/"): v["attrs"] for k, v in dmr["vars"].items()}
    if ix.size == 0 or iy.size == 0:
        return None, None, None, attrs
    sl = f"[{iy.min()}:1:{iy.max()}][{ix.min()}:1:{ix.max()}]"
    got = fetch_vars(session, url, [f"/{v}" for v in variables], {f"/{v}": sl for v in variables})
    data = {}
    for v in variables:
        arr, fill = got[f"/{v}"]
        if fill is not None and np.issubdtype(arr.dtype, np.floating):
            arr = np.where(arr == fill, np.nan, arr)
        data[v] = arr
    return data, x[ix.min(): ix.max() + 1], y[iy.min(): iy.max() + 1], attrs
