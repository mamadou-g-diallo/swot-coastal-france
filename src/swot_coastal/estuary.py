"""Along-channel analysis of water-surface elevations in an estuary."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .stats import linear_fit


def centerline(coords_lonlat, crs="EPSG:2154"):
    """Channel axis as a projected line.

    Parameters
    ----------
    coords_lonlat : sequence of (lon, lat)
        Vertices from the mouth upstream.
    crs : str, optional
        Target projected CRS (default Lambert-93).

    Returns
    -------
    shapely.LineString
        Axis in metres.
    """
    from pyproj import Transformer
    from shapely.geometry import LineString

    tr = Transformer.from_crs(4326, crs, always_xy=True)
    xy = [tr.transform(lon, lat) for lon, lat in coords_lonlat]
    return LineString(xy)


def along_channel(line, x, y):
    """Curvilinear abscissa and distance to the axis.

    Parameters
    ----------
    line : shapely.LineString
        Channel axis (see `centerline`).
    x, y : array_like
        Projected coordinates of the points (m).

    Returns
    -------
    s, n : ndarray
        Distance along the axis from its start, and distance to the axis (m).
    """
    from shapely import distance, line_locate_point, points

    p = points(np.asarray(x), np.asarray(y))
    s = line_locate_point(line, p)
    n = distance(line, p)
    return np.asarray(s), np.asarray(n)


def profile(s, h, bin_km=2.0, min_count=5, s_max=None):
    """Binned along-channel profile.

    Parameters
    ----------
    s : array_like
        Abscissa along the channel (m).
    h : array_like
        Water-surface elevations (m).
    bin_km : float, optional
        Bin length (default 2 km).
    min_count : int, optional
        Minimum number of pixels per bin (default 5).
    s_max : float, optional
        Upstream limit (km).

    Returns
    -------
    DataFrame
        Columns ``s_km``, ``h_median``, ``h_nmad``, ``n``.
    """
    s = np.asarray(s, float) / 1000.0
    h = np.asarray(h, float)
    ok = np.isfinite(s) & np.isfinite(h)
    s, h = s[ok], h[ok]
    top = s_max if s_max is not None else (s.max() if s.size else 0)
    edges = np.arange(0, top + bin_km, bin_km)
    idx = np.digitize(s, edges) - 1
    df = pd.DataFrame({"b": idx, "h": h})
    g = df.groupby("b")["h"]
    med = g.median()
    nmad = g.apply(lambda v: 1.4826 * np.median(np.abs(v - np.median(v))))
    cnt = g.size()
    out = pd.DataFrame({"s_km": edges[med.index] + bin_km / 2, "h_median": med.to_numpy(),
                        "h_nmad": nmad.to_numpy(), "n": cnt.to_numpy()})
    return out[out["n"] >= min_count].reset_index(drop=True)


def slope(profile_df, s_min=None, s_max=None, robust=False, column="h_median") -> dict:
    """Water-surface slope of a profile.

    Parameters
    ----------
    profile_df : DataFrame
        Output of `profile`.
    s_min, s_max : float, optional
        Reach limits (km).
    robust : bool, optional
        Theil-Sen estimator (median of pairwise slopes) instead of least squares;
        its standard error is derived from the 95 % interval.
    column : str, optional
        Elevation column (default ``"h_median"``).

    Returns
    -------
    dict
        ``slope_cm_per_km``, ``slope_se_cm_per_km``, ``r2`` and ``n_bins``.
    """
    p = profile_df.dropna(subset=[column])
    if s_min is not None:
        p = p[p["s_km"] >= s_min]
    if s_max is not None:
        p = p[p["s_km"] <= s_max]
    f = linear_fit(p["s_km"], p[column])
    out = {"slope_cm_per_km": f["slope"] * 100, "slope_se_cm_per_km": f["slope_se"] * 100,
           "r2": f["r2"], "n_bins": f["n"]}
    if robust and len(p) >= 3:
        from scipy.stats import theilslopes

        ts = theilslopes(p[column].to_numpy(), p["s_km"].to_numpy())
        out["slope_cm_per_km"] = ts[0] * 100
        out["slope_se_cm_per_km"] = (ts[3] - ts[2]) / 3.92 * 100
    return out
