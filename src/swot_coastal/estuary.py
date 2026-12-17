"""Along-channel analysis of water-surface elevations in an estuary."""

from __future__ import annotations

import numpy as np
import pandas as pd

from .stats import linear_fit


def centerline(coords_lonlat, crs="EPSG:2154"):
    """Shapely LineString of the channel axis, projected to ``crs`` (metres)."""
    from pyproj import Transformer
    from shapely.geometry import LineString

    tr = Transformer.from_crs(4326, crs, always_xy=True)
    xy = [tr.transform(lon, lat) for lon, lat in coords_lonlat]
    return LineString(xy)


def along_channel(line, x, y):
    """Curvilinear abscissa ``s`` (m, from the line start) and distance ``n`` to the axis."""
    from shapely import distance, line_locate_point, points

    p = points(np.asarray(x), np.asarray(y))
    s = line_locate_point(line, p)
    n = distance(line, p)
    return np.asarray(s), np.asarray(n)


def profile(s, h, bin_km=2.0, min_count=5, s_max=None):
    """Binned along-channel profile: median, NMAD and count of ``h`` per ``bin_km``."""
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
    """Water-surface slope (cm/km) of a profile between ``s_min`` and ``s_max`` (km).

    ``robust=True`` uses the Theil-Sen estimator (median of pairwise slopes), insensitive to a
    few aberrant bins; the standard error is then derived from its 95 % confidence interval.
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
