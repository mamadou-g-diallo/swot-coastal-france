"""SWOT L2 HR Pixel Cloud (PIXC): variables, corrections and filtering.

Height conventions (PIXC product description, version D):

* ``height`` is the height above the WGS84 ellipsoid. Media corrections (dry and wet
  troposphere, ionosphere) and the KaRIn crossover calibration are *already applied*.
* ``solid_earth_tide``, ``load_tide_fes`` and ``pole_tide`` are reported but *not*
  applied. For comparisons with tide gauges and land DEMs (both attached to the crust),
  they are removed: ``h_corr = height - solid_earth_tide - load_tide_fes - pole_tide``.
* ``geoid`` (EGM2008, mean-tide system) is reported, not applied. For France we convert
  to NGF-IGN69 altitudes with the IGN RAF20 quasi-geoid grid instead (see ``datum``).
"""

from __future__ import annotations

import numpy as np
import pandas as pd

from . import quality

PIXC_VARIABLES = [
    "height", "classification", "geolocation_qual", "sig0", "water_frac", "phase_noise_std",
    "cross_track", "solid_earth_tide", "load_tide_fes", "pole_tide", "geoid",
    "illumination_time", "bright_land_flag", "dheight_dphase",
]
"""Variables kept by the subsetting step (latitude/longitude are always added)."""

CLASSES = {
    1: "land", 2: "land_near_water", 3: "water_near_land", 4: "open_water",
    5: "dark_water", 6: "low_coh_water_near_land", 7: "open_low_coh_water",
}
WATER_CLASSES = (3, 4, 6, 7)
"""Classes considered as water (dark water, class 5, is excluded: unreliable height)."""

SWOT_EPOCH = np.datetime64("2000-01-01T00:00:00")


def to_frame(data: dict) -> pd.DataFrame:
    """Turn the arrays of `opendap.subset_pixc` into a DataFrame.

    Parameters
    ----------
    data : dict
        Variable name to 1-D array.

    Returns
    -------
    DataFrame
        One row per point; a ``time`` column is added from ``illumination_time``
        (seconds since 2000-01-01).
    """
    df = pd.DataFrame({k: np.asarray(v) for k, v in data.items()})
    if "illumination_time" in df:
        t = df["illumination_time"].to_numpy()
        df["time"] = SWOT_EPOCH + (t * 1e6).astype("timedelta64[us]")
    return df


def corrected_height(df: pd.DataFrame) -> np.ndarray:
    """Ellipsoidal height referred to the crust.

    The solid-earth, load (FES) and pole tides are reported but not applied in
    the PIXC; they are removed so that heights are comparable with tide gauges
    and land DTMs.

    Parameters
    ----------
    df : DataFrame
        PIXC points with ``height`` and, when present, the tide columns.

    Returns
    -------
    ndarray
        ``height - solid_earth_tide - load_tide_fes - pole_tide`` (m).
    """
    h = df["height"].to_numpy(dtype=float)
    for c in ("solid_earth_tide", "load_tide_fes", "pole_tide"):
        if c in df:
            h = h - np.nan_to_num(df[c].to_numpy(dtype=float))
    return h


def height_uncertainty(df: pd.DataFrame) -> np.ndarray:
    """Random height uncertainty of each PIXC pixel.

    Parameters
    ----------
    df : DataFrame
        PIXC points with ``dheight_dphase`` (m/rad) and ``phase_noise_std`` (rad).

    Returns
    -------
    ndarray
        ``|dheight_dphase| * phase_noise_std`` (m, 1 sigma); NaN if either
        variable is missing.

    Notes
    -----
    Only the thermal and decorrelation noise is represented; layover,
    classification and systematic errors (roll, baseline, troposphere) are not.
    """
    if "dheight_dphase" not in df or "phase_noise_std" not in df:
        return np.full(len(df), np.nan)
    return np.abs(df["dheight_dphase"].to_numpy(dtype=float)) * df["phase_noise_std"].to_numpy(dtype=float)


def quality_mask(df: pd.DataFrame, attrs: dict | None = None, *, classes=None,
                 min_cross_track=10_000.0, max_cross_track=60_000.0,
                 max_phase_noise=None, reject_bright_land=False, min_sig0=None) -> np.ndarray:
    """Combined quality filter for PIXC points.

    Parameters
    ----------
    df : DataFrame
        PIXC points.
    attrs : dict, optional
        Variable attributes of the granule, used to decode ``geolocation_qual``
        by bit name; a default table is used otherwise.
    classes : sequence of int, optional
        Classes kept (default: all but dark water, class 5).
    min_cross_track, max_cross_track : float, optional
        Window on ``|cross_track|`` in metres (default 10-60 km).
    max_phase_noise, min_sig0 : float, optional
        Optional thresholds.
    reject_bright_land : bool, optional
        Drop points flagged by ``bright_land_flag``.

    Returns
    -------
    ndarray of bool
        True for the points kept.
    """
    attrs = attrs or {}
    m = np.isfinite(df["height"].to_numpy(dtype=float))
    if "geolocation_qual" in df:
        tab = quality.flag_table(attrs.get("geolocation_qual"), quality.GEOLOCATION_QUAL)
        m &= quality.good(df["geolocation_qual"].to_numpy(), tab)
    classes = classes if classes is not None else (1, 2, 3, 4, 6, 7)
    if "classification" in df:
        m &= np.isin(df["classification"].to_numpy(), classes)
    if "cross_track" in df:
        ct = np.abs(df["cross_track"].to_numpy(dtype=float))
        m &= (ct >= min_cross_track) & (ct <= max_cross_track)
    if max_phase_noise is not None and "phase_noise_std" in df:
        m &= df["phase_noise_std"].to_numpy(dtype=float) <= max_phase_noise
    if min_sig0 is not None and "sig0" in df:
        m &= df["sig0"].to_numpy(dtype=float) >= min_sig0
    if reject_bright_land and "bright_land_flag" in df:
        m &= df["bright_land_flag"].to_numpy() == 0
    return m


def acquisition_time(df: pd.DataFrame) -> np.datetime64:
    """Median illumination time of the points of one pass.

    Parameters
    ----------
    df : DataFrame
        Output of `to_frame`.

    Returns
    -------
    numpy.datetime64
        NaT if the frame is empty.
    """
    t = df["time"].to_numpy()
    return t[len(t) // 2] if len(t) else np.datetime64("NaT")
