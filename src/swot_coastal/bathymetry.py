"""Satellite-derived bathymetry (SDB) from Sentinel-2, calibrated with SWOT intertidal heights.

The empirical log-ratio model of Stumpf et al. (2003) relates depth to the ratio of the
logarithms of the blue and green reflectances::

    pSDB = ln(n R_blue) / ln(n R_green),     depth = m1 * pSDB - m0     (n = 1000)

In turbid, shallow water the blue band saturates first; Caballero & Stumpf (2020) proposed the
green/red ratio ``pSDBred = ln(n R_green) / ln(n R_red)`` for the 0-5 m range (variable turbidity).
Both ratios are computed; the one used for a scene is the one best correlated with the SWOT
calibration depths (no reference survey is used for this choice).

The two coefficients are usually fitted on surveyed depths. Here they are fitted on
*SWOT-derived* depths: on a Sentinel-2 scene acquired near high tide, the intertidal
flats are submerged and their depth is ``tide_level - z_SWOT`` (SWOT intertidal DEM).
The calibrated model is then applied below the lowest SWOT elevations, i.e. to the
subtidal zone that SWOT cannot see, and validated there against Litto3D. This makes a
complete land-sea elevation model from two satellites and a water level only.
"""

from __future__ import annotations

import numpy as np

N_STUMPF = 1000.0


def psdb(blue, green, n=N_STUMPF):
    """Stumpf log-ratio pseudo-depth.

    Parameters
    ----------
    blue, green : array_like
        Reflectances of the two bands (dimensionless). Any pair of bands can be
        passed, e.g. green and red for the Caballero & Stumpf (2020) index.
    n : float, optional
        Scaling constant keeping both logarithms positive (default 1000).

    Returns
    -------
    ndarray
        ``ln(n * blue) / ln(n * green)``; NaN where a reflectance is not positive
        or ``n * reflectance <= 1``.
    """
    b = np.asarray(blue, float)
    g = np.asarray(green, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.log(n * b) / np.log(n * g)
    out[~((b > 0) & (g > 0) & (n * b > 1) & (n * g > 1))] = np.nan
    return out


def water_pixels(green, nir, red=None, max_nir=0.03, max_red=None):
    """Mask of optically usable water pixels.

    Parameters
    ----------
    green, nir : array_like
        Green and near-infrared reflectances.
    red : array_like, optional
        Red reflectance, used only with ``max_red``.
    max_nir : float, optional
        Upper NIR reflectance (default 0.03): removes glint, emerged sand and foam.
    max_red : float, optional
        Upper red reflectance, to discard turbid water (suspended matter).

    Returns
    -------
    ndarray of bool
        True where NDWI > 0 and the reflectance thresholds are met.
    """
    g = np.asarray(green, float)
    n = np.asarray(nir, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        ndwi = (g - n) / (g + n)
    m = (ndwi > 0) & (n < max_nir)
    if max_red is not None and red is not None:
        m &= np.asarray(red, float) < max_red
    return m


def fit_linear(x, depth, robust=True) -> dict:
    """Fit ``depth = m1 * x - m0``.

    Parameters
    ----------
    x : array_like
        Pseudo-depth index (see `psdb`).
    depth : array_like
        Calibration depths in metres (positive downwards).
    robust : bool, optional
        Theil-Sen estimator on at most 3000 random samples (default) instead of
        ordinary least squares.

    Returns
    -------
    dict
        ``m1``, ``m0``, number of samples ``n`` and Pearson ``r``; NaN
        coefficients when fewer than 20 valid samples are available.
    """
    x = np.asarray(x, float)
    d = np.asarray(depth, float)
    ok = np.isfinite(x) & np.isfinite(d)
    x, d = x[ok], d[ok]
    if x.size < 20:
        return {"m1": np.nan, "m0": np.nan, "n": int(x.size), "r": np.nan}
    if robust:
        from scipy.stats import theilslopes

        rng = np.random.default_rng(0)
        k = rng.choice(x.size, min(x.size, 3000), replace=False)  # Theil-Sen is O(n^2)
        slope, intercept, _, _ = theilslopes(d[k], x[k])
    else:
        slope, intercept = np.polyfit(x, d, 1)
    r = float(np.corrcoef(x, d)[0, 1])
    return {"m1": float(slope), "m0": float(-intercept), "n": int(x.size), "r": r}


def apply_linear(x, model):
    """Depth predicted by a model of `fit_linear`.

    Parameters
    ----------
    x : array_like
        Pseudo-depth index.
    model : dict
        Output of `fit_linear`.

    Returns
    -------
    ndarray
        ``model["m1"] * x - model["m0"]`` (m).
    """
    return model["m1"] * np.asarray(x, float) - model["m0"]
