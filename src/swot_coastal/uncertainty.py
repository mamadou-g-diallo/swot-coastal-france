"""Predicted versus observed SWOT height uncertainties.

SWOT products carry a random-error estimate per sample: for the PIXC, the height
uncertainty derived from the interferometric phase noise
(``|dheight_dphase| x phase_noise_std``, see ``pixc.height_uncertainty``); for the Raster,
``wse_uncert``. This module aggregates them to the cell statistics used by the chain and
tests their calibration against independent references (LiDAR, tide gauges):

* the normalised error ``z = (h - h_ref - bias) / sigma`` should have unit spread if the
  predicted ``sigma`` is calibrated (NMAD(z) ~ 1, 68 % of |z| < 1, 95 % of |z| < 2);
* a two-parameter model ``sigma_obs**2 = (a * sigma_pred)**2 + b**2`` separates a scale
  factor ``a`` on the predicted random error from an error floor ``b`` that the
  prediction ignores (geolocation, classification, sub-cell relief, reference errors).
"""

from __future__ import annotations

import numpy as np

from .stats import nmad

GAUSS_WITHIN = {1: 0.6827, 2: 0.9545, 3: 0.9973}


def sigma_of_median(var_mean, n):
    """Standard deviation of the median of independent samples.

    Parameters
    ----------
    var_mean : array_like
        Mean variance of the samples (m^2).
    n : array_like
        Number of samples.

    Returns
    -------
    ndarray
        ``sqrt(pi / 2 * var_mean / n)``; NaN where ``n`` is 0.

    Notes
    -----
    The median of Gaussian samples has an asymptotic efficiency of 2/pi with
    respect to the mean. PIXC pixels are spatially correlated, so this value is
    optimistic; see `fit_scale_floor`.
    """
    var_mean = np.asarray(var_mean, float)
    n = np.asarray(n, float)
    with np.errstate(invalid="ignore", divide="ignore"):
        out = np.sqrt(np.pi / 2 * var_mean / n)
    return np.where(n > 0, out, np.nan)


def zscore_stats(err, sigma, bias=0.0) -> dict:
    """Statistics of normalised errors.

    Parameters
    ----------
    err : array_like
        Errors.
    sigma : array_like
        Predicted standard deviations; non-positive values are ignored.
    bias : float, optional
        Removed from the errors before normalising.

    Returns
    -------
    dict
        ``n``, ``nmad_z``, ``std_z`` and the fractions within 1, 2 and 3 sigma
        with their Gaussian expectations.
    """
    err = np.asarray(err, float)
    sigma = np.asarray(sigma, float)
    ok = np.isfinite(err) & np.isfinite(sigma) & (sigma > 0)
    z = (err[ok] - bias) / sigma[ok]
    out = {"n": int(z.size), "nmad_z": float(nmad(z)) if z.size else np.nan,
           "std_z": float(np.std(z)) if z.size else np.nan}
    for k in (1, 2, 3):
        out[f"within_{k}sigma"] = float(np.mean(np.abs(z) < k)) if z.size else np.nan
        out[f"gauss_{k}sigma"] = GAUSS_WITHIN[k]
    return out


def calibration_table(err, sigma, edges, bias=0.0) -> list[dict]:
    """Observed spread of errors in classes of predicted sigma.

    Parameters
    ----------
    err, sigma : array_like
    edges : array_like
        Class edges of ``sigma``.
    bias : float, optional
        Removed from the errors.

    Returns
    -------
    list of dict
        Per class: bounds, ``n``, median and RMS of the predicted sigma,
        observed NMAD, RMSE and median.
    """
    err = np.asarray(err, float) - bias
    sigma = np.asarray(sigma, float)
    ok = np.isfinite(err) & np.isfinite(sigma)
    rows = []
    for lo, hi in zip(edges[:-1], edges[1:]):
        k = ok & (sigma >= lo) & (sigma < hi)
        e = err[k]
        rows.append({"sigma_lo": float(lo), "sigma_hi": float(hi), "n": int(k.sum()),
                     "sigma_pred_median": float(np.median(sigma[k])) if k.any() else np.nan,
                     "sigma_pred_rms": float(np.sqrt(np.mean(sigma[k] ** 2))) if k.any() else np.nan,
                     "obs_nmad": float(nmad(e)) if e.size else np.nan,
                     "obs_rmse": float(np.sqrt(np.mean(e**2))) if e.size else np.nan,
                     "obs_median": float(np.median(e)) if e.size else np.nan})
    return rows


def fit_scale_floor(sigma_pred, sigma_obs, weights=None) -> dict:
    """Fit ``sigma_obs**2 = (a * sigma_pred)**2 + b**2`` with ``a, b >= 0``.

    Parameters
    ----------
    sigma_pred, sigma_obs : array_like
        Predicted and observed spread, one value per class.
    weights : array_like, optional
        Class weights, e.g. the number of samples.

    Returns
    -------
    dict
        ``scale`` (a), ``floor`` (b) and ``n_classes``.
    """
    sp = np.asarray(sigma_pred, float)
    so = np.asarray(sigma_obs, float)
    w = np.ones_like(sp) if weights is None else np.asarray(weights, float)
    ok = np.isfinite(sp) & np.isfinite(so) & (w > 0)
    from scipy.optimize import nnls

    A = np.column_stack([sp[ok] ** 2, np.ones(ok.sum())]) * np.sqrt(w[ok])[:, None]
    y = so[ok] ** 2 * np.sqrt(w[ok])
    (a2, b2), _ = nnls(A, y)
    return {"scale": float(np.sqrt(a2)), "floor": float(np.sqrt(b2)), "n_classes": int(ok.sum())}


def weighted_median(values, weights, axis=0):
    """Weighted median along an axis.

    Parameters
    ----------
    values, weights : array_like
        Same shape; NaN values or weights are ignored.
    axis : int, optional

    Returns
    -------
    ndarray
        NaN where no valid value remains.
    """
    v = np.moveaxis(np.asarray(values, float), axis, -1)
    w = np.moveaxis(np.asarray(weights, float), axis, -1)
    w = np.where(np.isfinite(v) & np.isfinite(w), w, 0.0)
    v = np.where(w > 0, v, np.inf)
    order = np.argsort(v, axis=-1)
    vs = np.take_along_axis(v, order, -1)
    ws = np.take_along_axis(w, order, -1)
    cw = np.cumsum(ws, -1)
    tot = cw[..., -1:]
    idx = np.argmax(cw >= 0.5 * tot, axis=-1)[..., None]
    out = np.take_along_axis(vs, idx, -1)[..., 0]
    return np.where(tot[..., 0] > 0, out, np.nan)
