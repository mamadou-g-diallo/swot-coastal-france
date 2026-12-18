"""Validation statistics (estimate minus reference)."""

from __future__ import annotations

import numpy as np


def nmad(d) -> float:
    """Normalised median absolute deviation of the finite values.

    Parameters
    ----------
    d : array_like

    Returns
    -------
    float
        ``1.4826 * median(|d - median(d)|)``; NaN if empty.
    """
    d = np.asarray(d, float)
    d = d[np.isfinite(d)]
    if d.size == 0:
        return float("nan")
    return float(1.4826 * np.median(np.abs(d - np.median(d))))


def error_stats(estimate, reference) -> dict:
    """Validation statistics of ``estimate - reference``.

    Parameters
    ----------
    estimate, reference : array_like
        Same shape; pairs with a non-finite member are ignored.

    Returns
    -------
    dict
        ``n``, ``bias`` (mean), ``median``, ``std``, ``rmse``, ``nmad``, ``mae``,
        ``p95_abs`` and Pearson ``r`` between estimate and reference.

    Notes
    -----
    The NMAD is the robust spread used for DEM validation (Höhle & Höhle, 2009);
    it equals the standard deviation for Gaussian errors.
    """
    e = np.asarray(estimate, dtype=float).ravel()
    r = np.asarray(reference, dtype=float).ravel()
    ok = np.isfinite(e) & np.isfinite(r)
    d = e[ok] - r[ok]
    n = int(d.size)
    if n == 0:
        return {k: np.nan for k in ("bias", "median", "std", "rmse", "nmad", "mae", "p95_abs", "r")} | {"n": 0}
    med = float(np.median(d))
    r_corr = float(np.corrcoef(e[ok], r[ok])[0, 1]) if n > 2 and np.std(r[ok]) > 0 and np.std(e[ok]) > 0 else np.nan
    return {
        "n": n,
        "bias": float(d.mean()),
        "median": med,
        "std": float(d.std(ddof=1)) if n > 1 else np.nan,
        "rmse": float(np.sqrt(np.mean(d**2))),
        "nmad": float(1.4826 * np.median(np.abs(d - med))),
        "mae": float(np.mean(np.abs(d))),
        "p95_abs": float(np.percentile(np.abs(d), 95)),
        "r": r_corr,
    }


def binned_stats(x, d, edges) -> list[dict]:
    """Median and NMAD of differences in classes of a variable.

    Parameters
    ----------
    x : array_like
        Classification variable (e.g. reference elevation).
    d : array_like
        Differences.
    edges : array_like
        Class edges.

    Returns
    -------
    list of dict
        One dict per class: ``lo``, ``hi``, ``n``, ``median``, ``nmad``.
    """
    x = np.asarray(x, float)
    d = np.asarray(d, float)
    out = []
    for a, b in zip(edges[:-1], edges[1:]):
        m = (x >= a) & (x < b) & np.isfinite(d)
        v = d[m]
        med = float(np.median(v)) if v.size else np.nan
        out.append({"lo": float(a), "hi": float(b), "n": int(v.size), "median": med,
                    "nmad": float(1.4826 * np.median(np.abs(v - med))) if v.size else np.nan})
    return out


def linear_fit(x, y) -> dict:
    """Ordinary least-squares fit ``y = a x + b``.

    Parameters
    ----------
    x, y : array_like

    Returns
    -------
    dict
        ``slope``, ``intercept``, ``slope_se``, ``r2`` and ``n``.
    """
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    ok = np.isfinite(x) & np.isfinite(y)
    x, y = x[ok], y[ok]
    n = x.size
    if n < 3:
        return {"slope": np.nan, "intercept": np.nan, "slope_se": np.nan, "r2": np.nan, "n": n}
    A = np.column_stack([x, np.ones(n)])
    coef, res, *_ = np.linalg.lstsq(A, y, rcond=None)
    yhat = A @ coef
    ss_res = float(np.sum((y - yhat) ** 2))
    ss_tot = float(np.sum((y - y.mean()) ** 2))
    s2 = ss_res / (n - 2)
    cov = s2 * np.linalg.inv(A.T @ A)
    return {"slope": float(coef[0]), "intercept": float(coef[1]), "slope_se": float(np.sqrt(cov[0, 0])),
            "r2": 1 - ss_res / ss_tot if ss_tot > 0 else np.nan, "n": int(n)}
