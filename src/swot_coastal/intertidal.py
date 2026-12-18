"""Intertidal topography from SWOT and Sentinel-2.

Three complementary estimators are implemented:

1. **Direct interferometric heights** (after Salameh et al., 2024): at low tide the
   exposed tidal flats are bright, coherent Ka-band targets whose KaRIn height *is* the
   ground elevation. For each pass the PIXC heights are binned; a cell is declared
   *emerged* when its height exceeds the water level by a noise-aware margin. The
   final elevation is the median over the passes where the cell was emerged.

2. **Waterline / wet-dry threshold** (classical waterline method, applied to a stack of
   water masks of known water level): for each pixel, the elevation is the level that
   best separates the observations where it was wet from those where it was dry.

3. **Inundation frequency calibrated by SWOT** (in the spirit of Sun et al., 2025):
   the Sentinel-2 inundation frequency is monotonic with elevation; the mapping
   frequency → elevation is learned by isotonic regression against SWOT direct heights,
   giving a 10-m DEM that needs no tide gauge.
"""

from __future__ import annotations

import numpy as np


def emerged_cells(cell_height, cell_nmad, cell_count, water_level, k=2.0, floor=0.15):
    """Boolean mask of cells whose median height is significantly above the water level.

    The margin is ``max(floor, k * nmad / sqrt(count))`` (standard error of the median
    approximated with NMAD), plus ``floor`` to absorb the water-level uncertainty.
    """
    se = np.asarray(cell_nmad, float) / np.sqrt(np.maximum(np.asarray(cell_count), 1))
    margin = np.maximum(floor, k * se)
    return np.asarray(cell_height, float) > (water_level + margin)


def submerged_cells(cell_height, water_level, tol=0.25):
    """Cells whose height is consistent with the water surface (|h − level| ≤ tol)."""
    return np.abs(np.asarray(cell_height, float) - water_level) <= tol


def combine_passes(heights, emerged, min_passes=1):
    """Median over passes of the heights where the cell was emerged.

    ``heights``/``emerged``: arrays of shape (n_pass, ny, nx). Returns
    ``(dem, n_used)``; cells with fewer than ``min_passes`` emerged passes are NaN.
    """
    hh = np.asarray(heights)
    hh = hh if np.issubdtype(hh.dtype, np.floating) else hh.astype(float)  # keep float32 stacks light
    h = np.where(np.asarray(emerged, bool), hh, np.nan)
    n = np.isfinite(h).sum(axis=0)
    with np.errstate(all="ignore"):
        import warnings

        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            dem = np.nanmedian(h, axis=0)
    dem[n < min_passes] = np.nan
    return dem, n


def waterline_threshold(wet, levels):
    """Per-pixel elevation separating wet from dry observations.

    Parameters
    ----------
    wet : array (n_obs, ...) of float/bool, 1 = water, 0 = dry, NaN = no data.
    levels : array (n_obs,) of water levels at observation time.

    Returns
    -------
    dict with ``z`` (elevation estimate), ``errors`` (misclassified observations at
    the optimum), ``n`` (valid observations), ``status`` (0 = bracketed, 1 = always
    wet → below the lowest level, 2 = always dry → above the highest level).

    For a pixel at elevation z an observation is expected wet when level > z. The
    optimum minimises ``#(wet & level < z) + #(dry & level > z)``; z is set halfway
    between the two consecutive sorted levels that bound the optimal split.
    """
    wet = np.asarray(wet, dtype=float)
    levels = np.asarray(levels, dtype=float)
    order = np.argsort(levels)
    L = levels[order]
    W = wet[order]
    shape = W.shape[1:]
    W = W.reshape(W.shape[0], -1)
    valid = np.isfinite(W)
    is_wet = (W == 1) & valid
    is_dry = (W == 0) & valid
    # split k: observations [0, k) are predicted dry (level below z), [k, n) wet.
    wet_below = np.vstack([np.zeros((1, W.shape[1])), np.cumsum(is_wet, axis=0)])  # errors among first k
    dry_total = is_dry.sum(axis=0)
    dry_below = np.vstack([np.zeros((1, W.shape[1])), np.cumsum(is_dry, axis=0)])
    errors = wet_below + (dry_total - dry_below)  # (n+1, npix)
    n_obs = L.size
    # tie-break: among equal errors, choose the middle of the optimal plateau
    best = errors.min(axis=0)
    k_lo = np.argmax(errors == best, axis=0)
    k_hi = n_obs - np.argmax((errors == best)[::-1], axis=0)
    k = (k_lo + k_hi) // 2
    Lp = np.concatenate([[L[0] - 0.5], L, [L[-1] + 0.5]])
    # split between L[k-1] and L[k] (with padded edges)
    z = 0.5 * (Lp[k] + Lp[k + 1])
    nvalid = valid.sum(axis=0)
    status = np.zeros(W.shape[1], dtype=np.int8)
    always_wet = (is_wet.sum(axis=0) == nvalid) & (nvalid > 0)
    always_dry = (is_dry.sum(axis=0) == nvalid) & (nvalid > 0)
    status[always_wet] = 1
    status[always_dry] = 2
    z = np.where(nvalid > 0, z, np.nan)
    z = np.where(always_wet | always_dry, np.nan, z)
    return {"z": z.reshape(shape), "errors": best.reshape(shape).astype(int),
            "n": nvalid.reshape(shape), "status": status.reshape(shape)}


def inundation_frequency(wet):
    """Fraction of valid observations where the pixel is water."""
    wet = np.asarray(wet, float)
    n = np.isfinite(wet).sum(axis=0)
    with np.errstate(invalid="ignore", divide="ignore"):
        f = np.nansum(wet, axis=0) / n
    f[n == 0] = np.nan
    return f, n


def calibrate_frequency(freq, z_ref, freq_all=None, min_samples=50):
    """Isotonic (decreasing) mapping inundation frequency → elevation.

    ``freq``/``z_ref`` are co-located training samples (e.g. S2 frequency vs SWOT
    direct heights). Returns ``(model, z_all)`` where ``z_all`` applies the model to
    ``freq_all`` (if given).
    """
    from sklearn.isotonic import IsotonicRegression

    f = np.asarray(freq, float).ravel()
    z = np.asarray(z_ref, float).ravel()
    ok = np.isfinite(f) & np.isfinite(z)
    if ok.sum() < min_samples:
        raise ValueError(f"not enough calibration samples ({ok.sum()})")
    model = IsotonicRegression(increasing=False, out_of_bounds="clip")
    model.fit(f[ok], z[ok])
    z_all = None
    if freq_all is not None:
        fa = np.asarray(freq_all, float)
        z_all = np.full(fa.shape, np.nan)
        m = np.isfinite(fa)
        z_all[m] = model.predict(fa[m])
    return model, z_all
