"""Diagnostic: DEM quality for per-pass cell filters on PIXC water fraction and predicted sigma (both sites)."""

import sys
import warnings
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from common import DATA, TABLES, site  # noqa: E402

from swot_coastal import intertidal, stats  # noqa: E402

rows = []
for name in sys.argv[1:] or ["arcachon", "brest"]:
    s = site(name)
    work = DATA / "work" / name
    z = np.load(work / "axis1_swot_arrays.npz")
    ref, dom = z["ref50"], z["dom50"]
    passes = pd.read_csv(TABLES / f"axis1_passes_{name}.csv")
    passes = passes[np.isfinite(passes["tide_ign69"]) & (passes["tide_ign69"] <= s["low_tide_max_ign69"])]
    H, W, S = [], [], []
    for r in passes.itertuples():
        q = np.load(work / "passes" / f"{r.granule}.npz", allow_pickle=True)
        if "sigma" not in q.files:
            continue
        em = intertidal.emerged_cells(q["h"], q["nmad"], q["count"], r.tide_ign69, k=2.0, floor=s["emerged_margin_m"])
        H.append(np.where(em, q["h"], np.nan).astype(np.float32))
        W.append(q["water"])
        S.append(q["sigma"])
    H, W, S = np.stack(H), np.stack(W), np.stack(S)
    n0 = None
    for wmin in (0.0, 0.5, 0.9):
        for smax in (np.inf, 0.3, 0.2, 0.15):
            h = np.where((W >= wmin) & (S <= smax), H, np.nan)
            with warnings.catch_warnings():
                warnings.simplefilter("ignore", RuntimeWarning)
                dem = np.nanmedian(h, axis=0)
            m = dom & np.isfinite(dem)
            n0 = n0 or m.sum()
            if wmin > 0:  # cell-level classification: median water fraction over the emerged passes
                with warnings.catch_warnings():
                    warnings.simplefilter("ignore", RuntimeWarning)
                    wf = np.nanmedian(np.where(np.isfinite(H), W, np.nan), axis=0)
                    dem = np.nanmedian(np.where(S <= smax, H, np.nan), axis=0)
                dem = np.where(wf >= wmin, dem, np.nan)
                m = dom & np.isfinite(dem)
            st = stats.error_stats(dem[m], ref[m])
            rows.append({"site": name, "water_frac_min": wmin, "sigma_max": smax, "coverage_rel": m.sum() / n0,
                         "coverage_domain": m.sum() / dom.sum(), "median": st["median"], "nmad": st["nmad"],
                         "rmse": st["rmse"], "frac_gt1": float(np.mean(np.abs(dem[m] - ref[m]) > 1))})
t = pd.DataFrame(rows)
t.to_csv(TABLES / "diagnostic_filters_axis1.csv", index=False)
print(t.round(3).to_string(index=False))
