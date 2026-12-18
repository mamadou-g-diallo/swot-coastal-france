"""Tide-gauge water levels from the SHOM REFMAR data service.

Observations are fetched month by month from ``services.data.shom.fr`` and cached
as CSV files, so interrupted runs resume where they stopped. Values are given by
REFMAR above the local chart datum (zéro hydrographique, ZH); the station metadata
gives the ZH altitude in NGF-IGN69 (``verticalRef.zh_ref``), so::

    H_IGN69 = H_ZH + zh_ref

Source 1 is the real-time high-frequency (1-min) series, available for recent
years; validated series (sources 3/4) are used when present.
"""

from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

API = "https://services.data.shom.fr/maregraphie"


def station_info(station_id: int, cache_dir: str | Path) -> dict:
    """Metadata of a REFMAR station, cached as JSON.

    Parameters
    ----------
    station_id : int
        SHOM station identifier.
    cache_dir : str or Path

    Returns
    -------
    dict
        Including ``verticalRef`` (chart-datum connection) when published.
    """
    cache = Path(cache_dir) / f"complete_{station_id}.json"
    if not cache.exists():
        import requests

        r = requests.get(f"{API}/service/completetidegauge/{station_id}", timeout=60)
        r.raise_for_status()
        cache.parent.mkdir(parents=True, exist_ok=True)
        cache.write_text(r.text)
    return json.loads(cache.read_text())


def zh_to_ign69_offset(info: dict) -> float:
    """Altitude of the chart datum (zéro hydrographique) in NGF-IGN69.

    Parameters
    ----------
    info : dict
        Output of `station_info`.

    Returns
    -------
    float
        Value to add to chart-datum heights.

    Raises
    ------
    ValueError
        If the station has no IGN69 connection.
    """
    ref = info.get("verticalRef") or {}
    if ref.get("nom_ref") != "IGN69":
        raise ValueError(f"station {info.get('name')}: no IGN69 reference")
    return float(ref["zh_ref"])


def _month_starts(start, end):
    s = pd.Timestamp(start).to_period("M").to_timestamp()
    e = pd.Timestamp(end)
    out = []
    while s <= e:
        out.append(s)
        s = s + pd.offsets.MonthBegin(1)
    return out


def fetch_month(station_id: int, month_start, cache_dir, sources=(1,)) -> pd.DataFrame:
    """Observations of one calendar month, cached as CSV.

    Parameters
    ----------
    station_id : int
    month_start : str or Timestamp
    cache_dir : str or Path
    sources : sequence of int, optional
        REFMAR sources (default 1, real-time 1-min data).

    Returns
    -------
    DataFrame
        Columns ``time`` (UTC), ``h_zh``, ``source``.
    """
    import requests

    m0 = pd.Timestamp(month_start)
    cache = Path(cache_dir) / str(station_id) / f"{m0:%Y-%m}.csv"
    if cache.exists():
        return pd.read_csv(cache, parse_dates=["time"])
    m1 = m0 + pd.offsets.MonthBegin(1)
    frames = []
    for src in sources:
        url = (f"{API}/observation/json/{station_id}?sources={src}"
               f"&dtStart={m0:%Y-%m-%dT%H:%M:%SZ}&dtEnd={m1:%Y-%m-%dT%H:%M:%SZ}")
        for attempt in range(4):
            try:
                r = requests.get(url, timeout=120)
                r.raise_for_status()
                rows = r.json().get("data", [])
                break
            except Exception:
                if attempt == 3:
                    raise
        if rows:
            d = pd.DataFrame(rows)
            frames.append(pd.DataFrame({
                "time": pd.to_datetime(d["timestamp"], format="%Y/%m/%d %H:%M:%S"),
                "h_zh": d["value"].astype(float),
                "source": src,
            }))
    df = (pd.concat(frames) if frames else pd.DataFrame(columns=["time", "h_zh", "source"]))
    now = pd.Timestamp.utcnow().tz_localize(None)
    if m1 < now - pd.Timedelta(days=2):  # only cache complete months
        cache.parent.mkdir(parents=True, exist_ok=True)
        df.to_csv(cache, index=False)
    return df


def flatline_mask(values, min_run=20) -> np.ndarray:
    """Samples inside runs of identical consecutive values (frozen sensor).

    Parameters
    ----------
    values : array_like
    min_run : int, optional
        Minimum run length (default 20, i.e. 20 min at 1-min sampling).

    Returns
    -------
    ndarray of bool
    """
    v = np.asarray(values)
    if v.size == 0:
        return np.zeros(0, bool)
    change = np.r_[True, v[1:] != v[:-1]]
    run_id = np.cumsum(change)
    counts = np.bincount(run_id)
    return counts[run_id] >= min_run


def clean(df: pd.DataFrame, spike=0.3, window=11, flat_run=20, burst=1.0, range_pad=1.0) -> pd.DataFrame:
    """Remove the defects of a tide-gauge series.

    Parameters
    ----------
    df : DataFrame
        Columns ``time`` and ``h_zh`` (chart datum).
    spike : float, optional
        Maximum departure from a rolling median of ``window`` samples (m).
    window : int, optional
        Rolling window in samples (default 11).
    flat_run : int, optional
        Run length of a frozen plateau (default 20).
    burst : float, optional
        Maximum departure from a 61-min rolling median (m).
    range_pad : float, optional
        Margin around the 0.1-99.9 % quantiles of the series (m).

    Returns
    -------
    DataFrame
        Sorted, without duplicated stamps, plateaus, spikes, bursts and
        isolated samples.
    """
    if df.empty:
        return df
    df = df.sort_values(["time", "source"]).drop_duplicates("time", keep="first")
    df = df[np.isfinite(df["h_zh"])]
    df = df[~flatline_mask(df["h_zh"].to_numpy(), flat_run)]
    # climatological plausibility: within 1 m of the 0.1 / 99.9 % quantiles of the series
    if len(df) > 1000:
        q0, q1 = np.quantile(df["h_zh"], [0.001, 0.999])
        df = df[(df["h_zh"] >= q0 - range_pad) & (df["h_zh"] <= q1 + range_pad)]
    # time-based windows (samples on both sides of a data gap are not compared), adapted to the
    # sampling step (1 min for most REFMAR gauges, 5-10 min for some Vigicrues gauges)
    step = float(np.nanmedian(np.diff(df["time"].to_numpy()).astype("timedelta64[s]").astype(float))) / 60
    w_short = max(window, 5 * step)
    ser = df.set_index("time")["h_zh"]
    med = ser.rolling(f"{w_short:.0f}min", center=True, min_periods=3).median().to_numpy()
    # isolated samples (fewer than 3 values in the window) cannot be checked and are dropped
    keep = np.isfinite(med) & (np.abs(df["h_zh"].to_numpy() - med) <= spike)
    df = df[keep]
    # bursts of bad values lasting several minutes: compare with a 61-min median (a tide curve
    # departs from its centred hourly median by a few decimetres at most, at high/low water)
    med_long = df.set_index("time")["h_zh"].rolling("61min", center=True, min_periods=3).median().to_numpy()
    keep = np.isnan(med_long) | (np.abs(df["h_zh"].to_numpy() - med_long) <= burst)
    return df[keep].reset_index(drop=True)


def load_series(station_id: int, start, end, cache_dir, sources=(1,), progress=None) -> pd.DataFrame:
    """Cleaned series of a station in NGF-IGN69.

    Parameters
    ----------
    station_id : int
    start, end : str or Timestamp
    cache_dir : str or Path
    sources : sequence of int, optional
    progress : callable, optional
        Called as ``progress(i, n)`` after each month.

    Returns
    -------
    DataFrame
        Columns ``time`` and ``h_ign69``.
    """
    info = station_info(station_id, cache_dir)
    off = zh_to_ign69_offset(info)
    months = _month_starts(start, end)
    parts = []
    for i, m in enumerate(months):
        parts.append(fetch_month(station_id, m, cache_dir, sources))
        if progress:
            progress(i + 1, len(months))
    df = clean(pd.concat(parts, ignore_index=True)) if parts else pd.DataFrame()
    if df.empty:
        return pd.DataFrame(columns=["time", "h_ign69"])
    df["h_ign69"] = df["h_zh"] + off
    return df[["time", "h_ign69"]]


def level_at(series: pd.DataFrame, times, max_gap="15min") -> np.ndarray:
    """Water level interpolated at given times.

    Parameters
    ----------
    series : DataFrame
        Columns ``time`` and ``h_ign69``.
    times : array_like of datetime
    max_gap : str, optional
        Largest gap bridged by the linear interpolation (default 15 min).

    Returns
    -------
    ndarray
        NaN across larger gaps and outside the series.
    """
    t = pd.to_datetime(series["time"]).to_numpy().astype("datetime64[ns]").astype(np.int64)
    h = series["h_ign69"].to_numpy(dtype=float)
    q = pd.to_datetime(np.atleast_1d(times)).to_numpy().astype("datetime64[ns]").astype(np.int64)
    if t.size < 2:
        return np.full(q.shape, np.nan)
    out = np.interp(q, t, h, left=np.nan, right=np.nan)
    j = np.clip(np.searchsorted(t, q), 1, t.size - 1)
    gap = (t[j] - t[j - 1]) > pd.Timedelta(max_gap).value
    out[gap] = np.nan
    return out


def tide_phase(series: pd.DataFrame, time, window="7h") -> dict:
    """Tidal state at a given time.

    Parameters
    ----------
    series : DataFrame
    time : datetime
    window : str, optional
        Half-width of the window searched for low and high water (default 7 h).

    Returns
    -------
    dict
        ``rising`` (bool), ``lw`` and ``hw`` (local low and high water, m) and
        ``fraction`` (position of the level between them, 0 to 1).
    """
    t0 = pd.Timestamp(time)
    w = series[(series["time"] >= t0 - pd.Timedelta(window)) & (series["time"] <= t0 + pd.Timedelta(window))]
    if len(w) < 10:
        return {"rising": np.nan, "lw": np.nan, "hw": np.nan, "fraction": np.nan}
    h = w["h_ign69"].to_numpy()
    lw, hw = float(np.nanmin(h)), float(np.nanmax(h))
    now = level_at(series, [t0])[0]
    later = level_at(series, [t0 + pd.Timedelta("10min")])[0]
    return {"rising": bool(later > now), "lw": lw, "hw": hw,
            "fraction": float((now - lw) / (hw - lw)) if hw > lw else np.nan}
