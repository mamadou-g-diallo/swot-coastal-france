"""Step 3 - Tide-gauge series (SHOM REFMAR, 1-min) for each site, cached month by month.

Usage: python scripts/03_fetch_tides.py [arcachon gironde]
Writes <DATA>/tide/<station>.parquet (time, h_ign69) and results/tables/tide_gauges.csv
"""

import sys

import pandas as pd
from common import DATA, TABLES, site

from swot_coastal import tide
from swot_coastal.progress import Progress

START, END = "2023-07-01", "2026-12-15"
rows = []
sites = sys.argv[1:] or ["arcachon", "gironde"]
for name in sites:
    s = site(name)
    ids = [s["tide_gauge"]] if "tide_gauge" in s else s["tide_gauges"]
    for sid in ids:
        cache = DATA / "tide" / "refmar"
        info = tide.station_info(sid, cache)
        try:
            tide.zh_to_ign69_offset(info)
        except (ValueError, KeyError):
            print(f"{info['name']}: pas de rattachement ZH/IGN69 publié, station écartée", flush=True)
            continue
        ser = tide.load_series(sid, START, END, cache, progress=Progress(42, f"REFMAR {info['name']}"))
        out = DATA / "tide" / f"{sid}.parquet"
        ser.to_parquet(out, index=False)
        rows.append({"site": name, "station": sid, "name": info["name"], "lon": info["longitude"],
                     "lat": info["latitude"], "zh_ign69": tide.zh_to_ign69_offset(info),
                     "n_obs": len(ser), "first": ser["time"].min() if len(ser) else None,
                     "last": ser["time"].max() if len(ser) else None,
                     "h_min": ser["h_ign69"].min() if len(ser) else None,
                     "h_max": ser["h_ign69"].max() if len(ser) else None})
        print(rows[-1], flush=True)
old = pd.read_csv(TABLES / "tide_gauges.csv") if (TABLES / "tide_gauges.csv").exists() else pd.DataFrame()
if len(old):  # keep the gauges of the sites not processed in this run
    old = old[~old["site"].isin(sites)]
pd.concat([old, pd.DataFrame(rows)], ignore_index=True).to_csv(TABLES / "tide_gauges.csv", index=False)
