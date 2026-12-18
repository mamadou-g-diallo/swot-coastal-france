"""Step 35 - Key numbers and LaTeX tables of the extensions (Brest, uncertainties, Litto3D, time series, SDB,
production), read from the result tables.

Writes poster/valeurs_ext.tex (French decimal comma), report/values_ext_en.tex (English decimal point),
report/table_{sites,uncert,litto,temporal,sdb,prod}_{fr,en}.tex and results/tables/key_numbers_extensions.json.

Usage: python scripts/35_values_extensions.py
"""

import json

import numpy as np
import pandas as pd
from common import ROOT, TABLES


def J(name):
    p = TABLES / name
    return json.loads(p.read_text()) if p.exists() else None


def C(name):
    p = TABLES / name
    return pd.read_csv(p) if p.exists() else None


v = {}
# ---------------------------------------------------------------- Brest site
sb = J("axis1_swot_summary_brest.json")
sa = J("axis1_swot_summary_arcachon.json")
if sb:
    d = sb["validation"]["swot_direct_min1pass"]
    v.update({"BRmed": d["median"], "BRnmad": d["nmad"], "BRrmse": d["rmse"], "BRr": d["r"],
              "BRcov": 100 * d["coverage_of_domain"], "BRn": d["n"], "BRnpass": sb["n_passes"],
              "BRnlow": sb["n_passes_used"], "BRgtOne": 100 * sb["outliers"]["frac_abs_gt_1"]})
    rel = C("axis1_swot_error_vs_relief_brest.csv")
    v.update({"BRflatNmad": rel["nmad"].iloc[0], "BRflatRmse": rel["rmse"].iloc[0]})
    s2b = J("axis1_s2_summary_brest.json")
    if s2b:
        for k_, lab in (("s2_waterline_gauge", "BRWL"), ("s2_frequency_swot_calibrated", "BRCAL")):
            dd = s2b["validation"][k_]
            v.update({f"{lab}med": dd["median"], f"{lab}nmad": dd["nmad"], f"{lab}rmse": dd["rmse"],
                      f"{lab}cov": 100 * dd["coverage_of_domain"]})
        v["BRnsTwo"] = s2b["n_scenes_used"]
inv_b = C("inventory_brest_pixc.csv")
if inv_b is not None:
    v["BRninv"] = len(inv_b)

# ---------------------------------------------------------------- filtered DEM, consensus reference, layover
for nm, lab in (("arcachon", "FA"), ("brest", "FB")):
    sj = J(f"axis1_swot_summary_{nm}.json")
    if sj and "swot_direct_filtered" in sj["validation"]:
        d = sj["validation"]["swot_direct_filtered"]
        v.update({f"{lab}med": d["median"], f"{lab}nmad": d["nmad"], f"{lab}rmse": d["rmse"],
                  f"{lab}cov": 100 * d["coverage_of_domain"], f"{lab}gt": 100 * d["frac_abs_gt_1m"]})
    lj = J(f"litto3d_summary_{nm}.json")
    if lj and "swot_vs_consensus" in lj:
        c, cf = lj["swot_vs_consensus"], lj["swot_filtered_vs_consensus"]
        v.update({f"{lab}consFrac": 100 * lj["consensus_fraction_of_domain"], f"{lab}consMed": c["median"],
                  f"{lab}consNmad": c["nmad"], f"{lab}consRmse": c["rmse"], f"{lab}consFMed": cf["median"],
                  f"{lab}consFNmad": cf["nmad"], f"{lab}consFRmse": cf["rmse"]})
        lt = C(f"litto3d_validation_{nm}.csv").set_index("comparison")
        if "swot_minus_consensus_flat" in lt.index:
            v[f"{lab}consFlatNmad"] = lt.loc["swot_minus_consensus_flat", "nmad"]
            v[f"{lab}consFlatRmse"] = lt.loc["swot_minus_consensus_flat", "rmse"]
    lay = C(f"diagnostic_layover_{nm}.csv")
    if lay is not None:
        r100 = lay[(lay["radius_m"] == 100) & (lay["land_above_hat_lo"] == 0)].iloc[0]
        r500 = lay[(lay["radius_m"] == 500) & (lay["land_above_hat_lo"] == 20)].iloc[0]
        v.update({f"{lab}lowRelief": 100 * r100["frac_domain"], f"{lab}hills": 100 * r500["frac_domain"]})

# ---------------------------------------------------------------- uncertainties
for nm, lab in (("arcachon", "UA"), ("brest", "UB")):
    u = J(f"uncertainty_axis1_summary_{nm}.json")
    if not u:
        continue
    f = C(f"uncertainty_axis1_filtering_{nm}.csv")
    base = f.iloc[0]
    t15 = f[np.isclose(f["threshold_m"], 0.15)].iloc[0]
    w = f[f["method"].str.startswith("weighted")].iloc[0]
    v.update({f"{lab}sigPred": u["sigma_pred_median"], f"{lab}obsNmad": u["obs_nmad"], f"{lab}obsRmse": u["obs_rmse"],
              f"{lab}scale": u["fit_nmad"]["scale"], f"{lab}floor": u["fit_nmad"]["floor"],
              f"{lab}zRawOne": 100 * u["z_raw"]["within_1sigma"], f"{lab}zRawTwo": 100 * u["z_raw"]["within_2sigma"],
              f"{lab}zCalOne": 100 * u["z_calibrated"]["within_1sigma"], f"{lab}zCalTwo": 100 * u["z_calibrated"]["within_2sigma"],
              f"{lab}pixRatio": u["internal_pixel_scatter_over_sigma_pix"],
              f"{lab}demSig": u["dem_sigma_median"], f"{lab}demTwo": 100 * u["dem_z"]["within_2sigma"],
              f"{lab}demOne": 100 * u["dem_z"]["within_1sigma"],
              f"{lab}baseRmse": base["rmse"], f"{lab}baseGt": 100 * base["frac_abs_gt_1m"],
              f"{lab}fRmse": t15["rmse"], f"{lab}fNmad": t15["nmad"], f"{lab}fCov": 100 * t15["coverage_rel"],
              f"{lab}fGt": 100 * t15["frac_abs_gt_1m"], f"{lab}wRmse": w["rmse"]})
    ct = C(f"uncertainty_axis1_crosstrack_{nm}.csv")
    near = ct[ct["ct_hi_km"] <= 5]
    if len(near):
        v[f"{lab}nadirNmad"] = near["obs_nmad"].iloc[0]
        v[f"{lab}nadirSig"] = near["sigma_pred_median"].iloc[0]
u2 = J("uncertainty_axis2_summary_gironde.json")
if u2:
    v.update({"UGsigPred": 100 * u2["sigma_pred_median"], "UGwse": 100 * u2["wse_uncert_median"],
              "UGpix": 100 * u2["pixel_scatter_median"], "UGpixRatio": u2["pixel_scatter_over_wse_uncert"],
              "UGobsNmad": 100 * u2["obs_nmad"], "UGfloor": 100 * u2["fit_nmad"]["floor"],
              "UGzRawTwo": 100 * u2["z_raw"]["within_2sigma"], "UGzCalOne": 100 * u2["z_calibrated"]["within_1sigma"],
              "UGzCalTwo": 100 * u2["z_calibrated"]["within_2sigma"]})

# ---------------------------------------------------------------- Litto3D
for nm, lab in (("arcachon", "LA"), ("brest", "LB")):
    t = C(f"litto3d_validation_{nm}.csv")
    if t is None:
        continue
    t = t.set_index("comparison")
    js = J(f"litto3d_summary_{nm}.json")
    for key, k2 in (("lidarhd_minus_litto3d_50m_domain", "Ref"), ("lidarhd_minus_litto3d_50m_flat", "RefFlat"),
                    ("swot_minus_lidarhd_common", "SwHd"), ("swot_minus_litto3d_common", "SwLt"),
                    ("swot_minus_litto3d_common_flat", "SwLtFlat"),
                    ("swot_minus_litto3d_cells_not_in_lidarhd_domain", "SwOut")):
        if key in t.index:
            for st in ("median", "nmad", "rmse"):
                v[f"{lab}{k2}{st.capitalize()}"] = t.loc[key, st]
            v[f"{lab}{k2}N"] = t.loc[key, "n"]
    v[f"{lab}cover"] = 100 * js["litto3d_cover_of_domain"]

# ---------------------------------------------------------------- time series
for nm, lab in (("arcachon", "TA"), ("brest", "TB")):
    js = J(f"temporal_summary_{nm}.json")
    if not js:
        continue
    ch = pd.DataFrame(js["changes"])
    npd = js["n_periods"]
    first_last = ch[(ch["from"] == "1") & (ch["to"] == str(npd))].iloc[0]
    ws = ch[ch["from"] == "winter"].iloc[0]
    v.update({f"{lab}npass": js["n_low_tide_passes"], f"{lab}np": npd,
              f"{lab}far": 100 * js["null_test"]["false_alarm_rate_1.96sigma"], f"{lab}zn": js["null_test"]["z95_empirical"],
              f"{lab}sigMin": 100 * ch["frac_significant"].min(), f"{lab}sigMax": 100 * ch["frac_significant"].max(),
              f"{lab}mdc": first_last["detectable_change_cell_m"], f"{lab}flMed": 100 * first_last["median_change_m"],
              f"{lab}flLo": 100 * first_last["median_ci95_lo"], f"{lab}flHi": 100 * first_last["median_ci95_hi"],
              f"{lab}wsMed": 100 * ws["median_change_m"], f"{lab}wsSig": 100 * ws["frac_significant"]})
pp = C("axis1_swot_per_pass_arcachon.csv")
if pp is not None:
    low = pp[pp["tide_ign69"] <= 0]
    bp = low.groupby("pass")["median"].median()
    v.update({"TAbiasA": 100 * bp.get(113, np.nan), "TAbiasB": 100 * bp.get(348, np.nan)})

# ---------------------------------------------------------------- SDB
for nm, lab in (("brest", "SB"), ("arcachon", "SA")):
    js = J(f"sdb_summary_{nm}.json")
    if not js:
        continue
    st10, st5, it = js["composite_subtidal_0_10m"], js["composite_subtidal_0_5m"], js["composite_intertidal"]
    v.update({f"{lab}n": js["n_scenes_used"], f"{lab}rCal": js["median_r_cal"], f"{lab}rOr": js["median_r_oracle"],
              f"{lab}calDepth": js["cal_depth_p95"],
              f"{lab}tenMed": st10["median"], f"{lab}tenNmad": st10["nmad"], f"{lab}tenRmse": st10["rmse"], f"{lab}tenN": st10["n"],
              f"{lab}fiveMed": st5["median"], f"{lab}fiveNmad": st5["nmad"], f"{lab}fiveRmse": st5["rmse"],
              f"{lab}intMed": it["median"], f"{lab}intNmad": it["nmad"],
              f"{lab}ovMed": js["swot_dem_vs_sdb_composite_on_overlap"]["median"],
              f"{lab}ovNmad": js["swot_dem_vs_sdb_composite_on_overlap"]["nmad"], f"{lab}zLow": js["z_low_swot_p1"]})
    d = C(f"sdb_validation_by_depth_scenes_{nm}.csv")
    g = d.groupby(["calibration", "depth_lo"])[["median", "nmad"]].median()
    for cal_, c2 in (("swot_calibrated", "S"), ("litto3d_oracle", "O")):
        for lo, nm2 in ((0, "Zero"), (1, "One"), (2, "Two"), (3, "Three"), (4, "Four")):
            if (cal_, lo) in g.index:
                v[f"{lab}{c2}{nm2}Med"] = g.loc[(cal_, lo), "median"]
                v[f"{lab}{c2}{nm2}Nmad"] = g.loc[(cal_, lo), "nmad"]

# ---------------------------------------------------------------- production
pr = J("production_summary.json")
if pr:
    v.update({"PRmb": pr["pixc_subset_MB_per_acquisition"], "PRred": pr["subset_reduction_factor"],
              "PRsec": pr["pixc_download_thread_seconds_per_acquisition"],
              "PRgrid": pr["pixc_gridding_cpu_seconds_per_acquisition"],
              "PRacq": pr["per_site_per_year"]["n_acquisitions_2_tiles"],
              "PRvol": pr["per_site_per_year"]["subset_volume_GB"], "PRfull": pr["per_site_per_year"]["full_granule_volume_GB"],
              "PRhours": pr["per_site_per_year"]["download_thread_hours"],
              "PRgridMin": pr["per_site_per_year"]["gridding_cpu_minutes"],
              "PRthAcq": pr["scenario_30_sites_per_year"]["n_acquisitions_2_tiles"],
              "PRthVol": pr["scenario_30_sites_per_year"]["subset_volume_GB"],
              "PRthFull": pr["scenario_30_sites_per_year"]["full_granule_volume_GB"],
              "PRthHours": pr["scenario_30_sites_per_year"]["download_thread_hours"],
              "PRthGrid": pr["scenario_30_sites_per_year"]["gridding_cpu_minutes"]})

(TABLES / "key_numbers_extensions.json").write_text(json.dumps(v, indent=1, default=float))

INT = {"BRn", "BRnpass", "BRnlow", "BRnsTwo", "BRninv", "TAnpass", "TBnpass", "TAnp", "TBnp", "SBn", "SAn", "SBtenN",
       "SAtenN", "PRacq", "PRthAcq"}
# one decimal: percentages, centimetres and production figures; two decimals otherwise (metres, ratios)
ONE_DEC_SUFFIX = ("cov", "Cov", "far", "sigMin", "sigMax", "One", "Two", "Gt", "cover", "biasA", "biasB", "wsSig",
                  "zn", "flMed", "flLo", "flHi", "wsMed", "consFrac", "lowRelief", "hills", "gt")
ONE_DEC_PREFIX = ("UG", "PR")


def fmt(k, x, lang):
    if x is None or (isinstance(x, float) and not np.isfinite(x)):
        return "--"
    if k in INT or (k.endswith("N") and k[:2] in ("LA", "LB")):
        return f"{int(round(x)):,}".replace(",", "\\," if lang == "fr" else ",")
    d = 1 if (k.endswith(ONE_DEC_SUFFIX) or k.startswith(ONE_DEC_PREFIX)) else 2
    s = f"{x:.{d}f}"
    if s.startswith("-") and float(s) == 0:
        s = s[1:]
    if s.startswith("-"):
        s = "$-$" + s[1:]
    return s.replace(".", ",") if lang == "fr" else s


for lang, path in (("fr", ROOT / "poster" / "valeurs_ext.tex"), ("en", ROOT / "report" / "values_ext_en.tex")):
    lines = ["% generated by scripts/35_values_extensions.py, do not edit"]
    for k, x in v.items():
        lines.append(f"\\newcommand{{\\v{k}}}{{{fmt(k, x, lang)}}}")
    path.write_text("\n".join(lines) + "\n")


# ---------------------------------------------------------------- LaTeX tables
def num(x, lang, d=2):
    if x is None or not np.isfinite(x):
        return "--"
    s = f"{x:.{d}f}"
    if s.startswith("-") and float(s) == 0:
        s = s[1:]
    s = s.replace("-", "$-$")
    return s.replace(".", ",") if lang == "fr" else s


def period_label(per, k, lang):
    if k == "winter":
        return "hiver" if lang == "fr" else "winter"
    if k == "summer":
        return "été" if lang == "fr" else "summer"
    return f"{per[k]['start'][:7]}/{per[k]['end'][:7]}"


for lang in ("fr", "en"):
    def L(fr, en, lang=lang):
        return fr if lang == "fr" else en

    # sites comparison
    rows = []
    for nm, title in (("arcachon", "Arcachon"), ("brest", L("Rade de Brest", "Brest roadstead"))):
        sj = J(f"axis1_swot_summary_{nm}.json")
        if not sj:
            continue
        d = sj["validation"]["swot_direct_min1pass"]
        rel = C(f"axis1_swot_error_vs_relief_{nm}.csv")
        rows.append(f"{title} & {sj['n_passes']} & {sj['n_passes_used']} & {num(100 * d['coverage_of_domain'], lang, 1)}\\,\\% & "
                    f"{num(d['median'], lang)} & {num(d['nmad'], lang)} & {num(rel['nmad'].iloc[0], lang)} & "
                    f"{num(d['rmse'], lang)} & {num(100 * sj['outliers']['frac_abs_gt_1'], lang, 1)}\\,\\% \\\\")
    hdr = L("Site & passages & basse mer & couverture & médiane & NMAD & NMAD plat & RMSE & $|d|>1$\\,m",
            "Site & passes & low tide & coverage & median & NMAD & flat NMAD & RMSE & $|d|>1$\\,m")
    (ROOT / "report" / f"table_sites_{lang}.tex").write_text(
        "\\begin{tabular}{lrrrrrrrr}\\toprule\n" + hdr + " \\\\ \\midrule\n" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\n")
    # uncertainty reliability (both sites)
    rows = []
    for nm, title in (("arcachon", "Arcachon"), ("brest", "Brest")):
        cal = C(f"uncertainty_axis1_reliability_{nm}.csv")
        if cal is None:
            continue
        for r in cal[cal["n"] >= 30].itertuples():
            rows.append(f"{title} & {num(r.sigma_lo, lang)}--{num(r.sigma_hi, lang)} & {r.n} & {num(r.sigma_pred_rms, lang)} & "
                        f"{num(r.obs_nmad, lang)} & {num(r.obs_rmse, lang)} \\\\")
        rows.append("\\midrule")
    if rows:
        rows = rows[:-1]
        hdr = L("Site & classe de $\\sigma$ prédit (m) & n & $\\sigma$ prédit (m) & NMAD obs. (m) & RMSE obs. (m)",
                "Site & predicted $\\sigma$ class (m) & n & predicted $\\sigma$ (m) & obs. NMAD (m) & obs. RMSE (m)")
        (ROOT / "report" / f"table_uncert_{lang}.tex").write_text(
            "\\begin{tabular}{lrrrrr}\\toprule\n" + hdr + " \\\\ \\midrule\n" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\n")
    # Litto3D comparisons
    names = {"lidarhd_minus_litto3d_50m_domain": L("LiDAR HD $-$ Litto3D (domaine)", "LiDAR HD $-$ Litto3D (domain)"),
             "lidarhd_minus_litto3d_50m_flat": L("LiDAR HD $-$ Litto3D (vasières planes)", "LiDAR HD $-$ Litto3D (flat mudflats)"),
             "swot_minus_lidarhd_common": L("SWOT $-$ LiDAR HD (cellules communes)", "SWOT $-$ LiDAR HD (common cells)"),
             "swot_minus_litto3d_common": L("SWOT $-$ Litto3D (cellules communes)", "SWOT $-$ Litto3D (common cells)"),
             "swot_minus_litto3d_common_flat": L("SWOT $-$ Litto3D (vasières planes)", "SWOT $-$ Litto3D (flat mudflats)"),
             "swot_minus_litto3d_cells_not_in_lidarhd_domain": L("SWOT $-$ Litto3D (hors domaine LiDAR HD)",
                                                                  "SWOT $-$ Litto3D (outside the LiDAR HD domain)")}
    rows = []
    for nm, title in (("arcachon", "Arcachon"), ("brest", "Brest")):
        t = C(f"litto3d_validation_{nm}.csv")
        if t is None:
            continue
        t = t.set_index("comparison")
        for key, lab_ in names.items():
            if key in t.index:
                r = t.loc[key]
                rows.append(f"{title} & {lab_} & {int(r['n'])} & {num(r['median'], lang)} & {num(r['nmad'], lang)} & {num(r['rmse'], lang)} \\\\")
        rows.append("\\midrule")
    if rows:
        rows = rows[:-1]
        hdr = L("Site & comparaison (50\\,m) & n & médiane & NMAD & RMSE", "Site & comparison (50\\,m) & n & median & NMAD & RMSE")
        (ROOT / "report" / f"table_litto_{lang}.tex").write_text(
            "\\begin{tabular}{llrrrr}\\toprule\n" + hdr + " \\\\ \\midrule\n" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\n")
    # time series
    rows = []
    for nm, title in (("arcachon", "Arcachon"), ("brest", "Brest")):
        js = J(f"temporal_summary_{nm}.json")
        if not js:
            continue
        per = {str(p["period"]): p for p in js["periods"]}
        for r in js["changes"]:
            rows.append(f"{title} & {period_label(per, r['from'], lang)} $\\rightarrow$ {period_label(per, r['to'], lang)} & "
                        f"{r['n_cells']} & "
                        f"{num(100 * r['median_change_m'], lang, 1)} [{num(100 * r['median_ci95_lo'], lang, 1)} ; "
                        f"{num(100 * r['median_ci95_hi'], lang, 1)}] & {num(r['detectable_change_cell_m'], lang)} & "
                        f"{num(100 * r['frac_significant'], lang, 1)}\\,\\% \\\\")
        rows.append("\\midrule")
    if rows:
        rows = rows[:-1]
        hdr = L("Site & périodes & cellules & $\\Delta z$ médian (cm) [IC 95\\,\\%] & changement détectable (m) & significatif",
                "Site & periods & cells & median $\\Delta z$ (cm) [95\\,\\% CI] & detectable change (m) & significant")
        (ROOT / "report" / f"table_temporal_{lang}.tex").write_text(
            "\\begin{tabular}{llrrrr}\\toprule\n" + hdr + " \\\\ \\midrule\n" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\n")
    # SDB by depth: per-scene medians, SWOT calibration versus Litto3D (benchmark) calibration
    rows = []
    for nm, title in (("arcachon", "Arcachon"), ("brest", "Brest")):
        d = C(f"sdb_validation_by_depth_scenes_{nm}.csv")
        if d is None:
            continue
        g = d.groupby(["calibration", "depth_lo", "depth_hi"]).agg(n=("n", "median"), med=("median", "median"),
                                                                  nm_=("nmad", "median")).reset_index()
        sw_, orc = g[g["calibration"] == "swot_calibrated"], g[g["calibration"] == "litto3d_oracle"].set_index("depth_lo")
        for r in sw_[sw_["n"] >= 50].itertuples():
            o = orc.loc[r.depth_lo]
            rows.append(f"{title} & {r.depth_lo:g}--{r.depth_hi:g} & {int(r.n)} & {num(r.med, lang)} & {num(r.nm_, lang)} & "
                        f"{num(o['med'], lang)} & {num(o['nm_'], lang)} \\\\")
        rows.append("\\midrule")
    if rows:
        rows = rows[:-1]
        hdr = L("Site & profondeur (m) & pixels/scène & médiane SWOT & NMAD SWOT & médiane Litto3D & NMAD Litto3D",
                "Site & depth (m) & pixels/scene & median SWOT & NMAD SWOT & median Litto3D & NMAD Litto3D")
        (ROOT / "report" / f"table_sdb_{lang}.tex").write_text(
            "\\begin{tabular}{lrrrrrr}\\toprule\n" + hdr + " \\\\ \\midrule\n" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\n")
    # production
    t = C("production_costs.csv")
    if t is not None:
        tr_ = {"PIXC subsetting, Arcachon (OPeNDAP)": "Extraction PIXC, Arcachon (OPeNDAP)",
               "PIXC subsetting, Brest (OPeNDAP)": "Extraction PIXC, Brest (OPeNDAP)",
               "Raster 100 m subsetting, Gironde (OPeNDAP)": "Extraction Raster 100\\,m, Gironde (OPeNDAP)",
               "Sentinel-2 NDWI masks, Arcachon": "Masques NDWI Sentinel-2, Arcachon",
               "Sentinel-2 NDWI masks, Brest": "Masques NDWI Sentinel-2, Brest",
               "Axis 1 per-pass gridding, Arcachon": "Axe 1, maillage par passage, Arcachon",
               "Axis 1 per-pass gridding, Brest": "Axe 1, maillage par passage, Brest",
               "Axis 2 profiles and validation, Gironde": "Axe 2, profils et validation, Gironde",
               "Litto3D download and 10-m aggregation, Brest": "Litto3D, téléchargement et agrégation 10\\,m, Brest"}
        rows = []
        for r in t.itertuples():
            lab_ = tr_.get(r.step, r.step) if lang == "fr" else r.step.replace("10-m", "10\\,m").replace("100 m", "100\\,m")
            mb = num(r.MB_per_item, lang, 0) if "MB_per_item" in t.columns and np.isfinite(r.MB_per_item) else "--"
            rows.append(f"{lab_} & {r.items} & {r.threads} & {num(r.wall_minutes, lang, 0)} & {num(r.seconds_per_item, lang, 1)} & {mb} \\\\")
        hdr = L("Étape & éléments & fils & durée (min) & s par élément & Mo par élément",
                "Step & items & threads & wall time (min) & s per item & MB per item")
        (ROOT / "report" / f"table_prod_{lang}.tex").write_text(
            "\\begin{tabular}{lrrrrr}\\toprule\n" + hdr + " \\\\ \\midrule\n" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\n")
print(json.dumps(v, indent=1, default=float), flush=True)
