"""Step 32 - Key numbers for the poster and the reports, read from the result tables.

Writes poster/valeurs.tex (LaTeX macros, French decimal comma), report/values_en.tex (English
decimal point) and results/tables/key_numbers.json, so that no figure in the text is typed by hand.

Usage: python scripts/32_values.py
"""

import json

import pandas as pd
from common import ROOT, TABLES

sw = json.loads((TABLES / "axis1_swot_summary_arcachon.json").read_text())
s2 = json.loads((TABLES / "axis1_s2_summary_arcachon.json").read_text())
a2 = json.loads((TABLES / "axis2_summary_gironde.json").read_text())
pg = pd.read_csv(TABLES / "axis2_validation_per_gauge.csv")
pp = pd.read_csv(TABLES / "axis1_swot_per_pass_arcachon.csv")
passes = pd.read_csv(TABLES / "axis1_passes_arcachon.csv")
sens = pd.read_csv(TABLES / "axis1_swot_sensitivity_tide_arcachon.csv")
inv_a = pd.read_csv(TABLES / "inventory_arcachon_pixc.csv")
inv_g = pd.read_csv(TABLES / "inventory_gironde_raster.csv")
match = pd.read_csv(TABLES / "axis2_gauge_matchups.csv")

v = {}
d1 = sw["validation"]["swot_direct_min1pass"]
d2 = sw["validation"]["swot_direct_min2pass"]
wl = s2["validation"]["s2_waterline_gauge"]
cal = s2["validation"]["s2_frequency_swot_calibrated"]
al = pg[pg["station"] == "all"].iloc[0]
low = pp[pp["tide_ign69"] <= -0.7]
gross = int((match["h_swot"] - match["h_gauge"]).abs().gt(1.0).sum())
clean = match[(match["h_swot"] - match["h_gauge"]).abs() <= 1.0]
d_clean = clean["h_swot"] - clean["h_gauge"]
v.update({
    "NpassArc": len(passes), "NpassLow": sw["n_passes_used"], "NinvArc": len(inv_a),
    "SWmed": d1["median"], "SWnmad": d1["nmad"], "SWrmse": d1["rmse"], "SWstd": d1["std"], "SWbias": d1["bias"],
    "SWr": d1["r"], "SWcov": 100 * d1["coverage_of_domain"], "SWn": d1["n"],
    "SWtwoNmad": d2["nmad"], "SWtwoRmse": d2["rmse"], "SWtwoCov": 100 * d2["coverage_of_domain"],
    "SWlowNmadMin": low["nmad"].min() if len(low) else float("nan"),
    "SWlowNmadMax": low["nmad"].max() if len(low) else float("nan"),
    "SensNmadMin": sens["nmad"].min(), "SensNmadMax": sens["nmad"].max(),
    "SWallNmad": sens[sens["tide_max_ign69"] > 5]["nmad"].iloc[0],
    "SWallRmse": sens[sens["tide_max_ign69"] > 5]["rmse"].iloc[0],
    "WLmed": wl["median"], "WLnmad": wl["nmad"], "WLrmse": wl["rmse"], "WLbias": wl["bias"], "WLr": wl["r"],
    "WLcov": 100 * wl["coverage_of_domain"],
    "CALmed": cal["median"], "CALnmad": cal["nmad"], "CALrmse": cal["rmse"], "CALr": cal["r"],
    "CALcov": 100 * cal["coverage_of_domain"],
    "WLobsMed": s2["validation"]["s2_waterline_gauge_observable_range"]["median"],
    "WLobsNmad": s2["validation"]["s2_waterline_gauge_observable_range"]["nmad"],
    "WLobsRmse": s2["validation"]["s2_waterline_gauge_observable_range"]["rmse"],
    "CALobsMed": s2["validation"]["s2_frequency_swot_calibrated_observable_range"]["median"],
    "CALobsNmad": s2["validation"]["s2_frequency_swot_calibrated_observable_range"]["nmad"],
    "CALobsRmse": s2["validation"]["s2_frequency_swot_calibrated_observable_range"]["rmse"],
    "SsLmin": s2["tide_levels_min_max"][0], "SsLmax": s2["tide_levels_min_max"][1],
    "NsTwo": s2["n_scenes_used"], "NsTwoTot": s2["n_scenes_total"],
    "NinvGir": len(inv_g), "NprofGir": a2["n_acquisitions_with_profile"], "NmatchGir": a2["n_matchups"],
    "GIRmed": al["median"], "GIRnmad": al["nmad"], "GIRrmse": al["rmse"], "GIRr": al["r"], "GIRmae": al["mae"],
    "GIRgross": gross, "GIRcleanNmad": float(1.4826 * (d_clean - d_clean.median()).abs().median()), "GIRcleanRmse": float((d_clean**2).mean() ** 0.5), "GIRcleanStd": float(d_clean.std()),
    "PROFnmad": a2["profile_vs_gauge_interpolation"]["nmad"], "PROFmed": a2["profile_vs_gauge_interpolation"]["median"],
    "SLnmad": a2["slope_error_stats"]["nmad"], "SLr": a2["slope_error_stats"]["r"], "SLn": a2["slope_error_stats"]["n"],
    "SLmedAbs": a2["slope_cm_per_km_median_abs"], "SLrmse": a2["slope_error_stats"]["rmse"],
    "SLreg": a2["slope_regression_swot_on_gauges"]["slope"], "SLregSe": a2["slope_regression_swot_on_gauges"]["slope_se"],
    "SWflatNmad": float(pd.read_csv(TABLES / "axis1_swot_error_vs_relief_arcachon.csv")["nmad"].iloc[0]),
    "SWflatRmse": float(pd.read_csv(TABLES / "axis1_swot_error_vs_relief_arcachon.csv")["rmse"].iloc[0]),
    "SWgtOne": 100 * sw["outliers"]["frac_abs_gt_1"],
})
for _, r in pg[pg["station"] != "all"].iterrows():
    key = "".join(ch for ch in r["name"].split("_")[0].title() if ch.isalpha())
    v[f"G{key}med"] = r["median"]
    v[f"G{key}nmad"] = r["nmad"]
    v[f"G{key}n"] = int(r["n"])
(TABLES / "key_numbers.json").write_text(json.dumps(v, indent=1, default=float))


def fmt(x, lang):
    if isinstance(x, int) or (isinstance(x, float) and x.is_integer() and abs(x) > 3):
        s = f"{int(round(x))}"
        return s
    s = f"{x:.2f}"
    if s.startswith("-0.00") or s == "-0.00":
        s = "0.00"
    return s.replace(".", ",") if lang == "fr" else s


for lang, path in (("fr", ROOT / "poster" / "valeurs.tex"), ("en", ROOT / "report" / "values_en.tex")):
    path.parent.mkdir(exist_ok=True)
    lines = ["% generated by scripts/32_values.py from results/tables -- do not edit"]
    for k, x in v.items():
        if k in ("SWcov", "SWtwoCov", "WLcov", "CALcov"):
            val = f"{x:.0f}"
        elif k in ("GIRr", "SLr"):
            val = f"{x:.3f}".replace(".", "," if lang == "fr" else ".")
        elif k == "SWgtOne":
            val = f"{x:.1f}".replace(".", "," if lang == "fr" else ".")
        elif k in ("SWr", "WLr", "CALr"):
            val = f"{x:.2f}".replace(".", "," if lang == "fr" else ".")
        else:
            val = fmt(x, lang)
        lines.append(f"\\newcommand{{\\v{k}}}{{{val}}}")
    path.write_text("\n".join(lines) + "\n")
print(json.dumps(v, indent=1, default=float), flush=True)

# ---------------------------------------------------------------- LaTeX tables for the reports
SHORT = {"ROYAN_VIGICRUES": "Royan", "RICHARD": "Richard", "LAMENA": "Lamena", "PAUILLAC_TROMPELOUP": "Pauillac",
         "FORT_MEDOC": "Fort Médoc", "LE_MARQUIS": "Le Marquis"}


def num(x, lang, d=2):
    s = f"{x:.{d}f}"
    if s.startswith("-") and float(s) == 0:
        s = s[1:]
    s = s.replace("-", "$-$")
    return s.replace(".", ",") if lang == "fr" else s


relief = pd.read_csv(TABLES / "axis1_swot_error_vs_relief_arcachon.csv")
for lang in ("fr", "en"):
    T = []
    hdr = {"fr": ("Seuil de marée (m)", "passages", "couverture", "médiane", "NMAD", "RMSE"),
           "en": ("Tide threshold (m)", "passes", "coverage", "median", "NMAD", "RMSE")}[lang]
    T.append("\\begin{tabular}{lrrrrr}\\toprule")
    T.append(" & ".join(hdr) + " \\\\ \\midrule")
    for _, r in sens.iterrows():
        thr = ("tous" if lang == "fr" else "all") if r["tide_max_ign69"] > 5 else num(r["tide_max_ign69"], lang)
        T.append(f"{thr} & {int(r['n_passes'])} & {num(100 * r['coverage'], lang, 1)}\\,\\% & {num(r['median'], lang)} & "
                 f"{num(r['nmad'], lang)} & {num(r['rmse'], lang)} \\\\")
    T.append("\\bottomrule\\end{tabular}")
    (ROOT / "report" / f"table_sensitivity_{lang}.tex").write_text("\n".join(T) + "\n")

    T = ["\\begin{tabular}{lrrrrr}\\toprule"]
    hdr = {"fr": ("Relief interne (m)", "cellules", "médiane", "NMAD", "RMSE", "$|d|>1$\\,m"),
           "en": ("Sub-cell relief (m)", "cells", "median", "NMAD", "RMSE", "$|d|>1$\\,m")}[lang]
    T.append(" & ".join(hdr) + " \\\\ \\midrule")
    for _, r in relief.iterrows():
        hi = "+" if r["relief_hi"] > 10 else num(r["relief_hi"], lang)
        T.append(f"{num(r['relief_lo'], lang)}--{hi} & {int(r['n'])} & {num(r['median'], lang)} & {num(r['nmad'], lang)} & "
                 f"{num(r['rmse'], lang)} & {num(100 * r['frac_abs_gt_1m'], lang, 1)}\\,\\% \\\\")
    T.append("\\bottomrule\\end{tabular}")
    (ROOT / "report" / f"table_relief_{lang}.tex").write_text("\n".join(T) + "\n")

    T = ["\\begin{tabular}{lrrrrrr}\\toprule"]
    hdr = {"fr": ("Marégraphe", "$s$ (km)", "n", "médiane (m)", "NMAD (m)", "RMSE (m)", "$r$"),
           "en": ("Tide gauge", "$s$ (km)", "n", "median (m)", "NMAD (m)", "RMSE (m)", "$r$")}[lang]
    T.append(" & ".join(hdr) + " \\\\ \\midrule")
    pgs = pd.concat([pg[~pg["station"].astype(str).str.startswith("all")].sort_values("s_km"),
                     pg[pg["station"].astype(str).str.startswith("all")]])
    for _, r in pgs.iterrows():
        if r["station"] == "all":
            nm = "Ensemble" if lang == "fr" else "All"
            T.append("\\midrule")
        elif r["station"] == "all_without_gross":
            nm = "Ensemble, $|d|\\le 1$\\,m" if lang == "fr" else "All, $|d|\\le 1$\\,m"
        else:
            nm = SHORT.get(r["name"], r["name"])
        s_ = "" if pd.isna(r["s_km"]) else num(r["s_km"], lang, 0)
        T.append(f"{nm} & {s_} & {int(r['n'])} & {num(r['median'], lang)} & {num(r['nmad'], lang)} & "
                 f"{num(r['rmse'], lang)} & {num(r['r'], lang, 3)} \\\\")
    T.append("\\bottomrule\\end{tabular}")
    (ROOT / "report" / f"table_gauges_{lang}.tex").write_text("\n".join(T) + "\n")
print("tables LaTeX écrites", flush=True)
