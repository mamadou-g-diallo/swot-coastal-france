"""Command-line entry point ``swot-coastal``.

Two read-only subcommands summarise a working copy of the repository:

``swot-coastal sites``
    list the configured study sites (``config/sites.yaml``);
``swot-coastal summary SITE``
    print the validation statistics already computed for a site
    (``results/tables``), without touching the heavy data.

The processing itself is run by the numbered scripts in ``scripts/``.
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

from . import __version__
from .config import load_sites


def _fmt(x, nd=2):
    return "-" if x is None or x != x else f"{x:+.{nd}f}" if nd else f"{x}"


def cmd_sites(args) -> int:
    """Print one line per configured site."""
    sites = load_sites(args.config)
    print(f"{'site':<10} {'axis':>4}  {'bbox (lon/lat)':<34} description")
    for name, s in sites.items():
        bbox = " ".join(f"{v:.2f}" for v in s["bbox"])
        print(f"{name:<10} {s['axis']:>4}  {bbox:<34} {s['description'].split(',')[0]}")
    return 0


def _axis1(tables: Path, name: str) -> list[tuple]:
    rows = []
    sw = tables / f"axis1_swot_summary_{name}.json"
    if sw.exists():
        js = json.loads(sw.read_text())
        print(f"{name}: {js['n_passes']} PIXC passes, {js['n_passes_used']} at low tide "
              f"(<= {js['tide_max']:+.1f} m NGF-IGN69), {js['domain_cells_50m']} validation cells of 50 m")
        labels = {"swot_direct_min1pass": "SWOT direct, 50 m", "swot_direct_filtered": "SWOT filtered, 50 m"}
        for key, lab in labels.items():
            if key in js["validation"]:
                rows.append((lab, js["validation"][key], "LiDAR HD"))
    s2 = tables / f"axis1_s2_summary_{name}.json"
    if s2.exists():
        js = json.loads(s2.read_text())["validation"]
        rows.append(("S2 waterline + gauge, 10 m", js["s2_waterline_gauge"], "LiDAR HD"))
        rows.append(("S2 frequency (SWOT cal.), 10 m", js["s2_frequency_swot_calibrated"], "LiDAR HD"))
    return rows


def _axis2(tables: Path, name: str) -> list[tuple]:
    f = tables / f"axis2_summary_{name}.json"
    if not f.exists():
        return []
    js = json.loads(f.read_text())
    print(f"{name}: {js['n_acquisitions_with_profile']} Raster acquisitions, {js['n_matchups']} gauge match-ups")
    st = dict(js["validation_all_gauges"], coverage_of_domain=None)
    sl = dict(js["slope_error_stats"], coverage_of_domain=None)
    return [("water level, 100 m Raster", st, "tide gauges"), ("surface slope (cm/km)", sl, "gauge slopes")]


def cmd_summary(args) -> int:
    """Print the validation table of one site from ``results/tables``."""
    tables = Path(args.root) / "results" / "tables"
    sites = load_sites(args.config)
    if args.site not in sites:
        print(f"unknown site {args.site!r}; configured: {', '.join(sites)}", file=sys.stderr)
        return 2
    rows = (_axis2 if sites[args.site]["axis"] == 2 else _axis1)(tables, args.site)
    if not rows:
        print(f"no results for {args.site} under {tables}", file=sys.stderr)
        return 1
    print(f"{'product':<32} {'reference':<12} {'n':>8} {'median':>7} {'NMAD':>6} {'RMSE':>6} {'cover':>6}")
    for lab, st, ref in rows:
        cov = st.get("coverage_of_domain")
        cov = "" if cov is None else f"{100 * cov:5.1f}%"
        print(f"{lab:<32} {ref:<12} {st['n']:>8} {_fmt(st['median']):>7} {st['nmad']:6.2f} {st['rmse']:6.2f} {cov:>6}")
    return 0


def main(argv=None) -> int:
    """Parse the command line and run a subcommand.

    Parameters
    ----------
    argv : list of str, optional
        Arguments without the program name (default: ``sys.argv[1:]``).

    Returns
    -------
    int
        Process exit status.
    """
    ap = argparse.ArgumentParser(prog="swot-coastal", description=__doc__.splitlines()[0])
    ap.add_argument("--version", action="version", version=f"%(prog)s {__version__}")
    ap.add_argument("--config", default=None, help="sites file (default: config/sites.yaml)")
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("sites", help="list the configured sites").set_defaults(func=cmd_sites)
    p = sub.add_parser("summary", help="validation statistics of a processed site")
    p.add_argument("site")
    p.add_argument("--root", default=".", help="repository root holding results/tables (default: .)")
    p.set_defaults(func=cmd_summary)
    args = ap.parse_args(argv)
    return args.func(args)


if __name__ == "__main__":  # pragma: no cover
    sys.exit(main())
