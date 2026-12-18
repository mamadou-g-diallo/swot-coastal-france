import json
from pathlib import Path

from swot_coastal import cli

REPO = Path(__file__).resolve().parents[1]
CONFIG = str(REPO / "config" / "sites.yaml")


def test_sites_lists_every_configured_site(capsys):
    assert cli.main(["--config", CONFIG, "sites"]) == 0
    out = capsys.readouterr().out
    assert "arcachon" in out and "gironde" in out


def test_summary_prints_axis1_validation_from_tables(tmp_path, capsys):
    tables = tmp_path / "results" / "tables"
    tables.mkdir(parents=True)
    st = {"n": 10, "median": -0.09, "nmad": 0.15, "rmse": 0.53, "coverage_of_domain": 0.98}
    (tables / "axis1_swot_summary_arcachon.json").write_text(json.dumps(
        {"n_passes": 4, "n_passes_used": 2, "tide_max": 0.0, "domain_cells_50m": 12,
         "validation": {"swot_direct_min1pass": st}}))
    assert cli.main(["--config", CONFIG, "summary", "arcachon", "--root", str(tmp_path)]) == 0
    out = capsys.readouterr().out
    assert "SWOT direct, 50 m" in out and "0.53" in out and "98.0%" in out


def test_summary_rejects_unknown_site(tmp_path):
    assert cli.main(["--config", CONFIG, "summary", "nowhere", "--root", str(tmp_path)]) == 2
