"""Shared helpers for the orchestration scripts (paths, site config)."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from swot_coastal.config import data_root, site  # noqa: E402

DATA = data_root()
TABLES = ROOT / "results" / "tables"
FIGS = ROOT / "results" / "figures"
TABLES.mkdir(parents=True, exist_ok=True)
FIGS.mkdir(parents=True, exist_ok=True)

__all__ = ["ROOT", "DATA", "TABLES", "FIGS", "site"]
