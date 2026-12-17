"""Site configuration and data paths."""

from __future__ import annotations

import os
from pathlib import Path

import yaml


def repo_root() -> Path:
    return Path(__file__).resolve().parents[2]


def data_root() -> Path:
    """Root of heavy data (never versioned): ``$SWOT_COASTAL_DATA`` or ``./data``."""
    return Path(os.environ.get("SWOT_COASTAL_DATA", repo_root() / "data"))


def load_sites(path: str | Path | None = None) -> dict:
    path = Path(path) if path else repo_root() / "config" / "sites.yaml"
    return yaml.safe_load(path.read_text())


def site(name: str) -> dict:
    s = load_sites()[name]
    s["name"] = name
    return s
