"""Site configuration and data paths."""

from __future__ import annotations

import os
from pathlib import Path

import yaml


def repo_root() -> Path:
    """Root of the source tree (two levels above the package directory).

    Returns
    -------
    Path
    """
    return Path(__file__).resolve().parents[2]


def data_root() -> Path:
    """Root of the heavy data, never versioned.

    Returns
    -------
    Path
        ``$SWOT_COASTAL_DATA`` if set, otherwise ``data/`` in the source tree.
    """
    return Path(os.environ.get("SWOT_COASTAL_DATA", repo_root() / "data"))


def load_sites(path: str | Path | None = None) -> dict:
    """Read the site configuration.

    Parameters
    ----------
    path : str or Path, optional
        YAML file. By default ``config/sites.yaml`` in the current directory,
        then in the source tree.

    Returns
    -------
    dict
        Site name to site parameters.
    """
    if path is None:
        cwd = Path.cwd() / "config" / "sites.yaml"
        path = cwd if cwd.exists() else repo_root() / "config" / "sites.yaml"
    return yaml.safe_load(Path(path).read_text())


def site(name: str) -> dict:
    """Parameters of one site, with its name added under ``"name"``.

    Parameters
    ----------
    name : str
        Key of the site in ``config/sites.yaml``.

    Returns
    -------
    dict
    """
    s = load_sites()[name]
    s["name"] = name
    return s
