"""Minimal progress and step-state helpers for long, resumable runs."""

from __future__ import annotations

import json
import time
from pathlib import Path


class Progress:
    """Print ``[label] i/N`` lines with elapsed time and a naive remaining time.

    Parameters
    ----------
    total : int
        Number of items.
    label : str, optional
        Prefix of the lines.
    """

    def __init__(self, total: int, label: str = ""):
        self.total = total
        self.label = label
        self.t0 = time.time()

    def __call__(self, i: int, msg: str = ""):
        el = time.time() - self.t0
        eta = el / max(i, 1) * (self.total - i)
        print(f"[{self.label}] {i}/{self.total}  {el / 60:5.1f} min écoulées, "
              f"~{eta / 60:5.1f} min restantes  {msg}", flush=True)


class StepState:
    """JSON record of finished items, so that a restarted run skips them.

    Parameters
    ----------
    path : str or Path
        State file; it is rewritten atomically after each item.
    """

    def __init__(self, path: str | Path):
        self.path = Path(path)
        self.done = json.loads(self.path.read_text()) if self.path.exists() else {}

    def is_done(self, key: str) -> bool:
        """Whether an item has been recorded.

        Parameters
        ----------
        key : str

        Returns
        -------
        bool
        """
        return key in self.done

    def mark(self, key: str, info=None):
        """Record an item as finished.

        Parameters
        ----------
        key : str
        info : object, optional
            JSON-serialisable details stored with the item.
        """
        self.done[key] = info if info is not None else True
        self.path.parent.mkdir(parents=True, exist_ok=True)
        tmp = self.path.with_suffix(".tmp")
        tmp.write_text(json.dumps(self.done, indent=1, default=str))
        tmp.replace(self.path)
