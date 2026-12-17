"""SWOT granule names: parsing, de-duplication and CMR search.

PIXC names look like::

    SWOT_L2_HR_PIXC_032_348_076R_20250510T103552_20250510T103603_PID0_01

Raster names look like::

    SWOT_L2_HR_Raster_100m_UTM30T_N_x_x_x_032_348_038F_20250510T103542_..._PGD0_01

The same acquisition is often archived several times (forward processing
``PI*`` and reprocessing ``PG*``, several production counters). ``best_granules``
keeps one granule per acquisition, preferring the newest product version,
then reprocessed (``G``) over forward (``I``) products, then the highest
CRID digit and production counter.
"""

from __future__ import annotations

import re
from dataclasses import dataclass
from datetime import datetime

_PIXC = re.compile(
    r"SWOT_L2_HR_PIXC_(?P<cycle>\d{3})_(?P<pass>\d{3})_(?P<tile>\d{3}[LR])_"
    r"(?P<start>\d{8}T\d{6})_(?P<end>\d{8}T\d{6})_(?P<crid>P[A-Z]{2}\d)_(?P<counter>\d{2})"
)
_RASTER = re.compile(
    r"SWOT_L2_HR_Raster_(?P<res>\d+m)_(?P<grid>UTM\d{2}[A-Z]|GEO)_[NS]_x_x_x_(?P<cycle>\d{3})_"
    r"(?P<pass>\d{3})_(?P<tile>\d{3}F)_(?P<start>\d{8}T\d{6})_(?P<end>\d{8}T\d{6})_"
    r"(?P<crid>P[A-Z]{2}\d)_(?P<counter>\d{2})"
)


@dataclass(frozen=True)
class GranuleName:
    """Parsed SWOT HR granule name."""

    name: str
    product: str
    cycle: int
    pass_number: int
    tile: str
    start: datetime
    end: datetime
    crid: str
    counter: int

    @property
    def acquisition_key(self) -> tuple:
        """Identifies one acquisition independently of the processing version."""
        return (self.product, self.cycle, self.pass_number, self.tile)

    @property
    def rank(self) -> tuple:
        """Sort key: higher is better (newer version, reprocessed, later counter)."""
        version = self.crid[2]
        kind = 1 if self.crid[1] == "G" else 0
        return (version, kind, int(self.crid[3]), self.counter)


def parse_name(name: str) -> GranuleName:
    """Parse a PIXC or Raster granule name (with or without extension)."""
    base = name.rsplit("/", 1)[-1]
    for product, rx in (("PIXC", _PIXC), ("Raster", _RASTER)):
        m = rx.search(base)
        if m:
            d = m.groupdict()
            return GranuleName(
                name=base[:-3] if base.endswith(".nc") else base,
                product=product if product == "PIXC" else f"Raster_{d['res']}",
                cycle=int(d["cycle"]),
                pass_number=int(d["pass"]),
                tile=d["tile"],
                start=datetime.strptime(d["start"], "%Y%m%dT%H%M%S"),
                end=datetime.strptime(d["end"], "%Y%m%dT%H%M%S"),
                crid=d["crid"],
                counter=int(d["counter"]),
            )
    raise ValueError(f"not a SWOT PIXC/Raster granule name: {name!r}")


def best_granules(names, tiles=None, passes=None) -> list[GranuleName]:
    """Keep the best-ranked granule for each acquisition.

    ``tiles``/``passes`` optionally restrict the result (e.g. ``{"076R"}``).
    Returned list is sorted by acquisition start time.
    """
    best: dict[tuple, GranuleName] = {}
    for n in names:
        try:
            g = parse_name(n)
        except ValueError:
            continue
        if tiles is not None and g.tile not in tiles:
            continue
        if passes is not None and g.pass_number not in passes:
            continue
        k = g.acquisition_key
        if k not in best or g.rank > best[k].rank:
            best[k] = g
    return sorted(best.values(), key=lambda g: (g.start, g.tile))


def search(short_name: str, bbox, temporal=("2023-07-26", "2030-01-01"), count=5000):
    """Search CMR with earthaccess; returns ``(names, collection_concept_id)``.

    ``2023-07-26`` is the start of the SWOT science (21-day) orbit; earlier
    granules belong to the 1-day calibration orbit and are excluded by default.
    """
    import earthaccess

    earthaccess.login(strategy="netrc")
    res = earthaccess.search_data(
        short_name=short_name, bounding_box=tuple(bbox), temporal=temporal, count=count
    )
    names = [g["umm"]["GranuleUR"] for g in res]
    ccid = res[0]["meta"]["collection-concept-id"] if res else None
    return names, ccid
