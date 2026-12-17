# swot-coastal-france

**Feasibility study: SWOT KaRIn high-rate data for coastal environments.**
Intertidal topography (Arcachon Bay) and estuarine water-surface gradients (Gironde estuary),
with Sentinel-2 complementarity. Work in progress — results, report and poster are added step by step.

- `src/swot_coastal/` — reusable, tested Python package (data search and server-side subsetting,
  quality filtering, geophysical and vertical-datum corrections, tide-gauge attribution, gridding,
  intertidal reconstruction, validation statistics, along-channel analysis, Sentinel-2 water masks).
- `scripts/` — numbered orchestration steps; long steps run as resumable `systemd --user` services.
- `config/sites.yaml` — study sites.

Heavy data are never versioned: they live in `$SWOT_COASTAL_DATA`. Earthdata credentials are read
from the user's `~/.netrc` by `earthaccess`.

License: Apache-2.0.
