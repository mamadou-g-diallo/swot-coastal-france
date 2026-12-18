Installation
============

Python package
--------------

`swot_coastal` needs Python 3.11 or newer. All dependencies are declared in `pyproject.toml` and come
from PyPI (numpy, scipy, pandas, pyarrow, rasterio, shapely, pyproj, h5py, scikit-learn,
scikit-image, matplotlib, earthaccess, pystac-client, requests, PyYAML).

    git clone https://github.com/mamadou-g-diallo/swot-coastal-france.git
    cd swot-coastal-france
    pip install .            # or: pip install -e ".[dev]" for pytest and ruff

The install provides the `swot-coastal` command (`swot-coastal sites`, `swot-coastal summary SITE`).
The processing steps are the scripts in `scripts/`; they import the package from `src/` when run from
the repository.

Check the installation with the unit tests, which need no network and no data:

    pytest -q

Optional tools
--------------

* `7z` (p7zip) to unpack the Litto3D packages (`scripts/07_fetch_litto3d.py`).
* `lualatex` to rebuild the report and the poster.
* `systemd --user` to run the long steps as memory-capped services (`scripts/run_service.sh`).

Credentials
-----------

SWOT data are served by NASA Earthdata. Create an account at urs.earthdata.nasa.gov and add it to
`~/.netrc` (mode 600):

    machine urs.earthdata.nasa.gov login <user> password <password>

`earthaccess` reads this file and exchanges it for a bearer token kept in memory only; neither the
credentials nor the token are written to the repository or the logs. The other providers (SHOM,
IGN, Earth Search) need no account.

Data directory
--------------

Heavy data are never versioned. Point `SWOT_COASTAL_DATA` to a disk with some room (the study used
about 25 GB for three sites, plus 32 GB of transient Litto3D archives):

    export SWOT_COASTAL_DATA=/path/to/data
