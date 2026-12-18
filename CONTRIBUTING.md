# Contributing to swot-coastal

Bug reports and questions are welcome as [GitHub issues](https://github.com/mamadou-g-diallo/swot-coastal-france/issues).
Changes can be proposed as [pull requests](https://github.com/mamadou-g-diallo/swot-coastal-france/pulls).

Before submitting, check that the code passes the same checks as the continuous integration:

```
pip install -e ".[dev]"
ruff check src tests scripts
pytest -q
```

Unit tests must not need network access or data; use small synthetic arrays as in `tests/`.
Docstrings follow the numpydoc format. Keep commit messages short, with a first line in the
imperative ("Add Litto3D reader", "Fix tide interpolation across gaps").

Never commit credentials or data: Earthdata credentials stay in `~/.netrc`, and heavy data under
`$SWOT_COASTAL_DATA`.

Contributions are accepted under the Apache License 2.0 of the project.
