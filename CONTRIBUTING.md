# Contributing to IonCLI

Use Python 3.10+ in a virtual environment. From the repository root, install and run the offline suite.

```sh
python -m pip install -e .
python -m unittest discover -s tests -v
```

For a check of the installed console command, set `IONCLI_INSTALLED=1` in the environment and repeat the suite with the environment's scripts directory on PATH. See the [test plan](tests/TEST.md) and [optional scientific comparisons](docs/validation.md#reproduce).

## Before opening a pull request

```sh
python -m pip install build twine ruff==0.17.8
ruff check .
ruff format --check .
python -m build
python -m twine check --strict dist/*
```

Include a small deterministic test for behavior changes. When changing the estimator, explain how the fit windows, units and decision statuses change. Update the numerical report if the reference comparison changes. Make sure examples and the [CLI contract](docs/cli.md) still agree.

## Reporting an issue

Include the IonCLI version, Python and NumPy versions, operating system, command, exit code, expected behavior and observed status. Prefer a minimal synthetic example. Remove private filenames, run paths and simulation metadata before sharing output. Keep external trajectories, local runs and virtual environments out of commits.
