# Release notes

## 0.2.0 · Research preview

- Install with `python -m pip install .` and run `ioncli demo` without external datasets.
- Read selected ions from fixed-cell XDATCAR and gzip files. Unwrap wrapped Cartesian NPY positions using a supplied cell.
- Check declared time intervals, units, coordinate conventions and trajectory-bound metadata before calculating MSD.
- Inspect fit intercepts, log-log exponents and sensitivity to two additional time windows. The new `needs_review` status withholds D when diagnostics disagree.
- Include offline tests, optional GEMDAT comparisons, separate kinisi exercises and a Windows/Linux CI workflow.

### Upgrading

Scripts should check `status == "provisional"` before consuming D. All three completed scientific outcomes exit with code 0. The source wrapper still accepts the earlier NPY invocation. Legacy records may lack new diagnostic fields. Keep existing run directories if you need to inspect old results.

The coefficients are exploratory. No statistical uncertainty is estimated. See [validation and limitations](docs/validation.md).

## 0.1.0 · Local prototype

Initial NPY analysis and saved run records. The synthetic example and [reference result](examples/result.json) provide a numerical regression baseline.
