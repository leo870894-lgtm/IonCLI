# Method and validation

[Overview](../README.md) · [Input requirements](cli.md#inputs) · [Numerical report](../validation/comparison.json)

## What was checked

IonCLI 0.2.0 was run on wrapped Cartesian positions from two public fixed-cell simulations. The short Na selection uses frames 10,000 through 11,999 of the full Na trajectory. All three selections have 2 fs between saved frames. The comparison counts 126 sampled lags across the three selections, with correlated observations.

![MSD curves and fits for the three selections](validation.png)

| Selection | Ions | Frames | Lags | Max absolute MSD difference (Å²) | α | R² | Status |
|---|---:|---:|---:|---:|---:|---:|---|
| Na subset, 500 K | 46 | 2,000 | 40 | 3.75 × 10⁻¹⁶ | 0.312 | 0.7347 | rejected |
| Na full, 500 K | 46 | 25,000 | 44 | 7.99 × 10⁻¹⁵ | 0.741 | 0.9981 | needs_review |
| Li full, 650 K | 48 | 5,000 | 42 | 4.00 × 10⁻¹⁵ | 0.595 | 0.9987 | needs_review |

The [comparison script](../validation/validate.py) invokes the CLI as a subprocess, checks image corrections, compares its sampled MSD with GEMDAT 1.10.0's FFT calculation and checks the sensitivity fits. Both paths use the same physical inputs. This agreement supports the MSD calculation for these samples. It leaves the classification thresholds and accuracy of D unvalidated. All three returned `D_cm2_s: null`.

**Why withhold D on two nearly straight curves?** A positive offset reduces the log-log slope. Even a perfect line with the fitted intercept and slope gives α ≈ 0.727 for Na full and ≈ 0.587 for Li full on these grids. R² alone cannot resolve the physical origin of that intercept. Inspect the time range, drift and sampling before interpreting either case.

The report also records an endpoint calculation for comparison with GEMDAT's tracer metric. For Na full it gives 5.672 × 10⁻¹⁰ m²/s. It uses the first and last frames and the reference package's duration convention. IonCLI averages over time origins and fits multiple lags. These quantities answer different questions.

## Estimator

For each lag k, average the squared 3D displacement over all selected particles and all N − k valid time origins. Positions are in Å and time is in ps. Unwrapping assumes [adequate sampling](cli.md#periodic-images-and-memory).

1. Reject trajectories with fewer than 100 frames. Take 50 geometrically spaced lags from 1 through floor(N/4), truncate to integers and discard duplicates.
2. Fit positive MSD points at lags ≥ floor(N/20). Require at least three points. Use unweighted least squares with a free intercept for MSD versus time. Independently estimate α by fitting log MSD versus log time.
3. Check two overlapping windows spanning 10–40% and 20–50% of N. Each uses 14 linearly spaced, rounded lags. The relative slope range is (largest slope − smallest slope) divided by the primary slope.
4. Reject a missing primary fit or nonpositive primary slope. Require 0.8 ≤ α ≤ 1.2. If α is below 0.8, R² ≥ 0.98 and the intercept is positive, flag `INTERCEPT_ALPHA_DISAGREEMENT` for review. Other exponents outside the interval are rejected.
5. Within the α range, require R² ≥ 0.95, both control fits, positive slopes and a relative slope range ≤ 0.20. Failure triggers review. For passing runs, D in cm²/s is the primary slope in Å²/ps multiplied by 10⁻⁴ and divided by 6.

The windows are heuristic and share observations. No uncertainty is estimated. The model assumes 3D self-diffusion and performs no framework-drift subtraction, anisotropic analysis or finite-size correction. A provisional result still needs physical review.

## Separate kinisi exercises

These optional tutorial reproductions use kinisi 2.1.0, seed 42 and 3,200 samples. Their posterior summaries are never used as IonCLI results.

- [Na](../validation/kinisi-Na.json) uses the short Na selection and forces an xyz fit starting at 1 ps. The mean and sample standard deviation are (2.472 ± 1.192) × 10⁻⁶ cm²/s. The short curve does not support a physical interpretation of this fit.
- [Li](../validation/kinisi-Li.json) uses a **different** 140-frame XDATCAR, the xy plane, framework-drift correction and a 3 ps fit start. A direct recreation of the parser's origins and drift agrees with the xy MSD to 5.33 × 10⁻¹⁵ Å². The posterior gives (1.234 ± 0.115) × 10⁻⁵ cm²/s. The mean is 5.48% above the [tutorial](https://kinisi-dev.github.io/kinisi/vasp_d.html) value of 1.17 × 10⁻⁵ cm²/s. The cause remains unresolved.

## Reproduce

Use a separate environment with Python 3.13 and curl on PATH. The [pinned environment](../validation/requirements-lock.txt) was recorded on Windows with Python 3.13.5 and NumPy 2.5.5. Run from the repository root. The optional validation downloads external simulation files on first use, verifies their digests and stores working files under `validation/local/`. Set `IONCLI_VALIDATION_DATA` to reuse another data cache.

```sh
python -m pip install -r validation/requirements-lock.txt
python validation/validate.py
python validation/plot.py
python validation/kinisi_cases.py Na
python validation/kinisi_cases.py Li
```

These commands regenerate the checked-in reports and figure. Compare the numerical results with tolerances appropriate to your platform. For a lighter run with Python 3.11+, NumPy and curl, use `python validation/validate.py --ion-only`. It skips GEMDAT and writes `validation/ion-only.json`. The [default tests](../CONTRIBUTING.md) run offline after installation.

## Sources

- [GEMDAT test data at the recorded revision](https://github.com/GEMDAT-repos/test_data/tree/d1feb6373bba5af259b8bf87a0d70815a17b43dc) and [basic analysis tutorial](https://gemdat.readthedocs.io/en/latest/tutorials/gemdat_basic_analysis/). The [loader](../validation/datasets.py) lists source paths and expected hashes.
- [kinisi example data](https://github.com/kinisi-dev/kinisi/tree/7355fbc6f06bf566fc0114609c3d174b11d6caf8/docs/source), [diffusion guide](https://kinisi-dev.github.io/kinisi/guide.html) and [method paper](https://doi.org/10.1021/acs.jctc.4c01249).
- [VASP lattice and position conventions](https://www.vasp.at/wiki/index.php/POSCAR). IonCLI supports the subset specified in the [CLI reference](cli.md).

The repository includes synthetic example data, derived metrics and a generated figure. Third-party trajectories and packages remain with their respective authors. Consult their terms and citation guidance when using them.
