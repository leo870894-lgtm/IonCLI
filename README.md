# IonCLI

**Check an ion self-diffusion estimate before passing it downstream.** IonCLI reads a molecular dynamics trajectory, checks units and periodic images, and reports a provisional 3D diffusion coefficient only when its fit diagnostics agree. Each run leaves a verifiable local record.

[简体中文](README.zh-CN.md) · [Method and validation](docs/validation.md) · [CLI contract](docs/cli.md) · [Release notes](CHANGELOG.md)

Python 3.10+ · NumPy · MIT · Research preview 0.2.0

## Try it locally

From a checkout or the extracted source archive, run these commands in a Python environment.

```sh
python -m pip install .
ioncli demo
```

The demo uses a seeded synthetic random walk. Expect `status=provisional`, α ≈ 0.996 and D ≈ 9.99 × 10⁻⁷ cm²/s. It takes no external data or model credentials. You can also use `python ioncli.py` from the source directory.

## Analyze a trajectory

Choose the line that matches your input. **The frame interval is the time between saved snapshots.** For example, 50 simulation steps of 2 fs give 100 fs between frames.

```sh
ioncli diffusion examples/demo.npy --metadata examples/demo.meta.json
ioncli diffusion XDATCAR --format xdatcar --species Li --frame-dt "100 fs"
ioncli diffusion ions.npy --length-unit nm --coordinates wrapped --box 3 3 3 --frame-dt "0.1 ps"
```

NPY files contain Cartesian positions of selected particles in a fixed order, shaped `(frames, particles, 3)`. XDATCAR support covers one fixed cell with labeled elements and consecutive Direct frames, including gzip input. See [supported formats](docs/cli.md#inputs) before using your own data.

## Inspect a decision

The following example deliberately conflicts with the sample's 0.1 ps frame interval. It exits with code 2 and returns one JSON object. The excerpt omits the generated run ID and file paths.

```sh
ioncli diffusion examples/demo.npy --metadata examples/demo.meta.json --frame-dt "1 ps"
```

```json
{
  "status": "needs_input",
  "reason": "FRAME_DT_CONFLICT",
  "D_cm2_s": null,
  "frame_dt_ps": {"user": 1.0, "step_times_stride": 0.1}
}
```

Use the `run` value from any completed analysis to retrieve the evidence without repeating the calculation.

```sh
ioncli inspect RUN_ID --field timing
ioncli inspect RUN_ID --field diagnostics
ioncli inspect RUN_ID --field curve
```

| Analysis status | Exit | What to do |
|---|---:|---|
| `provisional` | 0 | Keep the units, warnings and fit window with the estimate. |
| `needs_review` | 0 | Inspect conflicting diagnostics. D is withheld. |
| `rejected` | 0 | No supported estimate under the current screen. D is withheld. |
| `needs_input` | 2 | Resolve missing, invalid or conflicting declarations. |
| `error` | 1 | Check the input file, output location or evidence integrity. |

## What the validation shows

![Three MSD curves with the primary fit windows highlighted](docs/validation.png)

On two public fixed-cell simulations, all **126 sampled MSD values** across three selections agreed with GEMDAT's FFT reference within 8.0 × 10⁻¹⁵ Å² in the recorded run. The short Na selection is part of the longer trajectory. This comparison validates the sampled MSD calculation. It does not establish the accuracy of the classification thresholds. [Reproduce the comparison](docs/validation.md#reproduce).

**Scientific limits.** The fits are exploratory. A straight line with a positive intercept can have a log-log exponent below one. The CLI flags that disagreement for review. It does not infer missing units, remove drift, fit a posterior uncertainty, or establish a diffusive regime. The optional kinisi examples are separate from the estimator. No model token savings are claimed.

[Contributing](CONTRIBUTING.md) · [MIT license](LICENSE) · [Data sources and attribution](docs/validation.md#sources)
