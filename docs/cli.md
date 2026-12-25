# IonCLI command reference

[Overview](../README.md) · [中文](../README.zh-CN.md) · [Method](validation.md)

`ioncli` and `python -m ioncli` use the same entry point. Use `ioncli --help` for syntax, `ioncli --version` for the installed version and `ioncli capabilities` for machine-readable discovery. Analysis and inspection write one JSON object to stdout.

## Inputs

```sh
ioncli demo
ioncli diffusion examples/demo.npy --metadata examples/demo.meta.json
ioncli diffusion positions.npy --frame-dt "100 fs" --length-unit angstrom --coordinates unwrapped
ioncli diffusion wrapped.npy --dt-ps 0.1 --length-unit nm --coordinates wrapped --box 3 3 3
ioncli diffusion XDATCAR.gz --format xdatcar --species Li --frame-dt "0.1 ps"
```

| Declaration | Rules |
|---|---|
| `--format npy` (default) | Single real numeric NPY array with shape (frames, particles, 3). Supply only the particles of interest in the same order throughout. Coordinates are Cartesian. Pickled objects, missing values and empty selections are invalid. |
| `--format xdatcar` | Require `--species` and one VASP-style header with named elements, counts, one positive scale, fixed lattice vectors and consecutive Direct configuration numbers. Distances use Å. Plain text and gzip are supported. |
| `--frame-dt` or `--dt-ps` | Use a positive saved-frame interval with fs, ps or ns, or a number in ps for the second option. Mutually exclusive. |
| `--length-unit` | Accepts angstrom, Å, A or nm. |
| `--coordinates` | Use `unwrapped` for continuous positions or `wrapped` with a cell. Supplying a cell for unwrapped data is an error. |
| `--box LX LY LZ` | Three positive orthorhombic lengths in the input units. A fixed matrix can instead be provided in metadata. |
| `--metadata FILE` | JSON declarations for this specific trajectory. All comparable declarations must agree. |

The legacy shorthand `python ioncli.py examples/demo.npy --dt-ps 0.1` assumes Å and unwrapped coordinates if omitted. Check warnings before reusing earlier invocations. New workflows should use the explicit `diffusion` command.

### Binding metadata

See the [complete example](../examples/demo.meta.json). Obtain the lowercase SHA-256 of the exact input file, including compression if present, with the following command.

```sh
python -c "import hashlib, pathlib, sys; print(hashlib.sha256(pathlib.Path(sys.argv[1]).read_bytes()).hexdigest())" examples/demo.npy
```

- `trajectory_sha256` is required in every sidecar. `source` can identify the simulation record. The hash binds declarations to a file but cannot verify their scientific accuracy.
- Supply timing via the command, `frame_dt_ps`, the pair `step_fs` and integer `save_every`, or one `timestamps_ps` value per frame. Timestamps must increase uniformly. Intervals are compared at relative tolerance 10⁻⁷.
- `length_unit` and `coordinates` have the same meanings as their flags. `cell` is a 3 × 3 matrix with lattice vectors in rows. The XDATCAR header supplies the cell, units and wrapped convention automatically.
- Additional, duplicate or null fields are rejected. The entire sidecar may be retained in a run record. Keep confidential data out of it.

### Periodic images and memory

Use densely sampled trajectories with a fixed, right-handed, near-orthogonal cell. The permitted condition number is at most 100 and the absolute pairwise cosine between cell vectors is at most 0.05. Each fractional displacement is reduced by the nearest integer. Any remaining component of magnitude at least 0.45 triggers `AMBIGUOUS_PERIODIC_STEP`. Larger aliased jumps may be undetectable. Check the sampling frequency independently.

The program loads the trajectory into memory and may hold multiple copies during conversion. Use trusted inputs that fit in memory after decompression. It does not follow changing cells, infer atom identities, or subtract drift.

## Results and recovery

| Analysis status | Exit | Interpretation |
|---|---:|---|
| `provisional` | 0 | A screened estimate in `D_cm2_s`. Preserve the fit window and warnings. |
| `rejected` | 0 | Insufficient evidence under the current screen. |
| `needs_review` | 0 | Check fit quality, intercept and window sensitivity. |
| `needs_input` | 2 | Resolve the reported declaration or sampling problem. |
| `error` | 1 | Inspect the reason and file locations. |

**Read the status even when the exit code is zero.** Only a provisional estimate supplies a numerical D. Missing uncertainty is unknown. The summary may include `reason`, `alpha`, `fit_window_ps`, `periodic`, `warnings`, `run`, `artifact` and `evidence`. Failures before record creation can lack a run ID.

Use `--runs DIR` on analysis and inspection to share a storage root (default `./runs`). Replace RUN_ID with the returned `run` string.

```sh
ioncli demo --runs analysis --artifact demo-record.json
ioncli inspect RUN_ID --runs analysis --field diagnostics
```

| Inspection field | Contents |
|---|---|
| `summary` | Default compact result |
| `input` | Input fingerprint, declarations and any normalized settings |
| `timing` | Available frame interval declarations in ps |
| `diagnostics` | Primary and sensitivity fits, relative slope range |
| `curve` | Lag times in ps, MSD in Å² and zero-based primary fit indices |
| `versions` | Python, NumPy and IonCLI versions |
| `full` | Complete record, also available during analysis via `--full` |

Inspection verifies the manifest against the run ID and the saved result against the manifest. Keep the original run ID for comparison. Checksums detect changes relative to that ID. They do not authenticate the author. Successful inspection returns 0 even for a saved failure. A missing curve or unavailable field returns an error.

`--artifact FILE` exports full JSON for the three completed scientific statuses. It requires a filesystem that supports hard links and an unused filename. On export failure, use the run ID if returned to inspect the stored result.
