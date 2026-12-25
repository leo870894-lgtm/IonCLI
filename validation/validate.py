"""Run an unchanged IonCLI and compare its curve to independent GEMDAT FFT MSDs."""

import argparse
import json
import subprocess
import sys
from pathlib import Path

import numpy as np
from datasets import ROOT, SAMPLES, lithium, sha, sodium, unwrap


def ioncli(cli, name, xyz, frame_ps, cell):
    folder = ROOT / "local" / name
    folder.mkdir(parents=True, exist_ok=True)
    path = folder / "wrapped.npy"
    np.save(path, xyz)
    meta = dict(
        trajectory_sha256=sha(path),
        source=name,
        frame_dt_ps=frame_ps,
        length_unit="angstrom",
        coordinates="wrapped",
        cell=cell.tolist(),
    )
    (folder / "meta.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    proc = subprocess.run(
        [
            sys.executable,
            "-B",
            str(cli),
            "diffusion",
            path.name,
            "--metadata",
            "meta.json",
            "--full",
        ],
        cwd=folder,
        capture_output=True,
        text=True,
        timeout=180,
    )
    if proc.returncode:
        raise RuntimeError(proc.stdout + proc.stderr)
    return json.loads(proc.stdout)


def check(cli, name, raw, symbol, bounds, reference):
    coords, cell, species, dt, temperature = raw
    frac = coords[slice(*bounds)]
    selected = frac[:, np.array(species) == symbol, :]
    pos, wrapping = unwrap(selected, cell)
    res = ioncli(cli, name, selected @ cell, dt, cell)
    if res["periodic"]["corrected_components"] != wrapping["wrapped_components"]:
        raise AssertionError("Image counter mismatch")
    expected = {"Na_short": "rejected", "Na_full": "needs_review", "Li_full": "needs_review"}
    if res["status"] != expected[name] or res["D_cm2_s"] is not None:
        raise AssertionError(f"Unexpected decision for {name}")
    fields = ("status", "reason", "D_cm2_s", "alpha", "fit_window_ps", "warnings")
    report = dict(
        frames=len(pos),
        start_stop=bounds,
        ion=symbol,
        count=pos.shape[1],
        dt_ps=dt,
        temperature_K=temperature,
        **wrapping,
        ioncli={k: res.get(k) for k in fields},
        points=len(res["lags_ps"]),
    )
    idx = res["fit_indices"]
    t = np.array(res["lags_ps"])[idx]
    y = np.array(res["msd_A2"])[idx]
    m, b = np.polyfit(t, y, 1)
    fitted = m * t + b
    np.testing.assert_allclose(res["diagnostics"]["primary"]["intercept_A2"], b, atol=1e-10)
    report["fit_diagnostic"] = dict(
        slope_A2_ps=m,
        intercept_A2=b,
        R2=1 - np.sum((y - fitted) ** 2) / np.sum((y - y.mean()) ** 2),
        alpha_of_perfect_affine_line=np.polyfit(np.log(t), np.log(fitted), 1)[0],
    )
    # Exploratory sensitivity comparison, never used to select an accepted D.
    report["sensitivity"] = []
    for lo, hi in ((0.05, 0.25), (0.10, 0.40), (0.20, 0.50)):
        k = np.unique(np.rint(np.linspace(lo * len(pos), hi * len(pos), 14)).astype(int))
        times = k * dt
        y = np.array([np.mean(np.sum((pos[j:] - pos[:-j]) ** 2, axis=2)) for j in k])
        power = np.polyfit(np.log(times), np.log(y), 1)[0]
        slope, intercept = np.polyfit(times, y, 1)
        report["sensitivity"].append(
            dict(
                window_ps=[times[0], times[-1]],
                alpha=power,
                slope_A2_ps=slope,
                intercept_A2=intercept,
            )
        )
    if reference:
        from gemdat import Trajectory
        from pymatgen.core import Element

        traj = Trajectory(
            species=[Element(s) for s in species],
            coords=frac.copy(),
            lattice=cell.copy(),
            constant_lattice=True,
            time_step=dt * 1e-12,
            metadata={"temperature": temperature},
        )
        ions = traj.filter(symbol)
        curve = ions.mean_squared_displacement().mean(axis=0)
        lag = np.rint(np.asarray(res["lags_ps"]) / dt).astype(int)
        np.testing.assert_allclose(lag * dt, res["lags_ps"], atol=1e-12)
        err = float(np.max(np.abs(curve[lag] - res["msd_A2"])))
        np.testing.assert_allclose(curve[lag], res["msd_A2"], atol=1e-8, rtol=1e-8)
        # Verify every additional lag used by the two sensitivity fits.
        for limits, fit in zip(
            ((0.1, 0.4), (0.2, 0.5)), res["diagnostics"]["sensitivity"], strict=True
        ):
            k = np.unique(
                np.rint(np.linspace(limits[0] * len(pos), limits[1] * len(pos), 14)).astype(int)
            )
            np.testing.assert_allclose(
                np.polyfit(k * dt, curve[k], 1),
                [fit["slope_A2_ps"], fit["intercept_A2"]],
                atol=1e-8,
                rtol=1e-8,
            )
        d = float(ions.metrics().tracer_diffusivity(dimensions=3))
        endpoint = np.mean(np.sum((pos[-1] - pos[0]) ** 2, axis=1)) * 1e-8 / (6 * len(pos) * dt)
        np.testing.assert_allclose(endpoint, d, atol=0, rtol=1e-7)
        report["gemdat"] = dict(
            max_msd_abs_error_A2=err, endpoint_D_m2_s=d, independent_endpoint_m2_s=float(endpoint)
        )
        if name == "Na_full":
            sections = [
                float(t.metrics().tracer_diffusivity(dimensions=3))
                for t in ions.split(n_parts=10, equal_parts=True)
            ]
            report["gemdat"]["segment_mean_m2_s"] = float(np.mean(sections))
            report["gemdat"]["segment_std_m2_s"] = float(np.std(sections))
            report["gemdat"]["segment_frames"] = len(ions.split(n_parts=10, equal_parts=True)[0])
            all_segments = np.split(pos, 10)
            direct = [
                np.mean(np.sum((p[-1] - p[0]) ** 2, axis=1)) * 1e-8 / (6 * len(p) * dt)
                for p in all_segments
            ]
            report["gemdat"]["untrimmed_2500_frame_segments"] = [np.mean(direct), np.std(direct)]
    print(name, json.dumps(report), flush=True)
    return report


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--cli", type=Path, default=ROOT.parent / "ioncli.py")
    parser.add_argument("--ion-only", action="store_true")
    args = parser.parse_args()
    cli = args.cli.resolve()
    ref = not args.ion_only
    result = dict(
        python=sys.version.split()[0],
        numpy=np.__version__,
        datasets=SAMPLES,
        files={f.name: sha(f) for f in [cli, *sorted((cli.parent / "ioncli").glob("*.py"))]},
    )
    if ref:
        from importlib.metadata import version

        result["gemdat_version"] = version("gemdat")
    na = sodium()
    for label, data, species, span in [
        ("Na_short", na, "Na", (10000, 12000)),
        ("Na_full", na, "Na", (0, 25000)),
        ("Li_full", lithium(), "Li", (0, 5000)),
    ]:
        result[label] = check(cli, label, data, species, span, ref)
    name = "ion-only.json" if args.ion_only else "comparison.json"
    (ROOT / name).write_text(json.dumps(result, indent=2, allow_nan=False) + "\n", encoding="utf8")


if __name__ == "__main__":
    main()
