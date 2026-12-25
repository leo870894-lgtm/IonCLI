"""Reproduce two teaching fits. No fitted value is passed back to IonCLI."""

# ruff: noqa: E402
import os

for key in ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS"):
    os.environ[key] = "1"

import argparse
import json
import subprocess
from importlib.metadata import version

import numpy as np
import scipp as sc
from datasets import DATA, ROOT, sha, sodium, unwrap
from gemdat import Trajectory
from kinisi.analyze import DiffusionAnalyzer
from pymatgen.core import Element
from pymatgen.io.vasp import Xdatcar


def tutorial_na():
    f, cell, species, dt, temp = sodium()
    traj = Trajectory(
        species=[Element(s) for s in species],
        coords=f.copy(),
        lattice=cell.copy(),
        constant_lattice=True,
        time_step=dt * 1e-12,
        metadata={"temperature": temp},
    )
    return traj[10000:12000].to_kinisi_diffusion_analyzer(specie="Na", progress=False)


def xdat_path():
    DATA.mkdir(exist_ok=True, parents=True)
    path = DATA / "official_XDATCAR.gz"
    if not path.exists():
        url = "https://raw.githubusercontent.com/kinisi-dev/kinisi/7355fbc6f06bf566fc0114609c3d174b11d6caf8/docs/source/example_XDATCAR.gz"
        subprocess.run(["curl", "--proto", "=https", "-fsSL", "-o", str(path), url], check=True)
    if sha(path) != "cdb11eb4f490277739fd30fb91af87d0a98956ce1392d56c13822520277973f2":
        raise ValueError("Unexpected XDATCAR")
    return path


def tutorial_li():
    xd = Xdatcar(xdat_path())
    return DiffusionAnalyzer.from_xdatcar(
        xd,
        specie="Li",
        dimension="xy",
        progress=False,
        time_step=2.0 * sc.Unit("fs"),
        step_skip=50 * sc.Unit("dimensionless"),
    )


def verify_xy(obj):
    """Independent direct calculation using kinisi 2.1.0's origins and framework drift."""
    xd = Xdatcar(xdat_path())
    frames = xd.structures
    mask = np.array([site.specie.symbol == "Li" for site in frames[0]])
    frac = np.stack([f.frac_coords for f in frames])
    cells = np.stack([f.lattice.matrix for f in frames])
    if not np.allclose(cells, cells[0], rtol=0, atol=1e-8):
        raise ValueError("Variable cell not supported")
    xyz, _ = unwrap(frac, cells[0])
    xy = xyz[:, mask, :2] - xyz[:, ~mask, :2].mean(axis=1, keepdims=True)
    # PymatgenParser inserts a copy of the initial frame before differencing.
    x = np.concatenate([xy[:1], xy])
    msd = [np.mean(np.sum((x[k:] - x[:-k]) ** 2, axis=2)) for k in range(1, len(x))]
    np.testing.assert_allclose(obj.msd.values, msd, rtol=1e-9, atol=1e-9)
    return float(np.max(np.abs(obj.msd.values - msd)))


def run(case):
    np.random.seed(42)
    rng = np.random.RandomState(42)
    na = case == "Na"
    obj = tutorial_na() if na else tutorial_li()
    print("Prepared:", case, obj.dt.sizes, obj.dt.unit, flush=True)
    start = 1 * sc.Unit("ps") if na else 3000 * sc.Unit("fs")
    obj.diffusion(start, random_state=rng, progress=False)
    d = obj.D.to(unit="cm^2/s").values
    report = dict(
        kinisi=version("kinisi"),
        gemdat=version("gemdat"),
        case=case,
        dimension="xyz" if na else "xy",
        seed=42,
        start_ps=1 if na else 3,
        dt_count=len(obj.dt.values),
        samples=d.size,
        mean_cm2_s=float(np.mean(d)),
        sd_cm2_s=float(np.std(d, ddof=1)),
        tutorial_only=True,
        physical_interpretation_supported=False if na else None,
    )
    if not na:
        report["direct_xy_max_error_A2"] = verify_xy(obj)
        report["documentation_mean_cm2_s"] = 1.17e-5
        report["relative_difference"] = float(np.mean(d) / 1.17e-5 - 1)
    print(report)
    (ROOT / f"kinisi-{case}.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("case", choices=["Na", "Li"])
    run(parser.parse_args().case)
