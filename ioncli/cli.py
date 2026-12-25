"""Agent-facing, exploratory self-diffusion CLI."""

import argparse
import io
import json
import sys
from pathlib import Path

import numpy as np

from . import VERSION, Issue, evidence, need, science, xdatcar


class Parser(argparse.ArgumentParser):
    def error(self, message):
        need("INVALID_ARGUMENTS", message=message)


class Once(argparse.Action):
    """A second declaration must not silently override the first."""

    def __call__(self, parser, namespace, values, option_string=None):
        if getattr(namespace, self.dest, None) is not None:
            need("DUPLICATE_ARGUMENT", argument=option_string)
        setattr(namespace, self.dest, values)


def parse(argv):
    legacy = bool(
        argv
        and not argv[0].startswith("-")
        and argv[0] not in ("capabilities", "diffusion", "inspect")
        and argv[0].lower().endswith(".npy")
    )
    parser = Parser(
        prog="ioncli",
        allow_abbrev=False,
        description="Check 3D self-diffusion estimates and retain the evidence.",
    )
    parser.add_argument("--version", action="version", version="%(prog)s " + VERSION)
    commands = parser.add_subparsers(dest="command", required=True)
    commands.add_parser("capabilities", help="Describe inputs, commands and limitations")
    demo = commands.add_parser("demo", help="Analyze a seeded synthetic random walk")
    demo.set_defaults(
        trajectory=None,
        dt_ps=None,
        frame_dt=None,
        length_unit=None,
        coordinates=None,
        box=None,
        metadata=None,
        format="npy",
        species=None,
    )
    diffusion = commands.add_parser(
        "diffusion", allow_abbrev=False, help="Analyze NPY or fixed-cell XDATCAR"
    )
    diffusion.add_argument("trajectory", type=Path)
    diffusion.add_argument("--format", action=Once, choices=["npy", "xdatcar"])
    diffusion.add_argument("--species", action=Once, help="Element to select from XDATCAR, e.g. Li")
    time = diffusion.add_mutually_exclusive_group()
    time.add_argument("--dt-ps", action=Once)
    time.add_argument("--frame-dt", action=Once, help='Frame interval, e.g. "100 fs"')
    diffusion.add_argument("--length-unit", action=Once, help="angstrom or nm")
    diffusion.add_argument("--coordinates", action=Once, choices=["unwrapped", "wrapped"])
    diffusion.add_argument(
        "--box",
        nargs=3,
        type=float,
        action=Once,
        metavar=("LX", "LY", "LZ"),
        help="Fixed orthorhombic lengths in input units for wrapped Cartesian data",
    )
    diffusion.add_argument(
        "--metadata", type=Path, action=Once, help="Trajectory-bound JSON record"
    )
    for command in (demo, diffusion):
        command.add_argument(
            "--artifact", type=Path, action=Once, help="Optional new full JSON export"
        )
        command.add_argument("--full", action="store_true")
    inspect = commands.add_parser(
        "inspect", allow_abbrev=False, help="Verify and read a stored run"
    )
    inspect.add_argument("run")
    inspect.add_argument(
        "--field",
        default="summary",
        choices=["summary", "input", "timing", "curve", "diagnostics", "versions", "full"],
    )
    for command in (demo, diffusion, inspect):
        command.add_argument("--runs", default=Path("runs"), type=Path)
    args = parser.parse_args(["diffusion", *argv] if legacy else argv)
    args.legacy = legacy
    return args


def read_metadata(path):
    def unique(pairs):
        result = dict(pairs)
        if len(result) != len(pairs):
            need("DUPLICATE_METADATA_FIELD")
        return result

    try:
        meta = json.loads(path.read_bytes(), object_pairs_hook=unique)
        evidence.encode(meta)  # Reject NaN and infinities, including numeric overflow.
        return meta
    except (ValueError, RecursionError, UnicodeError) as exc:
        raise Issue("INVALID_METADATA_JSON") from exc


def compute(args):
    demo = args.command == "demo"
    if args.box and not np.isfinite(args.box).all():
        need("INVALID_BOX")
    if demo:
        buffer = io.BytesIO()
        rng = np.random.default_rng(42)
        steps = rng.normal(0, np.sqrt(0.002), (1000, 128, 3))
        np.save(buffer, np.cumsum(steps, axis=0))
        raw = buffer.getvalue()
    else:
        raw = args.trajectory.read_bytes()
    sha = evidence.digest(raw)
    dt = args.frame_dt if args.dt_ps is None else args.dt_ps + " ps"
    inputs = dict(
        file="synthetic-demo.npy" if demo else args.trajectory.name,
        format=args.format or "npy",
        species=args.species,
        sha256=sha,
        legacy=args.legacy,
        declarations=dict(
            frame_dt=dt, length_unit=args.length_unit, coordinates=args.coordinates, box=args.box
        ),
    )
    timing = {}
    try:
        if args.format == "xdatcar":
            x, cell = xdatcar.read(raw, args.species)
        else:
            if args.species:
                need("SPECIES_REQUIRES_XDATCAR")
            x = science.load_array(raw)
        del raw
        inputs["shape"] = list(x.shape)
        meta = {}
        if demo:
            meta = dict(
                trajectory_sha256=sha,
                source="Synthetic Brownian walk, seed 42",
                frame_dt_ps=0.1,
                length_unit="angstrom",
                coordinates="unwrapped",
            )
            inputs["metadata"] = meta
        elif args.metadata is not None:
            meta = read_metadata(args.metadata)
            inputs["metadata"] = meta
            science.validate_metadata(meta, sha)
        if args.format == "xdatcar":
            if "cell" in meta and not np.allclose(
                science.validate_cell(meta["cell"]), cell, rtol=1e-8, atol=0
            ):
                need("CELL_CONFLICT")
            if "length_unit" in meta and science.unit(meta["length_unit"]) != "angstrom":
                need("LENGTH_UNIT_CONFLICT")
            if meta.get("coordinates", "wrapped") != "wrapped":
                need("COORDINATE_CONFLICT")
            inputs["header"] = dict(length_unit="angstrom", coordinates="wrapped", cell=cell)
            meta = {**meta, **inputs["header"]}
        settings = science.resolve(
            len(x),
            meta,
            timing,
            dt=dt,
            length=args.length_unit,
            coordinates=args.coordinates,
            legacy=args.legacy,
            box=args.box,
        )
        if demo:
            settings["warnings"] = ["SYNTHETIC_DEMO"]
        inputs["normalized"] = settings
        result = science.analyze(x, settings)
    except Issue as exc:
        result = exc.result
    except (ArithmeticError, np.linalg.LinAlgError) as exc:
        result = Issue("NUMERICAL_ERROR", detail=type(exc).__name__).result
    record = dict(
        result,
        input=inputs,
        timing={"frame_dt_ps": timing},
        versions=dict(ioncli=VERSION, numpy=np.__version__, python=sys.version.split()[0]),
    )
    try:
        saved = evidence.save(args.runs, record)
    except OSError as exc:
        raise Issue("EVIDENCE_WRITE_FAILED", detail=type(exc).__name__) from exc
    if args.artifact and result["status"] in ("provisional", "rejected", "needs_review"):
        evidence.export(args.artifact, saved)
    return saved if args.full else evidence.brief(saved)


def main(argv=None):
    inspected = False
    try:
        args = parse(sys.argv[1:] if argv is None else argv)
        if args.command == "capabilities":
            result = dict(
                version=VERSION,
                commands=["demo", "diffusion", "inspect"],
                input="Cartesian NPY [frames, selected particles, 3] or --format xdatcar --species Li, uniform time",
                statuses=["provisional", "needs_review", "rejected", "needs_input", "error"],
                inspect_fields=[
                    "summary",
                    "timing",
                    "input",
                    "diagnostics",
                    "curve",
                    "versions",
                    "full",
                ],
                example='diffusion demo.npy --frame-dt "100 fs" --length-unit angstrom --coordinates unwrapped',
                limitations=[
                    "heuristic fit",
                    "fixed near-orthogonal cell only",
                    "no uncertainty estimate",
                ],
            )
        elif args.command == "inspect":
            result = evidence.inspect(args.runs, args.run, args.field)
            inspected = True
        else:
            result = compute(args)
    except Issue as exc:
        result = exc.result
    except OSError as exc:
        result = Issue("INPUT_READ_FAILED", detail=type(exc).__name__).result
    except (ValueError, OverflowError, RecursionError) as exc:
        result = Issue("INVALID_DATA", detail=type(exc).__name__).result
    print(evidence.encode(result).decode("ascii"))
    # Successfully reading an earlier failure is itself a successful inspection.
    if inspected:
        return 0
    return {"needs_input": 2, "error": 1}.get(result.get("status"), 0)


if __name__ == "__main__":
    raise SystemExit(main())
