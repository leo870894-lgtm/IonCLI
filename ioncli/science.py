"""Validate inputs before applying the archived exploratory MSD estimator."""

import io
import math
import re

import numpy as np

from . import Issue, need
from .fit import diagnose


def load_array(data):
    if not data.startswith(b"\x93NUMPY"):
        raise Issue("EXPECTED_NPY")
    try:
        x = np.load(io.BytesIO(data), allow_pickle=False)
    except (EOFError, ValueError, TypeError, OverflowError, OSError) as exc:
        raise Issue("INVALID_NPY") from exc
    if x.ndim != 3 or x.shape[-1] != 3 or x.dtype.kind not in "fiu":
        raise Issue("EXPECTED_REAL_FRAMES_PARTICLES_XYZ")
    if not x.shape[1]:
        raise Issue("EMPTY_SELECTION")
    if not x.shape[0]:
        raise Issue("EMPTY_TRAJECTORY")
    if not np.isfinite(x).all():
        raise Issue("NONFINITE_COORDINATES")
    return x.astype(np.float64, copy=False)


def positive(value, reason):
    if type(value) not in (float, int) or not math.isfinite(value) or value <= 0:
        need(reason)
    return float(value)


def parse_dt(text):
    """Parse one explicit frame interval. Bare numbers belong to --dt-ps."""
    match = re.fullmatch(
        r"\s*([+-]?(?:\d+\.?\d*|\.\d+)(?:e[+-]?\d+)?)\s*(fs|ps|ns)\s*", text.lower()
    )
    if not match:
        need("INVALID_FRAME_DT", expected="number followed by fs, ps or ns")
    scale = {"fs": 0.001, "ps": 1.0, "ns": 1000.0}[match[2]]
    return positive(float(match[1]) * scale, "INVALID_FRAME_DT")


def unit(value):
    if not isinstance(value, str):
        need("INVALID_LENGTH_UNIT")
    value = value.strip().lower()
    if value in ("angstrom", "å", "a"):
        return "angstrom"
    if value == "nm":
        return value
    need("INVALID_LENGTH_UNIT", expected=["angstrom", "nm"])


def validate_metadata(meta, digest):
    allowed = {
        "trajectory_sha256",
        "source",
        "step_fs",
        "save_every",
        "frame_dt_ps",
        "timestamps_ps",
        "length_unit",
        "coordinates",
        "cell",
    }
    if not isinstance(meta, dict) or set(meta) - allowed:
        need("INVALID_METADATA_FIELDS", allowed=sorted(allowed))
    if meta.get("trajectory_sha256") != digest:
        need("TRAJECTORY_HASH_MISMATCH", expected_sha256=digest)
    if any(v is None for v in meta.values()):
        need("NULL_METADATA_FIELD")


def resolve(frames, meta, timing, *, dt, length, coordinates, legacy=False, box=None):
    """Populate timing even for conflicts, so inspection explains the decision."""
    if dt is not None:
        timing["user"] = parse_dt(dt)
    if "frame_dt_ps" in meta:
        timing["metadata"] = positive(meta["frame_dt_ps"], "INVALID_FRAME_DT")
    if "step_fs" in meta or "save_every" in meta:
        step = positive(meta.get("step_fs"), "INVALID_STEP_FS")
        stride = meta.get("save_every")
        if type(stride) is not int or stride < 1:
            need("INVALID_SAVE_EVERY")
        timing["step_times_stride"] = positive(step * stride / 1000, "INVALID_FRAME_DT")
    if "timestamps_ps" in meta:
        times = meta["timestamps_ps"]
        if (
            not isinstance(times, list)
            or len(times) != frames
            or frames < 2
            or any(type(v) not in (int, float) or not math.isfinite(v) for v in times)
        ):
            need("INVALID_TIMESTAMPS")
        gaps = np.diff(np.asarray(times, dtype=float))
        if not np.all(np.isfinite(gaps)) or np.any(gaps <= 0):
            need("NON_INCREASING_TIMESTAMPS")
        if not np.allclose(gaps, gaps[0], rtol=1e-7, atol=0):
            need("NONUNIFORM_TIMESTAMPS")
        timing["timestamps"] = float(gaps.mean())
    if not timing:
        need("MISSING_FRAME_DT")
    frame = list(timing.values())[-1]
    if any(not math.isclose(t, frame, rel_tol=1e-7) for t in timing.values()):
        need("FRAME_DT_CONFLICT", frame_dt_ps=timing)

    supplied = unit(length) if length is not None else None
    recorded = unit(meta["length_unit"]) if "length_unit" in meta else None
    if supplied and recorded and supplied != recorded:
        need("LENGTH_UNIT_CONFLICT", user=supplied, metadata=recorded)
    units = supplied or recorded
    if not units and not legacy:
        need("MISSING_LENGTH_UNIT")
    if coordinates and "coordinates" in meta and coordinates != meta["coordinates"]:
        need("COORDINATE_CONFLICT")
    mode = coordinates or meta.get("coordinates")
    if mode is None and not legacy:
        need("MISSING_COORDINATE_CONVENTION")
    cell = meta.get("cell")
    if mode == "wrapped":
        if box is None and cell is None:
            need(
                "UNWRAPPED_COORDINATES_REQUIRED",
                alternative="Supply --box LX LY LZ or metadata.cell",
            )
        if box is not None:
            if not np.isfinite(box).all() or min(box) <= 0:
                need("INVALID_BOX")
            if cell is not None and not np.allclose(
                validate_cell(cell), np.diag(box), rtol=1e-8, atol=0
            ):
                need("CELL_CONFLICT")
            cell = np.diag(box).tolist()
        cell = validate_cell(cell).tolist()
    elif mode is not None and mode != "unwrapped":
        need("INVALID_COORDINATE_CONVENTION")
    elif cell is not None or box is not None:
        need("UNEXPECTED_CELL", expected="Supply a cell only for wrapped coordinates")

    warnings = []
    if set(timing) == {"user"}:
        warnings.append("FRAME_DT_UNVERIFIED")
    if not recorded:
        warnings.append("LENGTH_UNIT_UNVERIFIED")
    if "coordinates" not in meta:
        warnings.append("COORDINATES_UNVERIFIED")
    if not units:
        warnings.append("ASSUMED_ANGSTROM")
    if mode is None:
        warnings.append("ASSUMED_UNWRAPPED")
    if meta:
        warnings.append("METADATA_NOT_INDEPENDENTLY_VERIFIED")
    if mode == "wrapped":
        warnings.append("PBC_SAMPLING_ASSUMPTION")
    return dict(
        frame_dt_ps=frame,
        length_unit=units or "angstrom",
        coordinates=mode or "unwrapped",
        cell=cell,
        warnings=warnings,
    )


def validate_cell(value):
    """Limit image tracking to well-conditioned, near-orthogonal fixed cells."""
    try:
        if (
            not isinstance(value, list)
            or len(value) != 3
            or any(
                not isinstance(row, list)
                or len(row) != 3
                or any(type(item) not in (int, float) for item in row)
                for row in value
            )
        ):
            need("INVALID_CELL")
        cell = np.asarray(value, dtype=float)
        if not np.isfinite(cell).all() or np.linalg.det(cell) <= 0 or np.linalg.cond(cell) > 100:
            need("INVALID_CELL")
        unit_rows = cell / np.linalg.norm(cell, axis=1)[:, None]
        if np.max(np.abs(unit_rows @ unit_rows.T - np.eye(3))) > 0.05:
            need("SKEW_CELL_UNSUPPORTED")
        return cell
    except (ArithmeticError, np.linalg.LinAlgError):
        need("INVALID_CELL")


def unwrap(x, cell):
    """Track fractional image changes. Missing full-cell jumps cannot be inferred."""
    matrix = validate_cell(cell)
    fractional = x @ np.linalg.inv(matrix)
    delta = np.diff(fractional, axis=0)
    images = np.rint(delta)
    delta -= images
    maximum = float(np.max(np.abs(delta)))
    if maximum >= 0.45:
        need("AMBIGUOUS_PERIODIC_STEP", max_abs_fractional_step=maximum)
    positions = np.concatenate([fractional[:1], delta]).cumsum(axis=0) @ matrix
    return positions, dict(
        max_abs_fractional_step=maximum, corrected_components=int(np.count_nonzero(images))
    )


def analyze(x, settings):
    """Preserve the baseline's time origins, grid and primary fit window."""
    n = len(x)
    result = dict(
        status="rejected",
        D_cm2_s=None,
        alpha=None,
        fit_window_ps=None,
        warnings=settings["warnings"].copy(),
        uncertainty_cm2_s=None,
    )
    if n < 100:
        return dict(result, reason="INSUFFICIENT_FRAMES", minimum=100)
    with np.errstate(over="raise", invalid="raise", divide="raise"):
        if settings["coordinates"] == "wrapped":
            x, result["periodic"] = unwrap(x, settings["cell"])
        if settings["length_unit"] == "nm":
            x = 10 * x
        return diagnose(x, settings["frame_dt_ps"], result)
