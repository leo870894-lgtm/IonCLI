"""Narrow XDATCAR reader: one fixed VASP 5+ header and consecutive Direct frames."""

import gzip
import io
import re
import zlib

import numpy as np

from . import Issue, need
from .science import validate_cell


def read(raw, species):
    if not species:
        need("MISSING_SPECIES")
    stream = io.BytesIO(raw)
    if raw.startswith(b"\x1f\x8b"):
        stream = gzip.GzipFile(fileobj=stream)
    try:
        with stream:
            return parse(stream, species)
    except (EOFError, OSError, StopIteration, ValueError, zlib.error) as exc:
        raise Issue("INVALID_XDATCAR") from exc


def parse(lines, species):
    next(lines)
    scale = float(next(lines))
    if not 0 < scale < np.inf:
        need("UNSUPPORTED_XDATCAR_SCALE")
    basis = [[float(v) * scale for v in next(lines).split()] for _ in range(3)]
    cell = validate_cell(basis)
    names = next(lines).decode("ascii").split()
    counts = [int(v) for v in next(lines).split()]
    if (
        not names
        or len(names) != len(counts)
        or min(counts) < 1
        or any(not re.fullmatch(r"[A-Z][a-z]?", name) for name in names)
    ):
        need("INVALID_SPECIES_HEADER")
    if species not in names:
        need("UNKNOWN_SPECIES", available=names)
    frames = []
    last = None
    for line in lines:
        if not line.strip():
            continue
        match = re.fullmatch(rb"Direct\s+configuration\s*=\s*(\d+)", line.strip())
        if not match:
            need("EXPECTED_FIXED_CELL_DIRECT_FRAME")
        number = int(match[1])
        if last is not None and number != last + 1:
            need("NONCONSECUTIVE_CONFIGURATIONS", previous=last, current=number)
        last = number
        selected = []
        for name, count in zip(names, counts):
            for _ in range(count):
                row = next(lines).split()
                if len(row) != 3:
                    raise Issue("INVALID_XDATCAR_ROW")
                if name == species:
                    selected.append([float(value) for value in row])
        frames.append(selected)
    if not frames:
        raise Issue("EMPTY_TRAJECTORY")
    frac = np.asarray(frames)
    if not np.isfinite(frac).all():
        raise Issue("NONFINITE_COORDINATES")
    return frac @ cell, basis
