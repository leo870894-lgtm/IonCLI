"""Pinned GEMDAT samples only. No pickle deserialization, no archive extraction to arbitrary paths."""

import hashlib
import os
import pickletools
import subprocess
import tarfile
import xml.etree.ElementTree as ET
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
DATA = Path(os.environ.get("IONCLI_VALIDATION_DATA", ROOT / "local" / "data"))
REV = "d1feb6373bba5af259b8bf87a0d70815a17b43dc"
BASE = f"https://raw.githubusercontent.com/GEMDAT-repos/test_data/{REV}/"
SAMPLES = {
    "na.cache": (
        "na3sbs4/vasprun.xml.a45e320a.cache",
        "632901c1b4e95aa9a8a2fd8f00462247274c7a5d82a15595c6983d9f53f3762d",
    ),
    "gemdat.bz2": (
        "short_simulation/vasprun.xml.bz2",
        "c6e7f4f5a4eeeac5682ef1ab9e377a24783da4d445724ca636895e3e31fe8052",
    ),
}
XML_SHA = "c2ae66b43d5512d51219730ce4831ad132c27c9cc2bcfaa02e4525cc9e50cf4c"


def sha(path):
    with path.open("rb") as fh:
        return hashlib.file_digest(fh, "sha256").hexdigest()


def obtain(name):
    DATA.mkdir(exist_ok=True, parents=True)
    path = DATA / name
    url, expected = SAMPLES[name]
    if not path.exists():
        tmp = path.with_suffix(".partial")
        for prefix in (BASE, BASE.replace(REV, "main")):
            download = subprocess.run(
                [
                    "curl",
                    "-fsSL",
                    "--max-time",
                    "180",
                    "--proto",
                    "=https",
                    "-o",
                    str(tmp),
                    prefix + url,
                ]
            )
            if not download.returncode and sha(tmp) == expected:
                tmp.replace(path)
                break
    if not path.is_file() or sha(path) != expected:
        raise ValueError(f"Missing or changed reference file: {name}")
    return path


def sodium():
    # The indices are specific to the exact SHA-256 above. Inspect literals only.
    ops = [
        True if opcode.name == "NEWTRUE" else False if opcode.name == "NEWFALSE" else value
        for opcode, value, _ in pickletools.genops(obtain("na.cache").read_bytes())
    ]
    if (
        ops[287:290] != [25000, 126, 3]
        or ops[111] is not False
        or ops[83] is not True
        or [ops[i] for i in (123, 175, 195, 203)] != ["Na", "Sb", "W", "S"]
    ):
        raise ValueError("Unexpected tutorial snapshot")
    cell = np.frombuffer(ops[76], "<f8").reshape(3, 3)
    coords = np.frombuffer(ops[294], "<f8").reshape(25000, 126, 3)
    np.testing.assert_array_equal(coords[0], np.frombuffer(ops[104], "<f8").reshape(126, 3))
    species = ["Na"] * 46 + ["Sb"] * 14 + ["W"] * 2 + ["S"] * 64
    return coords, cell, species, ops[302] * 1e12, ops[50366]


def lithium():
    path = DATA / "vasprun.xml"
    if not path.exists():
        with tarfile.open(obtain("gemdat.bz2")) as archive:
            member = archive.getmember("vasprun.xml")
            if not member.isfile() or member.size != 159887454:
                raise ValueError("Unexpected member")
            path.write_bytes(archive.extractfile(member).read())
    if sha(path) != XML_SHA:
        raise ValueError("Unexpected VASP file")
    frames, cells = [], []
    for _, elem in ET.iterparse(path, events=["end"]):
        if elem.tag == "incar":
            params = {item.get("name"): item.text for item in elem}
        elif elem.tag == "atominfo":
            species = [
                node[0].text.strip() for node in elem.findall("./array[@name='atoms']/set/rc")
            ]
        elif elem.tag == "calculation":

            def rows(key):
                return [[float(v) for v in item.text.split()] for item in elem.findall(key)]

            frames.append(rows("./structure/varray[@name='positions']/v"))
            cells.append(rows("./structure/crystal/varray[@name='basis']/v"))
            elem.clear()
    if len(frames) != 5000 or species.count("Li") != 48 or int(params["NBLOCK"]) != 1:
        raise ValueError("Unexpected simulation layout")
    if not np.allclose(cells, cells[0], rtol=0, atol=1e-8):
        raise ValueError("Variable cell not supported")
    return (
        np.asarray(frames),
        np.array(cells[0]),
        species,
        float(params["POTIM"]) / 1000,
        float(params["TEBEG"]),
    )


def unwrap(frac, cell):
    """Consecutive shortest fractional increments for these two near-orthogonal fixed cells."""
    delta = np.diff(frac, axis=0)
    jumps = np.rint(delta)
    delta -= jumps
    max_step = float(np.max(np.abs(delta)))
    if max_step >= 0.45:
        raise ValueError("Ambiguous image near half-cell")
    xyz = np.concatenate([frac[:1], delta]).cumsum(axis=0) @ cell
    return xyz, {"wrapped_components": int(np.count_nonzero(jumps)), "max_abs_step_frac": max_step}
