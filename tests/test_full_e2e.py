import gzip
import json
import os
import shutil
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
EXAMPLES = ROOT / "examples"
REFERENCE = json.loads((EXAMPLES / "result.json").read_bytes())
CLI = [sys.executable, "-B", str(ROOT / "ioncli.py")]
if os.environ.get("IONCLI_INSTALLED"):
    command = shutil.which("ioncli")
    if not command:
        raise RuntimeError("IONCLI_INSTALLED requires an installed ioncli executable")
    CLI = [command]
META = ["--metadata", str(EXAMPLES / "demo.meta.json")]


class CliTests(unittest.TestCase):
    def test_demo_diagnostics(self):
        summary = self.call("demo")
        self.assertEqual(summary["status"], "provisional")
        self.assertIn("SYNTHETIC_DEMO", summary["warnings"])
        self.assertNotIn("diagnostics", summary)
        d = self.call("inspect", summary["run"], "--field", "diagnostics")["diagnostics"]
        self.assertEqual(len(d["sensitivity"]), 2)
        self.assertAlmostEqual(d["primary"]["slope_A2_ps"] / 6 * 1e-4, summary["D_cm2_s"])
        self.assertLess(d["relative_slope_range"], 0.2)

    def test_wrapped_npy(self):
        x = np.load(self.dir / "demo.npy")
        np.save(self.dir / "box.npy", np.mod(x, 5))
        body = self.call(
            "diffusion",
            "box.npy",
            "--length-unit",
            "angstrom",
            "--coordinates",
            "wrapped",
            "--box",
            "5",
            "5",
            "5",
            "--dt-ps",
            ".1",
            "--full",
        )
        self.curve(body)
        self.assertGreater(body["periodic"]["corrected_components"], 0)

    def test_gzip_xdatcar(self):
        points = np.load(self.dir / "demo.npy")[:, :2, :]
        lines = ["fixed", "2", "5 0 0", "0 5 0", "0 0 5", "O Li", "1 2"]
        for i, frame in enumerate(points):
            lines.extend([f"Direct configuration= {i + 1}", "0 0 0"])
            lines.extend(" ".join(map(str, row)) for row in np.mod(frame / 10, 1))
        (self.dir / "XDATCAR.gz").write_bytes(gzip.compress("\n".join(lines).encode()))
        cmd = ["diffusion", "XDATCAR.gz", "--format", "xdatcar", "--species", "Li", "--dt-ps", ".1"]
        body = self.call(*cmd, "--full")
        self.assertEqual(body["input"]["shape"], [1000, 2, 3])
        for t, msd in zip(body["lags_ps"], body["msd_A2"]):
            k = round(t / 0.1)
            self.assertAlmostEqual(msd, np.sum((points[k:] - points[:-k]) ** 2, axis=2).mean())
        self.assertEqual(
            self.call(*cmd, "--length-unit", "nm", code=2)["reason"], "LENGTH_UNIT_CONFLICT"
        )

    def test_old_or_incomplete_diagnostics(self):
        np.save(self.dir / "short.npy", np.zeros((50, 2, 3)))
        res = self.call("short.npy", "--dt-ps", "1")
        self.assertEqual(res["reason"], "INSUFFICIENT_FRAMES")
        self.assertEqual(
            self.call("inspect", res["run"], "--field", "diagnostics", code=1)["reason"],
            "FIELD_UNAVAILABLE",
        )

    def test_malformed_trajectory(self):
        (self.dir / "invalid.npy").write_bytes(b"\x93NUMPY")
        self.assertEqual(self.call("invalid.npy", "--dt-ps", "1", code=1)["reason"], "INVALID_NPY")
        self.assertEqual(
            self.call("demo.npy", "--box", "nan", "1", "1", code=2)["reason"], "INVALID_BOX"
        )

    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.dir = Path(temp.name)
        shutil.copyfile(EXAMPLES / "demo.npy", self.dir / "demo.npy")

    def start(self, *args):
        return subprocess.Popen(
            [*CLI, *args],
            cwd=self.dir,
            stdout=subprocess.PIPE,
            stderr=subprocess.PIPE,
            stdin=subprocess.DEVNULL,
        )

    def read(self, proc, expected):
        out, err = proc.communicate(timeout=30)
        self.assertIn(proc.returncode, expected, (out, err))
        self.assertEqual(err, b"")
        self.assertEqual(len(out.splitlines()), 1)
        return json.loads(out)

    def call(self, *args, code=0):
        return self.read(self.start(*args), [code])

    def curve(self, result):
        for name in ("msd_A2", "lags_ps"):
            np.testing.assert_allclose(result[name], REFERENCE[name], rtol=1e-10, atol=0)
        self.assertEqual(len(result["msd_A2"]), 38)

    def test_A01_baseline(self):
        body = self.call("demo.npy", "--dt-ps", ".1", "--artifact", "out.json")
        self.assertEqual(body["status"], "provisional")
        for key in ("D_cm2_s", "alpha"):
            self.assertAlmostEqual(body[key] / REFERENCE[key], 1, places=10)
        self.assertNotIn("msd_A2", body)
        self.assertIn("UNCERTAINTY_NOT_ESTIMATED", body["warnings"])
        self.curve(json.loads((self.dir / "out.json").read_bytes()))

    def test_A02_full(self):
        body = self.call("demo.npy", "--dt-ps", ".1", "--artifact", "out.json", "--full")
        self.assertEqual(body, json.loads((self.dir / "out.json").read_bytes()))
        self.assertEqual(body, self.call("inspect", body["run"], "--field", "full"))
        self.curve(body)

    def unverified(self, name, dt, ratio):
        if name == "nm.npy":
            np.save(self.dir / name, np.load(self.dir / "demo.npy") / 10)
        body = self.call(name, "--dt-ps", dt)
        self.assertIn("FRAME_DT_UNVERIFIED", body["warnings"])
        self.assertIn("LENGTH_UNIT_UNVERIFIED", body["warnings"])
        self.assertAlmostEqual(body["D_cm2_s"] / REFERENCE["D_cm2_s"], ratio, places=10)

    def test_A03_time(self):
        self.unverified("demo.npy", "1", 0.1)

    def test_A04_length(self):
        self.unverified("nm.npy", ".1", 0.01)

    def test_A05_cancel(self):
        self.unverified("nm.npy", ".001", 1)

    def test_A06_exclusive_export(self):
        processes = [
            self.start("demo.npy", "--dt-ps", dt, "--artifact", "shared.json") for dt in (".1", "1")
        ]
        results = [self.read(proc, [0, 1]) for proc in processes]
        self.assertEqual(sorted(proc.returncode for proc in processes), [0, 1])
        (success,) = [r for r in results if r["status"] == "provisional"]
        (error,) = [r for r in results if r["status"] == "error"]
        self.assertEqual(error["reason"], "EXPORT_EXISTS")
        self.assertNotEqual(success["run"], error["run"])
        self.assertEqual(json.loads((self.dir / "shared.json").read_bytes())["run"], success["run"])
        self.assertEqual(self.call("inspect", success["run"]), success)
        self.assertNotEqual(self.call("inspect", error["run"])["D_cm2_s"], success["D_cm2_s"])

    def test_A07_missing(self):
        self.assertEqual(self.call("demo.npy", code=2)["reason"], "MISSING_FRAME_DT")
        self.assertEqual(self.call("diffusion", code=2)["reason"], "INVALID_ARGUMENTS")

    def test_A08_negative(self):
        self.assertEqual(
            self.call("demo.npy", "--dt-ps", "-1", code=2)["reason"], "INVALID_FRAME_DT"
        )

    def test_A09_static(self):
        np.save(self.dir / "static.npy", np.zeros((120, 2, 3)))
        body = self.call("static.npy", "--dt-ps", "1")
        self.assertEqual(body["status"], "rejected")
        self.assertIsNone(body["D_cm2_s"])

    def test_A10_empty(self):
        np.save(self.dir / "empty.npy", np.empty((120, 0, 3)))
        body = self.call("empty.npy", "--dt-ps", "1", code=1)
        self.assertEqual(body["reason"], "EMPTY_SELECTION")

    def test_A11_write(self):
        self.call("demo.npy", "--dt-ps", ".1", "--artifact", "absent/output.json")
        self.assertTrue((self.dir / "absent/output.json").is_file())
        body = self.call("demo.npy", "--dt-ps", ".1", "--artifact", "demo.npy/x", code=1)
        self.assertEqual(body["reason"], "EXPORT_FAILED")

    def test_explicit_nm_fs(self):
        np.save(self.dir / "nm.npy", np.load(self.dir / "demo.npy") / 10)
        body = self.call(
            "diffusion",
            "nm.npy",
            "--length-unit",
            "nm",
            "--frame-dt",
            "100 fs",
            "--coordinates",
            "unwrapped",
            "--full",
        )
        self.curve(body)
        self.assertAlmostEqual(body["D_cm2_s"] / REFERENCE["D_cm2_s"], 1, places=10)

    def test_requires_declarations(self):
        cmd = ["diffusion", "demo.npy", "--dt-ps", "0.1"]
        self.assertEqual(self.call(*cmd, code=2)["reason"], "MISSING_LENGTH_UNIT")
        cmd += ["--length-unit", "angstrom"]
        self.assertEqual(self.call(*cmd, code=2)["reason"], "MISSING_COORDINATE_CONVENTION")
        self.assertEqual(
            self.call(*cmd, "--coordinates", "wrapped", code=2)["reason"],
            "UNWRAPPED_COORDINATES_REQUIRED",
        )

    def test_conflict(self):
        body = self.call("diffusion", "demo.npy", *META, "--dt-ps", "1", code=2)
        self.assertEqual(body["reason"], "FRAME_DT_CONFLICT")
        self.assertIsNone(body["D_cm2_s"])
        self.assertEqual(body["frame_dt_ps"], {"step_times_stride": 0.1, "user": 1})
        self.assertEqual(
            self.call("inspect", body["run"], "--field", "timing")["timing"]["frame_dt_ps"],
            body["frame_dt_ps"],
        )
        self.assertEqual(self.call("inspect", body["run"]), body)

    def test_different_input(self):
        np.save(self.dir / "other.npy", np.ones((120, 1, 3)))
        body = self.call("diffusion", "other.npy", *META, code=2)
        self.assertEqual(body["reason"], "TRAJECTORY_HASH_MISMATCH")

    def test_inspect_and_tamper(self):
        body = self.call("diffusion", "demo.npy", *META)
        (self.dir / "demo.npy").unlink()
        cmd = ["inspect", body["run"]]
        self.curve(self.call(*cmd, "--field", "curve"))
        result = self.dir / body["artifact"]
        result.write_text("{}")
        self.assertEqual(self.call(*cmd, code=1)["reason"], "RESULT_MISMATCH")
        manifest = self.dir / body["evidence"]
        manifest.write_text("{}")
        self.assertEqual(self.call(*cmd, code=1)["reason"], "MANIFEST_MISMATCH")
        manifest.unlink()
        self.assertEqual(self.call(*cmd, code=1)["reason"], "EVIDENCE_UNAVAILABLE")

    def test_discovery_and_invalid_run(self):
        self.assertIn("inspect", self.call("capabilities")["commands"])
        self.assertEqual(self.call("inspect", "../demo.npy", code=1)["reason"], "INVALID_RUN_ID")

    def test_no_silent_override(self):
        dup = self.call("demo.npy", "--dt-ps", "1", "--dt-ps", "0.1", code=2)
        self.assertEqual(dup["reason"], "DUPLICATE_ARGUMENT")
        (self.dir / "duplicate.json").write_text('{"step_fs":1,"step_fs":2}')
        body = self.call("diffusion", "demo.npy", "--metadata", "duplicate.json", code=2)
        self.assertEqual(body["reason"], "DUPLICATE_METADATA_FIELD")
