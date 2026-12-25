import unittest
from io import BytesIO

import numpy as np

from ioncli import Issue, science
from ioncli.fit import describe_fit, msd_at, screen
from ioncli.xdatcar import read


class ScienceTests(unittest.TestCase):
    def test_perfect_line_with_offset_is_not_a_negative(self):
        t = np.linspace(1, 10, 20)
        fit = describe_fit(t, 0.32 * t + 1.5)
        self.assertAlmostEqual(fit["r2"], 1)
        self.assertLess(fit["alpha"], 0.8)
        self.assertEqual(
            screen(fit, [fit, fit])[:2], ("needs_review", "INTERCEPT_ALPHA_DISAGREEMENT")
        )

    def test_window_instability(self):
        t = np.linspace(1, 10, 20)
        fit = describe_fit(t, 2 * t)
        other = describe_fit(t, t)
        self.assertEqual(screen(fit, [fit, fit])[0], "provisional")
        self.assertEqual(screen(fit, [fit, other])[1], "WINDOW_SENSITIVE")
        self.assertEqual(screen(fit, [fit, None])[0], "needs_review")

    def test_chunked_msd(self):
        x = np.random.default_rng(7).normal(size=(720, 512, 3))
        expected = np.mean(np.sum((x[4:] - x[:-4]) ** 2, axis=2))
        self.assertAlmostEqual(msd_at(x, 4), expected)

    def test_unwrap_both_directions(self):
        cell = [[10, 0, 0], [0.2, 11, 0], [0, 0, 12]]
        frac = np.array([[[0.99, 0.02, 0.1]], [[0.02, 0.98, 0.12]], [[0.05, 0.94, 0.18]]])
        x, stats = science.unwrap(frac @ cell, cell)
        self.assertEqual(stats["corrected_components"], 2)
        np.testing.assert_allclose(x[-1] - x[0], np.array([[0.06, -0.08, 0.08]]) @ cell)

    def test_reject_ambiguous_and_bad_cells(self):
        with self.assertRaisesRegex(Issue, "AMBIGUOUS_PERIODIC_STEP"):
            science.unwrap(np.array([[[0.0, 0, 0]], [[0.49, 0, 0]]]), np.eye(3).tolist())
        for bad in (
            [[1, 0, 0], [0, 1, 0], [1, 1, 0]],
            [[1, 0, 0], [0.6, 1, 0], [0, 0, 1]],
            [[1, 2]],
        ):
            with self.assertRaises(Issue):
                science.validate_cell(bad)

    def test_xdatcar_errors(self):
        sample = b"fixed\n1\n1 0 0\n0 1 0\n0 0 1\nLi\n1\nDirect configuration= 1\n0 0 0\n"
        for raw, species, reason in [
            (sample, "Na", "UNKNOWN_SPECIES"),
            (sample, None, "MISSING_SPECIES"),
            (sample + sample, "Li", "EXPECTED_FIXED_CELL_DIRECT_FRAME"),
            (sample + b"Direct configuration= 3\n0 0 0", "Li", "NONCONSECUTIVE_CONFIGURATIONS"),
            (sample + b"Direct configuration= 2\n", "Li", "INVALID_XDATCAR"),
        ]:
            with self.assertRaisesRegex(Issue, reason):
                read(raw, species)

    def settings(self, meta=None, dt="0.1 ps"):
        return science.resolve(
            120, meta or {}, {}, dt=dt, length="angstrom", coordinates="unwrapped"
        )

    def test_scale(self):
        for text in ("100 fs", ".1ps", "1e-4 ns"):
            self.assertAlmostEqual(science.parse_dt(text), 0.1)
        for bad in ("2", "1 s", "1e999 ps", "0 fs", "-0.1 ps", "nan ps"):
            with self.assertRaises(Issue):
                science.parse_dt(bad)

    def test_timing(self):
        meta = dict(step_fs=2, save_every=50, timestamps_ps=[0.1 * i for i in range(120)])
        self.assertAlmostEqual(self.settings(meta)["frame_dt_ps"], 0.1)
        with self.assertRaisesRegex(Issue, "FRAME_DT_CONFLICT"):
            self.settings(meta, "1 ps")
        meta["timestamps_ps"][-1] += 0.01
        with self.assertRaisesRegex(Issue, "NONUNIFORM_TIMESTAMPS"):
            self.settings(meta)

    def test_invalid_timing_records(self):
        for meta in (
            dict(step_fs=2),
            dict(save_every=0, step_fs=1),
            dict(step_fs=True, save_every=100),
            dict(timestamps_ps=[0] * 120),
            dict(timestamps_ps=[0, 1]),
            dict(frame_dt_ps=-1),
        ):
            with self.assertRaises(Issue):
                self.settings(meta)

    def test_conflicts(self):
        with self.assertRaisesRegex(Issue, "LENGTH_UNIT_CONFLICT"):
            self.settings({"length_unit": "nm"})
        with self.assertRaisesRegex(Issue, "COORDINATE_CONFLICT"):
            self.settings({"coordinates": "wrapped"})

    def test_read_invalid_arrays(self):
        for arr in (
            np.zeros((100, 1)),
            np.full((100, 1, 3), np.inf),
            np.zeros((100, 1, 3), dtype=object),
            np.zeros((0, 1, 3)),
        ):
            buf = BytesIO()
            np.save(buf, arr)
            with self.assertRaises(Issue):
                science.load_array(buf.getvalue())

    def test_motion(self):
        rng = np.random.default_rng(42)
        ballistic = np.arange(300)[:, None, None] * np.ones((1, 4, 3))
        for x in (ballistic, rng.normal(size=(300, 64, 3)), ballistic[:50]):
            result = science.analyze(x, self.settings())
            self.assertEqual(result["status"], "rejected")
            self.assertIsNone(result["D_cm2_s"])
        self.assertAlmostEqual(science.analyze(ballistic, self.settings())["alpha"], 2)
