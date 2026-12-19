"""Offline checks of the standalone HYREC-2 comparison."""
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np

from validation import hyrec_check as h


class TestHyrec(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.out = Path(__file__).resolve().parents[1] / "runs"
        cls.path = cls.out / "hyrec_samples.npz"
        cls.rec = h.Recombination(h.Background(h.get_parameters(h.SET)), helium_fraction=h.Y)
        cls.meta, cls.trace = h.load_samples(cls.path, cls.rec)

    def test_hyrec_input_format(self):
        p = self.rec.bg.params
        values = list(map(float, h.parameters(p).split()))
        self.assertAlmostEqual(values[2]*p.h**2, p.omega_b)
        self.assertAlmostEqual(values[3]*p.h**2, p.omega_b+p.omega_cdm)
        self.assertEqual(values[7:13], [1., 0.06, 0., 0., h.Y, p.N_eff])
        self.assertEqual(values[13:], [1, 1]+[0]*9+[1, 0])

    def test_source_pin_before_build(self):
        with tempfile.TemporaryDirectory() as d:
            name = next(iter(json.loads(h.MANIFEST.read_bytes())))
            (Path(d) / name).write_bytes(b"wrong input")
            with self.assertRaisesRegex(ValueError, "Wrong bytes"):
                h.build(Path(d), Path(d), "gcc", "FULL")

    def test_evidence_integrity_and_stock_driver(self):
        report = json.loads((self.out / "hyrec_check.json").read_bytes())
        self.assertEqual(report["samples_sha256"], h.digest(self.path.read_bytes()))
        self.assertEqual(report["source"], self.meta)
        self.assertLess(self.meta["runs"]["swift_native"]["stock_max_relative"], 6e-11)

    def test_reject_invalid_history(self):
        bad = self.trace["full_matched_half"].copy()
        bad[1, 200] = np.nan
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "bad.npz"
            traces = dict(self.trace, full_matched_half=bad)
            np.savez(path, z=h.Z, metadata=json.dumps(self.meta), **traces)
            with self.assertRaisesRegex(ValueError, "Invalid HYREC-2 samples"):
                h.load_samples(path, self.rec)

    def test_independent_quadrature(self):
        xe, _ = h.ours_on(self.rec, h.Z)
        projected = h.acoustic(self.rec, h.Z, xe)
        native = self.rec.acoustic_scales()
        for key in ("z_star", "z_drag"):
            self.assertAlmostEqual(projected[key], native[key], delta=2e-5)

    def test_half_step_and_coarse_output(self):
        full, half = (self.trace[key][0] for key in ("full_matched", "full_matched_half"))
        self.assertLess(np.max(np.abs(half[20:]/full[20:]-1)), 2e-6)
        central = h.acoustic(self.rec, h.Z, full)
        finer = h.acoustic(self.rec, h.Z, half)
        coarse = h.acoustic(self.rec, h.Z[::2], full[::2])
        for key in ("z_star", "z_drag"):
            self.assertAlmostEqual(central[key], finer[key], delta=6e-5)
            self.assertAlmostEqual(central[key], coarse[key], delta=4e-6)

    def test_signed_freeze_out_difference(self):
        relative = self.rec.x_e(20)/self.trace["full_matched"][0, 20] - 1
        self.assertAlmostEqual(relative, 0.008322, delta=1e-5)
