"""Tests of the sizes of the last neutral patches: the box in which light
ionizes the gas (validation/island_box.py), the solver's island_history, and
the stored evidence of validation/island_size_check.py
(runs/island_size_check.json)."""

import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.uv_background import UVBackground

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "island_size_check.json"


def _box():
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from validation import island_box
    return island_box


def _counted(eps=1.2e25, **kw):
    """One steady source per comoving volume, as in test_photon_count."""
    kw = {**dict(island_radius_cmpc=5.0, z_max=12.0, z_min=4.5, resolution=60, count_photons=True), **kw}
    return UVBackground(lambda z: [(eps, 2.0, 54.4)], lambda z: (1.0, 0.0), Background(), **kw)


# islands of one size, and islands that shrink below x = 0.3 (island_shrink)
ONE_SIZE = ((1e-3, 1.0, 1e-3, 1.0), (1.0, 1.0, 1.0, 1.0))
SHRINK = tuple((x, min(x / 0.3, 1.0) ** (1.0 / 3.0), x, 1.0) for x in (1e-3, 0.3, 1.0))
LIKE_THE_BOX = ((1e-3, 0.5, 6e-4, 1.0), (0.1, 1.0, 0.065, 0.93), (0.5, 1.3, 0.38, 0.68), (1.0, 6.0, 1.0, 0.2))


class Light(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.b = _box()
        import numpy as np
        cls.np = np

    def test_directions(self):
        np = self.np
        v = self.b.directions(24, np.random.default_rng(1))
        self.assertTrue(np.allclose((v ** 2).sum(axis=1), 1.0))
        self.assertTrue(np.allclose(v.mean(axis=0), 0.0, atol=0.02))
        self.assertTrue(np.allclose(v.T @ v / 24, np.eye(3) / 3.0, atol=0.03))

    def test_even_gas_has_the_light_of_its_sources(self):
        """Emission over opacity, when light has crossed many paths."""
        np, n = self.np, 24
        one = np.ones((n,) * 3, np.float32)
        j, got = self.b.shine(self.b.directions(8, np.random.default_rng(2)), 0.3 * one, 0.5 * one,
                              one < 0.0, cell=2.0, warm=3.0)
        self.assertTrue(np.allclose(j, 0.3 / (0.5 / 2.0), rtol=1e-3))
        self.assertEqual(float(got.sum()), 0.0)

    def test_no_photon_is_lost(self):
        """What a ray brings and what cells emit is absorbed, or leaves."""
        np, n = self.np, 16
        rng = np.random.default_rng(3)
        emitted, depth = (rng.random((n,) * 3).astype(np.float32) for _ in range(2))
        neutral = rng.random((n,) * 3) < 0.1
        emitted[neutral] = 0.0
        j, got = self.b.shine(np.array([[0.0, 0.0, 1.0]]), emitted, depth, neutral, 1.5, warm=6.0)
        taken = float((j * depth).sum()) / 1.5 + float(got.sum())
        self.assertAlmostEqual(taken / float(emitted.sum()), 1.0, delta=1e-4)

    def test_a_ball_absorbs_as_its_radius_says(self):
        """Light from all sides on an opaque ball of radius R: (3 / 4R) per volume."""
        np, n = self.np, 48
        g = np.arange(n) - n / 2 + 0.5
        for radius in (4.0, 7.0):
            ball = g[:, None, None] ** 2 + g[None, :, None] ** 2 + g[None, None, :] ** 2 < radius ** 2
            dark = np.zeros((n,) * 3, np.float32)
            j, got = self.b.shine(self.b.directions(48, np.random.default_rng(4)), dark, dark, ball,
                                  1.0, entering=1.0, warm=0.0)
            facing = float(got[ball].mean())
            self.assertAlmostEqual(0.75 / facing / radius, 1.0, delta=0.08)
            self.assertAlmostEqual(self.b.boundary_radius(ball, 1.0) / radius, 1.0, delta=0.08)

    def test_sizes_of_a_cube(self):
        np = self.np
        cube = np.zeros((20,) * 3, bool)
        cube[3:9, 5:11, 7:13] = True
        self.assertAlmostEqual(self.b.edge_distance(cube, 2.0), 6.0, places=9)
        # its faces lie along the grid, where only 2/3 of a surface is counted
        self.assertAlmostEqual(self.b.boundary_radius(cube, 2.0), 6.0 * 1.5, places=9)


class Box(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.b = _box()
        import numpy as np
        cls.np = np
        cls.k = np.logspace(-3, 1.5, 300)
        cls.power = cls.k / (1.0 + (cls.k / 0.015) ** 2) ** 1.8
        cls.power *= (0.4 / cls.b.spread(cls.k, cls.power, 4.0)) ** 2
        zs = np.linspace(4.0, 16.0, 40)
        H = lambda z: 2.2e-18 * math.sqrt(0.31 * (1.0 + z) ** 3 + 0.69)
        cls.model = cls.b.Model([dict(z=z, H=H(z), emitted=1.5e-16 * math.exp(-0.25 * (z - 6.0)),
                                      light=2e-15, clouds=0.03, answer=1.5) for z in zs], 1.08, 0.67)

    def test_density(self):
        """The spread of the cells is that of the power spectrum, and boxes with
        other cells hold the same large structures."""
        np, b = self.np, self.b
        fine = b.density_field(self.k, self.power, 200.0, 48, 5)
        coarse = b.density_field(self.k, self.power, 200.0, 24, 5, noise_cells=48)
        self.assertLess(abs(float(fine.mean())), 1e-5)
        # a cube against a ball of the same volume
        want = b.spread(self.k, self.power, 200.0 / 24 * (3.0 / (4.0 * math.pi)) ** (1.0 / 3.0))
        blocks = fine.reshape(24, 2, 24, 2, 24, 2).mean(axis=(1, 3, 5))
        self.assertAlmostEqual(float(blocks.std()) / want, 1.0, delta=0.15)
        large = [f.reshape(6, n, 6, n, 6, n).mean(axis=(1, 3, 5)).ravel() for f, n in ((fine, 8), (coarse, 4))]
        self.assertGreater(float(np.corrcoef(*large)[0, 1]), 0.95)
        with self.assertRaises(ValueError):
            b.density_field(self.k, self.power, 200.0, 48, 5, noise_cells=24)

    def test_halo_radius(self):
        """A billion suns in a billionth of the mass of 1000 radii."""
        r = self.b.halo_radius(1e9, 0.1430)
        self.assertAlmostEqual(4.0 / 3.0 * math.pi * r ** 3 * 0.1430 * 2.77536627e11, 1e9, delta=1.0)

    def test_even_box(self):
        """Without structure all cells are ionized together, when each atom had
        its photon."""
        b, m = self.b, self.model
        rows = b.run(m, b.Uniform(8), 40.0, rays=4)
        z, n, total = b.Z_START, 0.01, 0.0
        while total < m.per_atom:
            a = m.at(z - 0.5 * n)
            total += a["emitted"] * n / ((1.0 + z - 0.5 * n) * a["H"])
            z -= n
        self.assertAlmostEqual(rows[-1]["z"], z, delta=0.15)
        for r in rows[:-1]:
            self.assertAlmostEqual(r["x"], r["m"], places=5)

    def test_box_with_structure(self):
        """All photons are found again, dense gas is ionized first, and the
        table for the solver rises as it must."""
        np, b = self.np, self.b
        matter = b.Matter(b.density_field(self.k, self.power, 200.0, 32, 6), 0.9)
        rows = b.run(self.model, matter, 200.0, seed=6)
        found = sum(r["neutral"] + r["passed_on"] + r.get("clouds", 0.0) + r.get("in_flight", 0.0)
                    for r in rows) / sum(r["made"] for r in rows)
        self.assertAlmostEqual(found, 1.0, delta=0.03)
        x = [r["x"] for r in rows]
        self.assertTrue(all(a >= c for a, c in zip(x, x[1:])))
        for a, c in zip(rows, rows[1:]):                           # atoms fall by the photons taken
            dt = (a["z"] - c["z"]) / ((1.0 + a["z_mid"]) * self.model.at(a["z_mid"])["H"])
            self.assertAlmostEqual((a["m"] - c["m"]) * 1.08, a["neutral"] * dt, delta=1e-4)
        self.assertTrue(all(r["density_neutral"] < 1.0 for r in rows if r["x"] < 0.5 and "density_neutral" in r))
        levels = [v for v in b.X_LEVELS if v >= 0.01]
        r0, table = b.history([[b.at_level(rows, v) for v in levels]], levels)
        self.assertTrue(1.0 < r0 < 60.0)
        self.assertEqual((table[-1][0], table[-1][2]), (1.0, 1.0))
        _counted(z_max=6.0, z_min=5.5, resolution=20, island_history=table)       # is accepted
        self.assertIsNone(b.when(rows, 1e-9))
        self.assertGreater(b.when(rows, 0.5), b.when(rows, 0.05))

    def test_mean_of_two_tables(self):
        b = self.b
        r0, t = b.history([[(0.05, 4.0, 0.8), (0.4, 8.0, 0.4)], [(0.07, 12.0, 1.1), (0.4, 8.0, 0.6)]], (0.1, 0.5))
        self.assertAlmostEqual(r0, 6.0)
        self.assertEqual(tuple(round(v, 12) for v in t[0]), (0.1, 1.0, 0.06, 0.95))
        self.assertEqual(t[-1][:3], (1.0, t[1][1], 1.0))

    def test_answer_of_the_clouds(self):
        b = self.b
        self.assertAlmostEqual(float(b.cloud_factor(1.5, 2.0, 0.67)), max(1.5 * 2.0 ** -0.67, 1.0))
        self.assertEqual(float(b.cloud_factor(1.5, 1e-9, 0.67)), b.RESPONSE_MAX)
        self.assertEqual(float(b.cloud_factor(1.5, 1e9, 0.67)), 1.0)


class History(unittest.TestCase):
    def test_same_steps_as_the_older_options(self):
        """One size and shrinking islands as tables give the same steps."""
        for table, shrink in ((ONE_SIZE, None), (SHRINK, 0.3)):
            a = _counted(z_max=6.0, z_min=5.5, resolution=20, island_history=table)
            b = _counted(z_max=6.0, z_min=5.5, resolution=20, island_shrink=shrink)
            for x, used, ratio in ((0.8, 0.5, 0.4), (0.3, 0.2, 0.5), (0.2, 0.05, 1.5), (0.7, 0.2, 0.0)):
                self.assertAlmostEqual(a._neutral_step(x, used, ratio) / b._neutral_step(x, used, ratio),
                                       1.0, delta=1e-9)

    def test_steps_of_a_table(self):
        """dm/dN = -x / (x + ratio r / r(1)), beside many small steps."""
        u = _counted(z_max=6.0, z_min=5.5, resolution=20, island_history=LIKE_THE_BOX)
        for x0, used, ratio in ((0.9, 0.5, 0.4), (0.3, 0.2, 1.5)):
            n, x = 20000, x0
            for _ in range(n):
                def slope(v):
                    r, m, s, _ = u._history(v)
                    return -v / (v + ratio * r / 6.0) / (s * m / v)
                x += used / n * slope(x + 0.5 * used / n * slope(x))
            self.assertAlmostEqual(u._neutral_step(x0, used, ratio) / x, 1.0, delta=1e-4)

    def test_no_photon_is_lost(self):
        """Light on its way fills the open gas only."""
        u = _counted(island_history=LIKE_THE_BOX)

        def on_its_way(k):
            total = sum(j * w for j, w in zip(u.J[k], u.w["HI"]))
            q = 1.0 - u.x_HI(u.z[k])
            return 4.0 * math.pi * total * q * u._open(1.0 - q) / (
                6.62607015e-27 * 2.99792458e10 * u.n_H0 * (1.0 + u.z[k]) ** 3)
        for z in (9.0, 7.0, 6.5, 5.0):
            k = int(round(math.log1p(z) / u.dx))
            b = u.photon_budget(z)
            gain = b["emitted"] + b["returned"]
            spent = b["clouds_hydrogen"] + b["clouds_helium"] + b["neutral"] + b["redshifted"]
            growth = (on_its_way(k - 1) - on_its_way(k + 1)) / (2.0 * u.dx) * u.bg.H(1.0 / (1.0 + u.z[k]))
            self.assertAlmostEqual((spent + growth) / gain, 1.0, delta=0.02)

    def test_only_absorbed_photons_ionize(self):
        """The share of atoms, not of space, falls by the light taken."""
        u, total = _counted(island_history=LIKE_THE_BOX), 0.0
        last = (0.0, 1.0 / u.bg.H(1.0 / (1.0 + u.z[u.K])))
        for k in range(u.K - 1, u.k_min - 1, -1):
            z = u.z[k]
            rate, t = u.photon_budget(z)["neutral"], 1.0 / u.bg.H(1.0 / (1.0 + z))
            total += 0.5 * (rate + last[0]) * 0.5 * (t + last[1]) * u.dx
            last = (rate, t)
            if u.x_HI(z) < 0.4:
                break
        self.assertAlmostEqual(total / ((1.0 - u._history(u.x_HI(z))[1]) * (1.0 + u.chi)), 1.0, delta=0.02)

    def test_what_each_part_does(self):
        """Smaller islands go sooner, and so do islands of thin gas."""
        end = lambda t: _counted(island_history=t).z_neutral_end
        one = end(ONE_SIZE)
        self.assertGreater(end(((1e-3, 0.3, 1e-3, 1.0), (0.1, 1.0, 0.1, 1.0), (1.0, 1.0, 1.0, 1.0))), one + 0.02)
        self.assertGreater(end(((1e-3, 1.0, 5e-4, 1.0), (0.5, 1.0, 0.38, 1.0), (1.0, 1.0, 1.0, 1.0))), one)

    def test_path_starts_in_open_gas(self):
        """Light from ionized gas meets the islands per open volume, so its path
        is shorter than that through average gas."""
        u = _counted(island_history=LIKE_THE_BOX)
        z = min((v for v in u.z if 4.6 < v < 12.0), key=lambda v: abs(u.x_HI(v) - 0.2))
        d = u.continuum_depth(z + 0.02, z)
        kappa = d / (0.02 / (1.0 + z))                             # per ln(1+z)
        self.assertGreater(kappa, 0.0)
        self.assertGreater(u.continuum_depth(z + 0.04, z), d)

    def test_open_share(self):
        u = _counted(z_max=6.0, z_min=5.5, resolution=20, island_history=LIKE_THE_BOX)
        self.assertEqual((u._open(0.0), u._open(1e-5)), (1.0, 1.0))
        self.assertAlmostEqual(u._open(0.1), 0.93, places=12)
        self.assertAlmostEqual(u._open(1.0), 0.2, places=12)
        self.assertEqual(_counted(z_max=6.0, z_min=5.5, resolution=20)._open(0.5), 1.0)
        self.assertEqual(u.summary()["island_history"], [list(p) for p in LIKE_THE_BOX])

    def test_bad_values(self):
        good = LIKE_THE_BOX
        for bad in (good[:-1], good[-1:], ((0.0, 1.0, 0.0, 1.0), good[-1]), good[:2] + ((0.05, 1.0, 0.03, 1.0), good[-1]),
                    ((0.1, 1.0, 0.1, 1.2), good[-1]), ((0.1, -1.0, 0.1, 1.0), good[-1])):
            with self.assertRaises(ValueError, msg=str(bad)):
                _counted(z_max=6.0, z_min=5.5, resolution=20, island_history=bad)
        for more in (dict(island_shrink=0.1), dict(island_radius_cmpc=None), dict(count_photons=False)):
            with self.assertRaises(ValueError, msg=str(more)):
                _counted(z_max=6.0, z_min=5.5, resolution=20, island_history=good, **more)


class StoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not EVIDENCE.exists():
            raise unittest.SkipTest("no stored evidence")
        cls.r = json.loads(EVIDENCE.read_text(encoding="utf8"))
        cls.old = json.loads((ROOT / "runs" / "photon_count_check.json").read_text(encoding="utf8"))
        cls.m = cls.r["models"]["sizes of the box"]

    def test_best_is_the_lowest_chi2_found(self):
        f = self.r["fit"]
        found = [s["chi2_total"] for s in self.r["starts"]]
        found += [p["chi2_total"] for p in self.r["profiles"]["kappa"]["points"]]
        self.assertLessEqual(f["chi2_total"], min(found) + 1e-9)
        self.assertEqual(f["at_bound"], [])
        self.assertAlmostEqual(sum(f["chi2"].values()), f["chi2_total"], places=9)
        self.assertEqual((f["n_free"], f["n_data"]), (10, 91))
        self.assertLess(max(s["chi2_total"] for s in self.r["starts"]) - f["chi2_total"], 0.5)

    def test_one_number_less_and_nearly_as_good(self):
        free = self.r["ladder"]["sizes of the box times a free number"]
        self.assertEqual(self.r["ladder"]["one size"]["chi2_total"], self.old["fit"]["chi2_total"])
        self.assertEqual((self.old["fit"]["n_free"], free["n_free"]), (11, 11))
        self.assertLess(abs(self.r["fit"]["chi2_total"] - self.old["fit"]["chi2_total"]), 4.0)
        self.assertLess(self.r["fit"]["chi2_total"] - free["chi2_total"], 4.0)

    def test_rounds_agree(self):
        """The box hardly notices which of the two fits it gets its light from."""
        rounds = self.r["box"]["rounds"]
        radii = [b["radius_cmpc"] for b in rounds]
        self.assertLess(max(radii) / min(radii), 1.05)
        for a, b in zip(rounds[1]["history"], rounds[2]["history"], strict=True):
            self.assertAlmostEqual(a[2] / b[2], 1.0, delta=0.02)

    def test_box_and_solver_agree(self):
        a = self.r["agreement"]
        for z, s, b in zip(a["z"], a["solver"], a["box"], strict=True):
            self.assertAlmostEqual(s, b, delta=0.015, msg=f"z = {z}")
        for k in a["dates"]["box"]:
            self.assertAlmostEqual(a["dates"]["solver"][k], a["dates"]["box"][k], delta=0.08)

    def test_photons_of_the_box(self):
        for b in (*self.r["box"]["rounds"], *self.r["box"]["variants"].values()):
            self.assertTrue(all(abs(v - 1.0) < 0.01 for v in b["photons_found"]))

    def test_the_end_comes_sooner(self):
        """The tail of the last fit was a result of its single size."""
        steps = [s["dates"]["0.001"] for s in self.r["steps"].values()]
        self.assertGreater(steps[-1], steps[0] + 0.2)
        self.assertAlmostEqual(steps[0], self.old["ladder"]["clouds answer to the light"]["when"]["dates"]["0.001"],
                               delta=0.02)
        self.assertGreater(self.m["dates"]["0.001"], self.old["models"]["photons counted"]["dates"]["0.001"])

    def test_limits(self):
        for q in self.r["limits"]:
            if q["kind"] == "at most":
                self.assertLess(q["model"], q["value"] + q["sigma"])
            if q["kind"] == "at least":
                self.assertGreater(q["model"], q["value"] - q["sigma"])

    def test_planes(self):
        """The slices hold the share of neutral cells of a plane, near the box's."""
        d = self.r["box"]["planes"]
        self.assertEqual([round(q["neutral"], 1) for q in d["planes"]][:3], [0.5, 0.3, 0.1])
        for q in d["planes"]:
            self.assertEqual(len(q["rows"]), d["cells"])
            cells = sum(bin(int(row, 16)).count("1") for row in q["rows"]) / d["cells"] ** 2
            self.assertLess(cells, 2.5 * q["neutral"] + 0.02)

    def test_finer_steps_agree(self):
        n = {q["resolution"]: q for q in self.r["numerics"]}
        fine, used = n[210], n[self.r["fit_resolution"]]
        for level, d in (("0.5", 0.01), ("0.05", 0.03), ("0.001", 0.05)):
            self.assertLess(abs(fine["dates"][level] - used["dates"][level]), d)


if __name__ == "__main__":
    unittest.main()
