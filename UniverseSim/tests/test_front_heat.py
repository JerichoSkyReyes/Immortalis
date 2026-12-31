"""Tests of the heat that light leaves behind the edge of an ionized region
(validation/front_heat.py), of the light that reaches the edges in the boxes of
validation/front_heat_check.py, and of its stored evidence (runs/front_heat_check.json)."""

import json
import math
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "front_heat_check.json"
HELIUM = 0.0815                              # atoms for each hydrogen atom


def _module(name):
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from importlib import import_module
    return import_module("validation." + name)


def _evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


class Light(unittest.TestCase):
    def setUp(self):
        self.fh = _module("front_heat")
        import numpy as np
        self.np = np

    def test_photons_of_a_power_law(self):
        # J ~ nu^-a gives photons ~ nu^-(a+1), whose mean energy between two edges is known
        low, high = self.fh.E_HI, self.fh.TOP
        for a in (0.5, 1.5, 2.5):
            light = self.fh.bins(a, 40)
            mean = a / (a - 1.0) * (low ** (1.0 - a) - high ** (1.0 - a)) / (low ** -a - high ** -a)
            self.assertAlmostEqual(light[0].sum(), 1.0, places=12)
            self.assertAlmostEqual(self.fh.mean_energy(light), mean, delta=1e-3 * mean)

    def test_a_table_of_a_power_law_is_that_power_law(self):
        E = self.np.geomspace(5.0, 200.0, 300)
        self.assertAlmostEqual(self.fh.slope_of(list(zip(E, E ** -1.7))), 1.7, delta=2e-3)
        self.assertAlmostEqual(self.fh.slope_of(2.4), 2.4, delta=2e-3)
        for one, two in zip(self.fh.bins(1.7), self.fh.bins(list(zip(E, E ** -1.7)))):
            self.np.testing.assert_allclose(one, two, rtol=2e-3)

    def test_light_from_half_the_sky(self):
        # even light: the photons that cross a surface go as the cosine, and helium absorbs only above its edge
        mu, part = self.fh.half_sky(6)
        self.assertAlmostEqual(part.sum(), 1.0, places=12)
        self.assertAlmostEqual(float(part @ mu), 2.0 / 3.0, places=12)
        beam, sky = self.fh.bins(1.5), self.fh.bins(1.5, sky=(mu, part))
        self.assertAlmostEqual(self.fh.mean_energy(beam), self.fh.mean_energy(sky), places=10)
        self.assertTrue((beam[3][beam[1] < self.fh.E_HEI] == 0).all() and (beam[2] > 0).all())


class Edge(unittest.TestCase):
    def setUp(self):
        self.fh = _module("front_heat")
        import numpy as np
        self.np = np

    def test_no_energy_is_lost_without_cooling(self):
        # what the photons bring beyond the two bindings is all in the gas
        light = self.fh.bins(1.5)
        _, (T, x1, x2) = self.fh.behind(light, 1000.0, HELIUM, excite=0.0, collide=False, whole=True)
        free = 1.0 + HELIUM + 1.0 - x1 + HELIUM * (1.0 - x2)
        heat = float((1.5 * self.fh.K_EV * (free * T - (1.0 + HELIUM) * self.fh.START)).sum()) * self.fh.CELL
        photons = self.fh.STEP * int(0.8 * self.fh.LENGTH * (1.0 + HELIUM) / self.fh.STEP)
        bound = float(((1.0 - x1) * self.fh.E_HI + HELIUM * (1.0 - x2) * self.fh.E_HEI).sum()) * self.fh.CELL
        self.assertAlmostEqual((heat + bound) / (photons * self.fh.mean_energy(light)), 1.0, delta=2e-3)
        freed = float((1.0 - x1 + HELIUM * (1.0 - x2)).sum()) * self.fh.CELL
        self.assertAlmostEqual(freed / photons, 1.0, delta=2e-3)

    def test_as_published(self):
        # D'Aloisio et al. 2019 fitted their edges with slope 1.5
        got = self.fh.behind(self.fh.bins(1.5), (300.0, 1000.0, 3000.0), HELIUM)
        self.np.testing.assert_allclose(got, self.fh.daloisio(self.np.array([300.0, 1000.0, 3000.0])), rtol=0.01)
        self.assertAlmostEqual(float(self.fh.daloisio(1000.0)), 18365.0, delta=30.0)

    def test_brighter_and_harder_light_leaves_hotter_gas(self):
        weak, strong = self.fh.behind(self.fh.bins(2.5), (300.0, 3000.0), HELIUM)
        hard, = self.fh.behind(self.fh.bins(0.5), 3000.0, HELIUM)
        self.assertLess(weak, 0.8 * strong)
        self.assertGreater(hard, 1.05 * strong)

    def test_a_beam_or_half_the_sky(self):
        beam, = self.fh.behind(self.fh.bins(2.0), 1000.0, HELIUM)
        sky, = self.fh.behind(self.fh.bins(2.0, sky=self.fh.half_sky()), 1000.0, HELIUM, beam=False)
        self.assertTrue(0.97 < sky / beam < 1.0, (beam, sky))


class _Model:
    """Stands for a solved background: half neutral at z = 7, with light of slope 2."""
    n_H0, chi, dx = 1.9e-7, HELIUM, 0.004

    def x_HI(self, z):
        return min(1.0, max(0.0, 0.5 * (z - 6.0)))

    def spectrum(self, z):
        return [(e, 1e-22 * (e / 13.6) ** -2.0) for e in (13.6 * 1.05 ** i for i in range(40))]


class Temperatures(unittest.TestCase):
    def setUp(self):
        self.fh = _module("front_heat")
        import numpy as np
        self.np = np
        self.rows = [[1.5e4 * (w / 1e3) ** 0.15 * (1.3 - 0.1 * a) for w in self.fh.STRENGTHS] for a in self.fh.SLOPES]

    def test_between_the_rows_of_the_table(self):
        t = self.fh.Table(self.rows)
        T, s = t.at(self.np.log([500.0, 7000.0]), 1.75)
        self.np.testing.assert_allclose(T, 1.5e4 * self.np.array([0.5, 7.0]) ** 0.15 * 1.125, rtol=2e-3)
        self.np.testing.assert_allclose(s, 0.15, atol=2e-3)
        self.assertEqual(t.at(math.log(1e9), 9.0)[0], t.at(math.log(1e5), 4.0)[0])      # nothing beyond its corners

    def test_the_mean_over_the_gas(self):
        # half of the gas sees the mean light and half e times as much
        light = dict(levels=[0.9, 0.5, 0.1], over=[0.0, 1.0], spread=[[0.5, 0.5]] * 3, shift=[0.0, 0.2, 0.0])
        u = _Model()
        e = self.fh.Edges(u, self.fh.Table(self.rows), light)
        w = math.log(self.fh.strength(u, 7.0))
        T, tilt = e.at(7.0)
        self.assertAlmostEqual(math.log(T / (1.5e4 * 1.1)), 0.15 * (w + 0.2 + 0.5 - math.log(1e3)), delta=3e-3)
        self.assertAlmostEqual(tilt, -0.15, delta=2e-3)
        self.assertAlmostEqual(self.fh.Edges(u, e.table, light, factor=2.0).at(7.0)[0] / T, 2.0 ** 0.15, delta=2e-3)

    def test_strength_of_the_light(self):
        # photons per second from all sides over the atoms: 4 pi J / h over ln E
        u, z = _Model(), 5.0
        J, top = 1e-22, 13.6 * 1.05 ** 28
        flux = 4.0 * math.pi * J / 6.62607015e-27 * (1.0 - (top / 13.6) ** -2.0) / 2.0
        self.assertAlmostEqual(self.fh.strength(u, z) / (flux / (u.n_H0 * 216.0 * (1.0 + HELIUM)) / 1e5), 1.0, delta=2e-3)


class Boxes(unittest.TestCase):
    def setUp(self):
        self.ch = _module("front_heat_check")
        import numpy as np
        self.np = np

    def _run(self, at, w):
        spread = self.np.zeros(len(self.ch.EDGES) - 1)
        spread[self.np.searchsorted(self.ch.EDGES, at) - 1] = 1.0
        return dict(light=dict(spread=[spread.tolist()] * len(self.ch.LEVELS), w=[w] * len(self.ch.LEVELS)))

    def test_boxes_together(self):
        one, two = self._run(0.05, 100.0), self._run(1.05, 300.0)
        middle, wide = self.ch.at_edges(self.ch.together([one, two]))
        step = self.ch.EDGES[1] - self.ch.EDGES[0]
        self.assertAlmostEqual(middle[0], 0.55, delta=step)
        self.assertAlmostEqual(wide[0], 0.5, delta=step)
        # with half the mean light of the reference the gas sees half as much
        shifted = self.ch.together([one], [two])
        self.assertAlmostEqual(self.ch.at_edges(shifted)[0][3], 0.05 - math.log(3.0), delta=step)

    def test_a_change_between_two_boxes(self):
        main, one, other = (self.ch.together([self._run(v, 100.0)]) for v in (0.05, 0.55, 0.05))
        got = self.ch.at_edges(self.ch.moved(main, one, other))[0]
        self.assertAlmostEqual(got[0] - self.ch.at_edges(main)[0][0], 0.5, delta=1e-3)

    def test_gas_takes_the_heat_of_its_date(self):
        # a front that is always the same gives the gas of a single number, and denser gas may start cooler
        pg = _module("patch_gas")
        from immortalis.recombination import Recombination
        from validation import source_fit_check as sf
        r = json.loads((ROOT / "runs" / "gas_mix_check.json").read_text(encoding="utf8"))
        base, _ = sf._context(r["parameter_set"])
        rec = Recombination(base.bg, helium_fraction=r["helium_mass_fraction"])
        T, H = self.np.array(r["light"]["table"]), self.np.array(r["light"]["hard"])
        table = dict(z=T[:, 0], bubble=T[:, 1:7], outside=self.np.concatenate([T[:, 1:5], H], axis=1),
                     edge=self.np.full(len(T), r["light"]["heat_ev"]))
        gas = lambda front: pg.PatchGas(base.bg, rec.n_H0 * 1e-6, rec.fHe, table, front=front, z_min=5.0)
        one, same, tilted = gas(2e4), gas(lambda z: (2e4, 0.0)), gas(lambda z: (1e4 + 1e3 * z, -0.13))
        self.np.testing.assert_array_equal(one.T_out[-1], same.T_out[-1])
        self.np.testing.assert_allclose(tilted.front, 1e4 + 1e3 * tilted.dates)
        at = [int(k) for k in tilted.i_h[-3:-1]]
        for k, j in zip(at, (-3, -2)):
            first = tilted.T_out[k][:, j]
            self.assertAlmostEqual(first[0], tilted.front[j], delta=1e-6 * first[0])
            self.assertAlmostEqual(math.log(first[1] / first[0]), -0.13 * tilted.ln_density[k], places=9)


class Study(unittest.TestCase):
    """The stored run of validation/front_heat_check.py."""

    @classmethod
    def setUpClass(cls):
        cls.c, cls.r = _module("front_heat_check"), _evidence()

    def test_the_fit_is_the_lowest(self):
        chi2 = [s["chi2_total"] for s in self.r["starts"]]
        self.assertGreaterEqual(min(chi2), self.r["fit"]["chi2_total"] - 1e-9)
        self.assertLess(max(chi2) - min(chi2), 0.5)
        self.assertEqual((self.r["fit"]["at_bound"], self.r["fit"]["n_free"], self.r["fit"]["n_data"]), ([], 11, 121))

    def test_as_published(self):
        """At 300 to 10,000 km/s within 1% of the fit of D'Aloisio et al. 2019, and finer steps change nothing."""
        e = self.r["edge"]
        got = e["tests"]["as in the fits, but a beam of slope 1.5"]
        for v, a, b, c in zip(e["speeds"], got, e["published"], e["tests"]["cells and steps half as large"]):
            self.assertAlmostEqual(a / b, 1.0, delta=0.01 if 200 < v < 2e4 else 0.04)
            self.assertAlmostEqual(c / a, 1.0, delta=1e-3)

    def test_finer_boxes_change_the_heat_little(self):
        """The gas gets hotter with the light to the power 0.15, so the cells matter by a few percent."""
        b, among = self.r["boxes"], [i for i, v in enumerate(self.c.LEVELS) if 0.01 <= v <= 0.9]
        for one, other, most in (("cells of 1.56 Mpc", "main", 0.08), ("cells of 0.52 Mpc, box of 100 Mpc", "cells of 0.78 Mpc, box of 100 Mpc", 0.06),
                                 ("24 directions", "cells of 1.56 Mpc", 0.01), ("steps half as long", "cells of 1.56 Mpc", 0.05)):
            for i in among:
                light = b[one]["at_edges"][i] - b[other]["at_edges"][i] + math.log(b[one]["w"][i] / b[other]["w"][i])
                self.assertLess(abs(0.15 * light), most, (one, self.c.LEVELS[i]))

    def test_no_less_heat_than_was_assumed(self):
        heat = {q["z"]: q for q in self.r["final"]["heat"]}
        for z, q in heat.items():
            self.assertTrue(1.8e4 < q["T"] < 2.7e4, q)
            self.assertTrue(-0.16 < q["tilt"] < -0.1 and q["edge"] < q["mean"], q)
        self.assertTrue(heat[8.0]["T"] < heat[7.0]["T"] < heat[6.0]["T"] < heat[5.4]["T"])

    def test_the_measured_gas_wants_less(self):
        """With any set of temperatures left out too."""
        f, v = self.r["factor"], self.r["variants"]
        low, high = (f["interval_68"][k]["value"] for k in ("lower", "upper"))
        self.assertTrue(0.55 < low < f["best"] < high < 0.85, f)
        self.assertGreater(self.r["fit"]["chi2_total"] - f["chi2_total"], 6.0)
        for name in ("without Boera2019, times a free number", "no measured temperatures above z = 4.2, times a free number"):
            self.assertLess(v[name]["x"]["front_temperature"] / self.c.UNIT, 0.85, name)

    def test_softer_light_of_galaxies_fits_better(self):
        chi2 = [self.r["variants"][f"galaxies' light ~ nu^-{a:g}"]["chi2_total"] for a in self.c.SLOPES]
        chi2.insert(self.c.SLOPES.index(2.5), self.r["fit"]["chi2_total"])
        self.assertEqual(chi2, sorted(chi2, reverse=True))

    def test_the_ends_hardly_move(self):
        """Hydrogen and helium are done when they were with 20,000 K, whatever the heat."""
        for q in [self.r["ladder"][self.c.BEST], *self.r["variants"].values()]:
            self.assertAlmostEqual(q["done"], self.r["ladder"]["last study"]["done"], delta=0.1)
            self.assertAlmostEqual(q["when"]["dates"]["0.001"], self.r["ladder"]["last study"]["when"]["dates"]["0.001"], delta=0.12)

    def test_finer_steps(self):
        a, b = (next(q for q in self.r["numerics"] if q["resolution"] == n) for n in (70, 210))
        self.assertAlmostEqual(a["helium_done"], b["helium_done"], delta=0.03)
        for key in ("T0", "front"):
            for z, t in a[key].items():
                self.assertAlmostEqual(t / b[key][z], 1.0, delta=0.02)

    def test_boxes_with_the_new_fit(self):
        """They keep the size of the neutral patches and the light at the edges that the fit has used."""
        b, main = self.r["box"], self.r["boxes"]["main"]
        self.assertAlmostEqual(b["radius_cmpc"] / b["used"]["radius_cmpc"], 1.0, delta=0.05)
        for v, one, other in zip(self.c.LEVELS, b["at_edges"], self.r["boxes"]["box of the islands"]["at_edges"]):
            if 0.01 <= v <= 0.9:
                self.assertLess(abs(0.15 * (one - other)), 0.03, v)


if __name__ == "__main__":
    unittest.main()
