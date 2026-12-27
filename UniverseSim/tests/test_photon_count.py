"""Tests of the end of hydrogen reionization from counted photons
(validation/photon_count_check.py), and of the solver's options it needs:
count_photons, absorber_response and island_shrink. The last group reads the
stored evidence (runs/photon_count_check.json)."""

import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.uv_background import NEUTRAL_END, UVBackground

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "photon_count_check.json"


def _check():
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from validation import photon_count_check
    return photon_count_check


def _counted(eps=1.2e25, **kw):
    """One steady source per comoving volume, hydrogen from the counted photons."""
    kw = {**dict(island_radius_cmpc=5.0, z_max=12.0, z_min=4.5, resolution=60, count_photons=True), **kw}
    return UVBackground(lambda z: [(eps, 2.0, 54.4)], lambda z: (1.0, 0.0), Background(), **kw)


class NeutralStep(unittest.TestCase):
    def test_all_photons_to_neutral_gas(self):
        u = _counted(z_max=6.0, z_min=5.5, resolution=20)
        self.assertAlmostEqual(u._neutral_step(0.7, 0.2, 0.0), 0.5, places=12)
        self.assertEqual(u._neutral_step(0.1, 0.2, 0.0), 0.0)
        self.assertEqual(u._neutral_step(0.0, 0.2, 0.3), 0.0)

    def test_shared_photons(self):
        """dx/dN = -x / (x + r), beside many small steps of its own."""
        for shrink in (None, 0.3):
            u = _counted(z_max=6.0, z_min=5.5, resolution=20, island_shrink=shrink)
            for x0, used, ratio in ((0.8, 0.5, 0.4), (0.3, 0.9, 0.5), (0.05, 0.2, 0.3)):
                n, x = 20000, x0
                for _ in range(n):
                    def slope(v):
                        r = ratio * (min(1.0, v / shrink) ** (1.0 / 3.0) if shrink else 1.0)
                        return -v / (v + r)
                    x += used / n * slope(x + 0.5 * used / n * slope(x))
                self.assertAlmostEqual(u._neutral_step(x0, used, ratio) / x, 1.0, delta=1e-5)


class CountedPhotons(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.u = _counted()

    def test_only_absorbed_photons_ionize(self):
        """The growth of the ionized share is the light that neutral gas takes,
        one photon for each hydrogen and helium atom."""
        u, total = self.u, 0.0
        last = (0.0, 1.0 / self.u.bg.H(1.0 / (1.0 + self.u.z[self.u.K])))       # dark at first
        for k in range(u.K - 1, u.k_min - 1, -1):
            z = u.z[k]
            rate = u.photon_budget(z)["neutral"]
            t = 1.0 / u.bg.H(1.0 / (1.0 + z))
            total += 0.5 * (rate + last[0]) * 0.5 * (t + last[1]) * u.dx
            last = (rate, t)
            if u.x_HI(z) < 0.5:
                break
        got = (1.0 - u.x_HI(z)) * (1.0 + u.chi)
        self.assertAlmostEqual(total / got, 1.0, delta=0.02)

    def test_no_photon_is_lost(self):
        """Emitted and returned light is absorbed, redshifted away, or still on
        its way."""
        u = self.u

        def on_its_way(k):
            """Photons per hydrogen atom at a node of the grid."""
            total = sum(j * w for j, w in zip(u.J[k], u.w["HI"]))
            return 4.0 * math.pi * total / (6.62607015e-27 * 2.99792458e10 * u.n_H0 * (1.0 + u.z[k]) ** 3)
        for z in (9.0, 7.0, 6.0, 5.0):
            k = int(round(math.log1p(z) / u.dx))
            b = u.photon_budget(z)
            gain = b["emitted"] + b["returned"]
            spent = b["clouds_hydrogen"] + b["clouds_helium"] + b["neutral"] + b["redshifted"]
            growth = (on_its_way(k - 1) - on_its_way(k + 1)) / (2.0 * u.dx) * u.bg.H(1.0 / (1.0 + u.z[k]))
            self.assertAlmostEqual((spent + growth) / gain, 1.0, delta=0.015)
            self.assertEqual(b["clouds_helium"], 0.0)

    def test_without_clouds_every_photon_counts(self):
        """No clouds, islands that let nothing pass, light that ends at 13.6 eV
        times two: the neutral share falls by the photons emitted per atom."""
        eps = 4e24
        u = _counted(eps, absorber_scale=0.0, island_radius_cmpc=None, z_max=9.0, z_min=5.0)
        z = 7.0
        k = int(math.log1p(z) / u.dx)
        z = u.z[k]
        # photons per comoving Mpc^3 between 13.6 and 54.4 eV: eps / (2 h) (1 - 1/16)
        made = eps / 6.62607015e-27 * (1.0 - (54.4 / 13.598434) ** -2.0) / 2.0
        n = 4000
        h = (9.0 - z) / n
        t = sum(h / (u.bg.H(1.0 / (1.0 + v)) * (1.0 + v)) for v in (z + (i + 0.5) * h for i in range(n)))
        atoms = (u.n_H0 + u.n_He0) * 3.0856775814913673e24 ** 3
        self.assertGreater(1.0 - u.x_HI(z), 0.1)
        self.assertAlmostEqual((1.0 - u.x_HI(z)) / (made * t / atoms), 1.0, delta=0.03)

    def test_history(self):
        u = self.u
        zs = [4.5 + 0.05 * i for i in range(151)]
        x = [u.x_HI(z) for z in zs]
        self.assertTrue(all(a <= b for a, b in zip(x, x[1:])))
        self.assertEqual((u.x_HI(12.5), u.x_HI(13.0), u.x_HI(u.z_neutral_end - 1e-6)), (1.0, 1.0, 0.0))
        self.assertAlmostEqual(u.x_HI(u.z_neutral_end + 1e-9), NEUTRAL_END, places=6)
        self.assertTrue(4.6 < u.z_neutral_end < 7.0)

    def test_finer_steps_agree(self):
        fine = _counted(resolution=120)
        self.assertAlmostEqual(self.u.z_neutral_end, fine.z_neutral_end, delta=0.05)
        for z in (6.5, 8.0):
            self.assertAlmostEqual(self.u.x_HI(z), fine.x_HI(z), delta=0.01)

    def test_clouds_and_faint_sources_delay_the_end(self):
        more = _counted(absorber_scale=1.5)
        self.assertLess(more.z_neutral_end, self.u.z_neutral_end - 0.05)
        self.assertIsNone(_counted(2e24).z_neutral_end)

    def test_shrinking_islands_end_sooner(self):
        """They stay the same until x_s, then go faster than islands that keep
        their size."""
        s = _counted(island_shrink=0.1)
        above = [z for z in self.u.z if 4.5 < z < 12.0 and self.u.x_HI(z) > 0.12]
        for z in above[::10]:
            self.assertAlmostEqual(s.x_HI(z), self.u.x_HI(z), places=6)
        self.assertGreater(s.z_neutral_end, self.u.z_neutral_end + 0.02)

    def test_old_results_stay(self):
        """Off by default: the ionized share is what filling says."""
        fill = lambda z: (1.0 if z < 6.0 else 0.9, 0.0)
        u = UVBackground(lambda z: [(1e25, 2.0, 54.4)], fill, Background(), z_max=7.0, z_min=5.0,
                         resolution=20, island_radius_cmpc=5.0)
        self.assertAlmostEqual(u.x_HI(6.5), 0.1, places=12)
        self.assertIsNone(u.z_neutral_end)
        self.assertFalse({"count_photons", "absorber_response", "island_shrink"} & set(u.summary()))
        self.assertTrue(self.u.summary()["count_photons"])

    def test_bad_values(self):
        for bad in (dict(island_shrink=0.0005), dict(island_shrink=0.1, island_radius_cmpc=None),
                    dict(absorber_response=(0.1, 1e-12, 0.5)), dict(absorber_response=(5.0, 1e-12, 1.0)),
                    dict(absorber_response=(5.0, 1e-12, 0.5), absorber_late=(4.5, 1.0))):
            with self.assertRaises(ValueError, msg=str(bad)):
                _counted(z_max=6.0, z_min=5.5, resolution=20, **bad)
        with self.assertRaises(ValueError):
            UVBackground(lambda z: [(1e25, 2.0, 54.4)], None, Background(), z_max=6.0, z_min=5.5,
                         count_photons=True)


class Answer(unittest.TestCase):
    def test_clouds_follow_the_light(self):
        """The number of clouds goes as Gamma^-xi, solved within each step, and
        the same clouds put in from outside give the same light."""
        g, xi = 5e-13, 0.67
        u = _counted(absorber_response=(4.8, g, xi))
        v = _counted(absorber_late=u.absorber_late)
        for z in (5.0, 5.5, 6.0, 7.0):
            z = u.z[int(round(math.log1p(z) / u.dx))]
            want = min(max(-xi * math.log10(u.rates(z)["Gamma_HI"] / g), 0.0), 2.0)
            self.assertAlmostEqual(u.abs.log_factor(z, 17.0), want, delta=2e-3)
            self.assertAlmostEqual(v.rates(z)["Gamma_HI"] / u.rates(z)["Gamma_HI"], 1.0, delta=2e-3)
        self.assertAlmostEqual(v.z_neutral_end, u.z_neutral_end, delta=2e-3)

    def test_no_power_is_no_change(self):
        a, b = _counted(), _counted(absorber_response=(4.8, 5e-13, 0.0))
        self.assertAlmostEqual(a.z_neutral_end, b.z_neutral_end, places=6)


class Sources(unittest.TestCase):
    def test_history_from_elsewhere(self):
        from immortalis.ionizing_sources import IonizingSources, SourceReionization
        rei = SourceReionization(IonizingSources())
        new = rei.with_neutral(lambda z: 0.3 if z > 5.0 else 0.0, 5.0, z_min=4.0)
        self.assertAlmostEqual(new.Q_HII(6.0), 0.7, places=12)
        self.assertAlmostEqual(new.Q_HII(4.0), 1.0, places=12)
        self.assertEqual(new.events["HII_full"], [5.0])
        self.assertEqual(new.Q_HeIII(3.5), rei.Q_HeIII(3.5))
        self.assertNotEqual(rei.events["HII_full"], [5.0])                 # the original stays


class Check(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()

    def test_dates(self):
        f = lambda z: 0.0 if z < 5.0 else min(1.0, 0.1 * (z - 5.0))
        self.assertAlmostEqual(self.c.date(f, 0.05), 5.5, places=8)
        self.assertIsNone(self.c.date(lambda z: 0.2, 0.05))

    def test_davies_clumping(self):
        """Davies et al. 2024 find 10-15 over z = 2-5 from the rates of Becker &
        Bolton 2013 and the paths of Worseck et al. 2014 (Fig. 1)."""
        for z, log_g in ((3.2, -0.103), (4.0, -0.030), (4.75, -0.133)):
            path = 37.0 * ((1.0 + z) / 5.0) ** -5.4
            got = self.c.davies_clumping(10.0 ** (log_g - 12.0), path, 1.88e-7 * (1.0 + z) ** 3)
            self.assertTrue(9.0 < got < 16.0, got)

    def test_answer_agrees_with_itself(self):
        """The clouds are counted from the rate at z = 4.5 that they leave."""
        c = self.c
        r = json.loads((ROOT / "runs" / "early_path_check.json").read_text(encoding="utf8"))
        base, _ = c.sf._context(r["parameter_set"])
        x, Y = c.ep.xs(r["fit"]), r["helium_mass_fraction"]
        late, gap = c.answer(base, Y, x, c.XI, resolution=30)
        self.assertLess(abs(gap), 1e-3)
        u = c.rs.background(base, Y, x, "kulkarni2019_m21", clouds=c.sc.clouds(x[:len(c.sc.NAMES)]),
                            z_min=4.4, absorber_late=late, resolution=30, count_photons=True)[2]
        g = lambda z: u.rates(z)["Gamma_HI"]
        for z in (4.9, 5.3, 5.6, 6.5):
            self.assertAlmostEqual(u.abs.log_factor(z, 17.0)
                                   - c.absorber_distribution(evolution=c.sc.clouds(x[:len(c.sc.NAMES)])
                                                             ).log_factor(z, 17.0),
                                   -c.XI * math.log10(g(z) / g(4.5)), delta=0.01)


class StoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not EVIDENCE.exists():
            raise unittest.SkipTest("no stored evidence")
        cls.r = json.loads(EVIDENCE.read_text(encoding="utf8"))
        cls.old = json.loads((ROOT / "runs" / "early_path_check.json").read_text(encoding="utf8"))
        cls.m = cls.r["models"]["photons counted"]

    def test_best_is_the_lowest_chi2_found(self):
        f = self.r["fit"]
        found = [s["chi2_total"] for s in self.r["starts"]]
        found += [p["chi2_total"] for prof in self.r["profiles"].values() for p in prof["points"]]
        self.assertLessEqual(f["chi2_total"], min(found) + 1e-9)
        self.assertEqual(f["at_bound"], [])
        self.assertAlmostEqual(sum(f["chi2"].values()), f["chi2_total"], places=9)
        self.assertEqual((f["n_free"], f["n_data"]), (11, 91))
        self.assertLess(max(s["chi2_total"] for s in self.r["starts"]) - f["chi2_total"], 0.5)

    def test_the_old_equation_gives_the_last_fit(self):
        """With a clumping factor of 3 the same code repeats early_path_check."""
        a, b = self.r["not_refitted"]["clumping 3"], self.old["fit"]
        for k, v in b["chi2"].items():
            self.assertAlmostEqual(a["chi2"][k], v, delta=1e-6 * (1.0 + v))
        for t in ("steps_last_fit", "steps"):
            s = self.r[t]
            self.assertEqual(list(s), ["clumping 3", "and a photon for each helium atom",
                                       "and the clouds' own use", "every photon counted"])
        first = self.r["steps_last_fit"]["clumping 3"]["dates"]["0.001"]
        self.assertAlmostEqual(first, self.old["models"]["early paths"]["early"]["neutral"]["z_end"], delta=0.01)

    def test_one_number_less_and_as_good(self):
        free = self.r["ladder"]["photons counted, clouds free"]
        self.assertEqual(self.r["fit"]["n_free"], self.old["fit"]["n_free"] - 1)
        self.assertLess(self.r["fit"]["chi2_total"], min(free["chi2_total"], self.old["fit"]["chi2_total"]))

    def test_clouds_answer(self):
        """The full model keeps the rule at every redshift of its table."""
        t = self.m["early"]["table"]
        for a, b in zip(t["cloud_factor"], t["response"][f"{self.r['xi']:g}"], strict=True):
            self.assertAlmostEqual(a / b, 1.0, delta=0.01)

    def test_the_end_comes_later(self):
        z = self.m["dates"]["0.001"]
        self.assertLess(z, self.old["models"]["early paths"]["early"]["neutral"]["z_end"] - 0.4)
        self.assertEqual(self.m["early"]["neutral"]["z_end"], self.m["uv_background"]["summary"]["z_neutral_end"])
        self.assertAlmostEqual(z, self.m["early"]["neutral"]["z_end"], delta=0.01)
        for n in ("the last islands shrink",):
            self.assertGreater(self.r["ladder"][n]["when"]["dates"]["0.001"], z)

    def test_still_short_of_spina(self):
        """Neutral gas at z = 5.6 remains below the measured share."""
        s = self.m["early"]["neutral"]["spina2024"]
        self.assertTrue(-2.0 < s["pull"] < -1.0)

    def test_budget(self):
        """Neutral gas and clouds take most of the light, and the rest builds up
        between them; the clumping factors rise toward the end and depend on
        their definition."""
        rows = self.m["photons_counted"]["rows"]
        for r in rows:
            out = r["clouds_hydrogen"] + r["clouds_helium"] + r["neutral"] + r["redshifted"]
            self.assertTrue(0.75 < out / (r["emitted"] + r["returned"]) < 1.02, r["z"])
            self.assertLess(r["clumping_madau"], r["clumping"])
        near = [r for r in rows if r["neutral_fraction"] > 0.0]
        self.assertTrue(all(a["clumping"] > b["clumping"] for a, b in zip(near, near[1:])))
        per = self.m["photons_counted"]["emitted_per_baryon"]
        self.assertTrue(1.0 < per["5.9"] < per["end"] < 3.0)

    def test_finer_steps_agree(self):
        n = {q["resolution"]: q for q in self.r["numerics"]}
        fine, used = n[210], n[self.r["fit_resolution"]]
        self.assertLess(abs(fine["dates"]["0.001"] - used["dates"]["0.001"]), 0.05)
        self.assertLess(abs(fine["dates"]["0.5"] - used["dates"]["0.5"]), 0.01)
        for z in fine["gamma12"]:
            self.assertAlmostEqual(used["gamma12"][z] / fine["gamma12"][z], 1.0, delta=0.08)


if __name__ == "__main__":
    unittest.main()
