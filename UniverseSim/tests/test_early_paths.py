"""Tests of the check on the paths of ionizing light at z = 5-6
(validation/early_path_check.py), and of the solver's options it needs: a late
change of the absorbers and depths that count neutral islands. The last group
reads the stored evidence (runs/early_path_check.json)."""

import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.uv_background import UVBackground, absorber_distribution

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "early_path_check.json"


def _check():
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from validation import early_path_check
    return early_path_check


def _background(neutral=0.0, **kw):
    """One source, a constant share of neutral gas above z = 5.5, no helium III."""
    fill = lambda z: ((1.0 - neutral if z > 5.5 else 1.0), 0.0)
    return UVBackground(lambda z: [(3e24, 1.7, 1000.0)], fill, Background(), z_max=6.5, z_min=4.0,
                        resolution=30, **kw)


class LateChange(unittest.TestCase):
    def test_a_slope_above_a_redshift(self):
        e = ((16.0, 0.1, 0.5), (17.0, 0.4, -4.0), (18.0, 0.2, 0.0))
        a, b = (absorber_distribution(evolution=e, late=v) for v in (None, (4.5, 3.0)))
        for z in (0.7, 3.0, 4.5):
            self.assertEqual(a.nf_nodes(z), b.nf_nodes(z))
        for z in (4.6, 5.3, 8.0):
            for n in (13.0, 16.5, 17.6, 19.0, 21.0):     # clouds of every size alike
                self.assertAlmostEqual(b.log_f(n, z) - a.log_f(n, z),
                                       3.0 * math.log10((1.0 + z) / 5.5), places=10)

    def test_points(self):
        zs = (4.5, 5.0, 6.0)
        late = tuple((z, 2.0 * math.log10((1.0 + z) / 5.5)) for z in zs)
        a, b, plain = (absorber_distribution(late=v) for v in ((4.5, 2.0), late, None))
        for z in (4.4, 4.7, 5.0, 5.9, 6.0):              # one straight line in log(1+z)
            self.assertAlmostEqual(a.log_f(17.0, z), b.log_f(17.0, z), places=10)
        self.assertAlmostEqual(b.log_f(17.0, 9.0) - plain.log_f(17.0, 9.0), late[-1][1], places=10)
        kink = absorber_distribution(late=((4.5, 0.0), (5.0, 0.3), (5.5, 0.1)))
        self.assertAlmostEqual(kink.log_factor(5.0), 0.3, places=12)
        self.assertAlmostEqual(kink.log_factor(5.5), 0.1, places=12)

    def test_bad_values(self):
        for bad in ((1.0, 2.0), (4.5, 1.0, 2.0), ((4.5, 0.1), (5.0, 0.2)), ((5.0, 0.0), (4.5, 0.1)),
                    ((4.5, 0.0, 1.0),)):
            with self.assertRaises(ValueError):
                absorber_distribution(late=bad)

    def test_the_solver_takes_it(self):
        a, b = _background(), _background(absorber_late=(4.5, 4.0))
        self.assertLess(b.rates(5.5)["Gamma_HI"], 0.9 * a.rates(5.5)["Gamma_HI"])
        self.assertLess(b.mean_free_path(5.5)["912"], 0.7 * a.mean_free_path(5.5)["912"])
        self.assertEqual(json.loads(json.dumps(b.summary()["absorber_late"])), [4.5, 4.0])
        self.assertNotIn("absorber_late", a.summary())


class Islands(unittest.TestCase):
    def test_no_neutral_gas(self):
        u = _background()
        for z in (4.8, 5.4, 6.0):
            self.assertAlmostEqual(u.continuum_depth(z, z - 0.1), u.abs.continuum_depth(z, z - 0.1), places=12)
            self.assertAlmostEqual(u.path_at_depth_one(z, neutral=True), u.path_at_depth_one(z), places=9)

    def test_opaque_islands(self):
        """Spheres of radius R that fill a share w stop light every 4R / 3w."""
        w, r = 0.1, 2.0
        u = _background(w, island_radius_cmpc=r)
        z, dz = 6.0, 1e-3
        bg = Background()
        length = 299792.458 * dz / (bg.H_km_s_Mpc(1.0 / (1.0 + z)) * (1.0 + z)) * (1.0 + z)   # comoving
        got = u.continuum_depth(z, z - dz) - (1.0 - w) * u.abs.continuum_depth(z, z - dz)
        self.assertAlmostEqual(got / (length * 3.0 * w / (4.0 * r)), 1.0, delta=2e-3)
        self.assertLess(u.path_at_depth_one(6.0, neutral=True), 0.9 * u.path_at_depth_one(6.0))

    def test_uniform_fog(self):
        """The same share spread evenly stops the light at once."""
        u = _background(0.1)
        self.assertGreater(u.continuum_depth(6.0, 5.99), 10.0)

    def test_agrees_with_the_solver(self):
        """Over a short way the depth is the length over the solver's mean free path."""
        for kw in ({}, dict(neutral=0.1, island_radius_cmpc=3.0)):
            u = _background(**kw)
            z, dz = 5.8, 2e-3
            length = 299792.458 * dz / (Background().H_km_s_Mpc(1.0 / (1.0 + z)) * (1.0 + z))
            self.assertAlmostEqual(u.continuum_depth(z, z - dz) * u.mean_free_path(z)["912"] / length,
                                   1.0, delta=0.01)


class Measurements(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()

    def test_a_constant_opacity_is_found_again(self):
        """For light that a constant opacity per proper length absorbs, the
        fitted path is the distance to an optical depth of one."""
        c = self.c

        class Fake:
            kappa = 24.0

            def continuum_depth(self, z, z_912, steps):
                if z == z_912:
                    return 0.0
                return float(self.kappa * c.rs.gao_shape(z, [912.0 * (1.0 + z_912) / (1.0 + z)])[0])
        for k in (3.0, 24.0, 300.0):
            Fake.kappa = k
            self.assertAlmostEqual(c.path_as_measured(Fake(), 5.3) / c.rs.gao_path(5.3, k), 1.0, places=8)

    def test_the_path_is_the_depth_of_one(self):
        """The model's opacity falls a little along the way; the fit still gives
        the distance at which 1/e is left, within 2%."""
        for u in (_background(), _background(0.1, island_radius_cmpc=3.0)):
            for z in (4.9, 5.3, 5.9):
                got = self.c.path_as_measured(u, z)
                self.assertAlmostEqual(got / u.path_at_depth_one(z, neutral=True), 1.0, delta=0.02)

    def test_neutral_pulls(self):
        c = self.c
        self.assertEqual(c.neutral_pulls(lambda z: 0.02), [0.0] * 4)       # limits
        got = c.neutral_pulls(lambda z: 0.2)
        self.assertAlmostEqual(got[1], (0.2 - 0.095) / 0.037, places=10)
        self.assertAlmostEqual(c.neutral_pulls(lambda z: 0.05, "spina2024")[0], -2.0, places=10)
        with self.assertRaises(ValueError):
            c.neutral_pulls(lambda z: 0.0, "nobody")

    def test_the_same_quasars_enter_once(self):
        """The path of Becker et al. 2021 at z = 6 leaves when the new ones come,
        and so do the older limits on neutral gas."""
        r = json.loads(EVIDENCE.read_text(encoding="utf8"))
        chi2 = r["fit"]["chi2"]
        self.assertNotIn("Becker2021_mfp_z6", chi2)
        self.assertEqual((len(r["fit"]["pulls"]["early_paths"]), len(r["fit"]["pulls"]["neutral_A"])), (4, 8))
        old = r["variants"]["McGreer et al. 2015's limits"]
        self.assertEqual(old["n_data"], r["fit"]["n_data"] - 2)


class Response(unittest.TestCase):
    def test_it_repeats_itself(self):
        """The number of clouds goes as Gamma^-xi of the light that is left once
        they have changed: more rounds change nothing, and the rates agree."""
        c = _check()
        r = json.loads(EVIDENCE.read_text(encoding="utf8"))
        base, _ = c.sf._context(r["parameter_set"])
        x = c.xs(r["fit"])[:len(c.sc.NAMES)]
        Y = r["helium_mass_fraction"]
        late, move = c.response(base, Y, x, c.XI, resolution=30)
        self.assertLess(move, 0.01)
        _, rei, u = c.rs.background(base, Y, x, "kulkarni2019_m21", clouds=c.sc.clouds(x), z_min=4.4,
                                    absorber_late=late, resolution=30)
        g = lambda z: u.rates(z)["Gamma_HI"] / rei.Q_HII(z)
        at = dict(late)
        self.assertEqual(at[4.5], 0.0)
        for z in (4.9, 5.3, 5.6):
            self.assertAlmostEqual(at[z], -c.XI * math.log10(g(z) / g(4.5)), delta=0.01)


class StoredEvidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        if not EVIDENCE.exists():
            raise unittest.SkipTest("no stored evidence")
        cls.r = json.loads(EVIDENCE.read_text(encoding="utf8"))

    def test_best_is_the_lowest_chi2_found(self):
        f = self.r["fit"]
        found = [s["chi2_total"] for s in self.r["starts"]]
        found += [p["chi2_total"] for prof in self.r["profiles"].values() for p in prof["points"]]
        self.assertLessEqual(f["chi2_total"], min(found) + 1e-9)
        self.assertEqual(f["at_bound"], [])
        self.assertAlmostEqual(sum(f["chi2"].values()), f["chi2_total"], places=9)
        self.assertEqual(f["n_free"], 12)

    def test_starts_agree(self):
        chi2 = [s["chi2_total"] for s in self.r["starts"]]
        self.assertLess(max(chi2) - min(chi2), 0.5)

    def test_previous_fit_is_the_one_of_small_cloud_check(self):
        old = json.loads((ROOT / "runs" / "small_cloud_check.json").read_text(encoding="utf8"))["fit"]
        new = self.r["previous_fit"]["chi2"]
        for k, v in old["chi2"].items():
            if k not in ("Becker2021_mfp_z6", "neutral_A"):
                self.assertAlmostEqual(new[k], v, delta=1e-6 * (1.0 + v))

    def test_the_paths_fit_now(self):
        old = self.r["previous_fit"]["chi2"]["early_paths"]
        rows = self.r["models"]["early paths"]["early"]["paths"]["gaikwad2026"]["rows"]
        self.assertGreater(old, 14.0)
        self.assertLess(self.r["fit"]["chi2"]["early_paths"], 1.5)
        self.assertLess(max(abs(q["pull"]) for q in rows), 1.0)

    def test_the_clouds_must_change(self):
        """No change after z = 4.5 lies outside the 68% range and costs over 5."""
        iv = self.r["profiles"]["late_slope"]["interval_68"]
        best = self.r["fit"]["x"]["late_slope"]
        self.assertTrue(iv["lower"]["closed"] and iv["upper"]["closed"])
        self.assertTrue(0.0 < iv["lower"]["value"] < best < iv["upper"]["value"])
        still = self.r["ladder"]["newer limits on neutral gas"]
        self.assertEqual(still["n_free"], self.r["fit"]["n_free"] - 1)
        self.assertGreater(still["chi2_total"] - self.r["fit"]["chi2_total"], 5.0)

    def test_the_fading_light_explains_it(self):
        """With clouds that respond to the light and no new number, the fit is as good
        and the clouds change as much as when they are free."""
        r, a = self.r, self.r["ladder"]["clouds respond to the light"]
        self.assertEqual((a["n_free"], a["n_data"]), (11, 91))
        self.assertLess(a["chi2_total"] - r["fit"]["chi2_total"], 1.0)
        self.assertLess(a["early"]["last_move_dex"], 0.01)
        t = r["models"]["early paths"]["early"]["table"]
        i = t["z"].index(5.3)
        self.assertAlmostEqual(a["early"]["cloud_factor"]["5.3"] / t["cloud_factor"][i], 1.0, delta=0.2)
        self.assertAlmostEqual(t["response"][f"{r['xi']:g}"][i] / t["cloud_factor"][i], 1.0, delta=0.2)

    def test_later_neutral_gas_does_not(self):
        """Fitted to Spina et al. 2024's neutral gas, the first two paths stay too long."""
        f = self.r["ladder"]["neutral gas as Spina et al. 2024"]
        measured = self.r["models"]["early paths"]["early"]["paths"]["gaikwad2026"]["rows"]
        for a, q in list(zip(f["early"]["paths"], measured, strict=True))[:2]:
            self.assertGreater((a["model"] - q["value"]) / q["plus"], 1.5)
        self.assertLess(f["early"]["z_end"], self.r["models"]["early paths"]["early"]["neutral"]["z_end"] - 0.1)

    def test_paths_that_were_not_fitted(self):
        rows = self.r["models"]["early paths"]["early"]["paths"]["worseck2014"]["rows"]
        self.assertLess(max(abs(q["pull"]) for q in rows), 1.5)

    def test_the_sources_stay(self):
        """The sources lie within one standard error of the previous fit."""
        old = json.loads((ROOT / "runs" / "small_cloud_check.json").read_text(encoding="utf8"))["fit"]["x"]
        for k in ("log10_f6", "kappa", "log10_quasar_scale"):
            self.assertLess(abs(self.r["fit"]["x"][k] - old[k]), self.r["parabolic_errors"][k], k)
