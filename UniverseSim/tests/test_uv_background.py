"""Tests of the ultraviolet background (immortalis/uv_background.py).

The first groups check what the module fixes on its own: cross sections and
recombination coefficients against their published values, the absorber
distribution against its printed parameters, the transfer solution in the
two limits it must get exactly (a transparent universe, against direct
quadrature, and absorption on the spot), how the mean free path scales with
the number of absorbers, and the rows it hands to igm.py. The last group
reads the stored evidence of validation/uv_background_check.py
(runs/uv_background_check.json).
"""

from functools import lru_cache
import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.igm import IntergalacticGas
from immortalis.ionizing_sources import IonizingSources, SourceReionization
from immortalis.uv_background import (ABSORBERS, E_HEI, E_HEII, E_HI, UVBackground,
                                      absorber_distribution, cross_section, from_sources,
                                      recombination_coefficient)

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "uv_background_check.json"
C_CM = 2.99792458e10
MPC_CM = 3.0856775814913673e24


def evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


@lru_cache(maxsize=None)
def small_run(**kw):
    return from_sources(resolution=40, z_max=8.0, **kw)


class CrossSections(unittest.TestCase):
    def test_threshold_values(self):
        # Verner et al. 1996, Table 1 fits evaluated at threshold
        self.assertAlmostEqual(cross_section("HI", E_HI) / 6.3463e-18, 1.0, delta=1e-4)
        self.assertAlmostEqual(cross_section("HeII", E_HEII) / 1.5873e-18, 1.0, delta=1e-4)
        self.assertAlmostEqual(cross_section("HeI", E_HEI) / 7.42e-18, 1.0, delta=0.01)

    def test_zero_below_threshold_and_falling_above(self):
        for s, e in (("HI", E_HI), ("HeI", E_HEI), ("HeII", E_HEII)):
            self.assertEqual(cross_section(s, 0.999 * e), 0.0)
            vals = [cross_section(s, e * 1.1 ** k) for k in range(40)]
            self.assertTrue(all(a > b for a, b in zip(vals, vals[1:])))

    def test_hydrogenic_scaling(self):
        # He II is H I with energies times 4 and cross sections divided by 4
        for x in (1.0, 2.0, 5.0):
            self.assertAlmostEqual(cross_section("HeII", E_HEII * x) * 4.0
                                   / cross_section("HI", E_HI * x), 1.0, delta=0.01)


class Recombination(unittest.TestCase):
    def test_hydrogen_at_ten_thousand_kelvin(self):
        # Osterbrock & Ferland 2006, Table 2.1: 4.18e-13 (A), 2.59e-13 (B). Hui &
        # Gnedin's case A fit, to Ferland et al. 1992, is quoted to 2%; it gives
        # 4.30e-13 here.
        self.assertAlmostEqual(recombination_coefficient("HII_A", 1e4) / 4.18e-13, 1.0, delta=0.03)
        self.assertAlmostEqual(recombination_coefficient("HII_B", 1e4) / 2.59e-13, 1.0, delta=0.01)

    def test_case_b_below_case_a(self):
        for T in (3e3, 1e4, 3e4, 1e5):
            self.assertLess(recombination_coefficient("HII_B", T), recombination_coefficient("HII_A", T))
            self.assertLess(recombination_coefficient("HeIII_B", T), recombination_coefficient("HeIII_A", T))
            self.assertLess(recombination_coefficient("HeII_B", T), recombination_coefficient("HeII_A", T))

    def test_he_iii_is_scaled_hydrogen(self):
        # hydrogenic: alpha(Z, T) = Z alpha(1, T / Z^2)
        for T in (1e4, 4e4):
            self.assertAlmostEqual(recombination_coefficient("HeIII_A", T)
                                   / (2.0 * recombination_coefficient("HII_A", T / 4.0)), 1.0, delta=2e-3)

    def test_unknown_kind(self):
        with self.assertRaises(ValueError):
            recombination_coefficient("CII", 1e4)


class Absorbers(unittest.TestCase):
    def test_printed_forest_parameters(self):
        a = absorber_distribution("puchwein2019")
        # P19 Table 1, forest at z >= 1.56: log A 8.497, beta 1.6, gamma 2.85
        want = 8.497 - 1.6 * 14.0 + 2.85 * math.log10(4.0)
        self.assertAlmostEqual(a.log_f(14.0, 3.0), want, places=9)
        # and below z = 1.56: log A 9.595, gamma 0.16
        want = 9.595 - 1.6 * 14.0 + 0.16 * math.log10(2.0)
        self.assertAlmostEqual(a.log_f(14.0, 1.0), want, places=9)

    def test_lyman_limit_range_joins_neighbours(self):
        for name in ABSORBERS:
            a = absorber_distribution(name)
            lo, hi = ABSORBERS[name]["lls"]
            for z in (0.5, 2.0, 4.0):
                self.assertAlmostEqual(a.log_f(lo + 1e-9, z), a.log_f(lo, z), places=6)
                self.assertAlmostEqual(a.log_f(hi - 1e-9, z), a.log_f(hi, z), places=6)
                self.assertGreater(a.lls_slope(z), 0.0)

    def test_scale_and_nodes(self):
        a, b = absorber_distribution("puchwein2019"), absorber_distribution("puchwein2019", 2.0)
        for x, y in zip(a.nf_nodes(3.0), b.nf_nodes(3.0)):
            self.assertAlmostEqual(y, 2.0 * x, delta=1e-12 * abs(y))
        self.assertEqual(sum(absorber_distribution("puchwein2019", 0.0).nf_nodes(3.0)), 0.0)
        fine = absorber_distribution("puchwein2019", 1.0, 12)
        self.assertGreater(len(fine.n), len(a.n))
        with self.assertRaises(ValueError):
            absorber_distribution("nope")


class Transfer(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.bg = Background()

    def test_transparent_universe(self):
        """No absorbers and constant emissivity: J_912 is a single integral."""
        eps0, alpha, z_max = 1e24, 1.5, 4.0
        u = UVBackground(lambda z: [(eps0, alpha, 1000.0)], None, self.bg,
                         absorber_scale=0.0, z_max=z_max, resolution=140)
        x_top = u.K * u.dx
        # the grid shape holds the photon number of the power law exactly
        shape = u._shape(alpha, 1000.0)
        norm = shape[0]
        for z in (0.0, 1.0, 3.0):
            k = round(math.log1p(z) / u.dx)
            x = k * u.dx
            n = 4000
            h = (x_top - x) / n
            tot = 0.0
            for i in range(n + 1):
                xp = x + i * h
                f = math.exp(-alpha * (xp - x)) / self.bg.H(math.exp(-xp))
                tot += f * (0.5 if i in (0, n) else 1.0)
            want = C_CM * eps0 * norm / (4.0 * math.pi * MPC_CM ** 3) * tot * h * math.exp(3 * x)
            self.assertAlmostEqual(u.J[k][0] / want, 1.0, delta=2e-4)

    def test_opaque_limit(self):
        """With many absorbers each step absorbs locally: I = S / a."""
        u = UVBackground(lambda z: [(1e24, 1.0, 1000.0)], None, self.bg,
                         absorber_scale=1e4, z_max=3.0, resolution=40,
                         recombination_emission=False)
        for z in (0.5, 2.0):
            k = round(math.log1p(z) / u.dx)
            zk = u.z[k]
            H = self.bg.H(1.0 / (1.0 + zk))
            S = u._source(zk, H)[0]
            a = C_CM / (H * u.mfp_nodes[k][0] * MPC_CM)
            self.assertAlmostEqual(u.J[k][0] / ((1.0 + zk) ** 3 * S / a), 1.0, delta=0.02)

    def test_mean_free_path_scales_with_absorbers(self):
        def mfp(scale):
            u = UVBackground(lambda z: [(1e24, 1.5, 1000.0)], None, self.bg,
                             absorber_scale=scale, z_max=3.0, resolution=30)
            return u.mean_free_path(2.0)["912"]
        self.assertAlmostEqual(mfp(1.0) / mfp(2.0), 2.0, places=9)

    def test_argument_checks(self):
        em = lambda z: []
        for kw in (dict(helium_fraction=0.6), dict(resolution=10), dict(z_max=0.1),
                   dict(e_max_ev=100.0), dict(absorber_scale=-1.0), dict(absorbers="nope")):
            with self.assertRaises(ValueError):
                UVBackground(em, None, self.bg, **kw)
        u = UVBackground(em, None, self.bg, z_max=1.0, resolution=20)
        with self.assertRaises(ValueError):
            u.rates(2.0)


class FromSources(unittest.TestCase):
    def test_rows_for_igm(self):
        u = small_run()
        rows = u.uvb_table()
        self.assertEqual(rows[0][0], 0.0)
        self.assertTrue(all(len(r) == 7 for r in rows))
        self.assertTrue(all(b[0] > a[0] for a, b in zip(rows, rows[1:])))
        self.assertTrue(all(v > 0.0 for r in rows for v in r[1:]))
        gas = IntergalacticGas(uvb=rows)
        self.assertGreater(gas.state(3.0)["x_HII"], 0.99)
        self.assertTrue(3000.0 < gas.T(2.0) < 30000.0)

    def test_excess_energy_and_spectrum(self):
        u = small_run()
        e = u.excess_energy(3.0)
        self.assertTrue(0.0 < e["HI"] < e["HeII"])
        spec = u.spectrum(3.0)
        self.assertAlmostEqual(spec[0][0], E_HI, places=9)
        self.assertTrue(all(j >= 0.0 for _, j in spec))

    def test_options_move_the_right_way(self):
        base = small_run()
        no_rec = small_run(recombination_emission=False)
        no_he = small_run(absorber_helium=False)
        self.assertGreater(base.rates(3.0)["Gamma_HI"], no_rec.rates(3.0)["Gamma_HI"])
        self.assertGreater(no_he.mean_free_path(2.0)["228"], base.mean_free_path(2.0)["228"])
        self.assertGreaterEqual(no_he.rates(2.0)["Gamma_HeII"], base.rates(2.0)["Gamma_HeII"])

    def test_reionization_must_match_sources(self):
        src = IonizingSources()
        other = SourceReionization(IonizingSources(escape_fraction=0.1))
        with self.assertRaises(ValueError):
            from_sources(src, reionization=other)

    def test_before_overlap_rates_are_small(self):
        u = small_run()
        self.assertLess(u.rates(7.5)["Gamma_HI"], 0.1 * u.rates(4.0)["Gamma_HI"])


class TestEdgeRounding(unittest.TestCase):
    def test_edge_node_absorbs_whichever_way_it_rounds(self):
        """E_HI exp(j d) reaches the He II edge only to rounding, which depends on the C library."""
        edge = cross_section("HeII", E_HEII)
        self.assertGreater(edge, 1e-18)
        self.assertAlmostEqual(cross_section("HeII", math.nextafter(E_HEII, 0.0)) / edge, 1.0, places=12)
        self.assertEqual(cross_section("HeII", E_HEII * 0.999), 0.0)


@unittest.skipUnless(EVIDENCE.exists(), "no stored evidence")
class StoredEvidence(unittest.TestCase):
    def test_paired_slopes_against_radau(self):
        from validation.igm_check import data_redshifts
        data = evidence()
        for name in ("fiducial", "fit_evolving_joint"):
            g = data[name]["gas"]
            self.assertEqual([r["z"] for r in g["thermal_state"]], data_redshifts())
            for r, ref in zip(g["thermal_state"], g["slope"]["rows"], strict=True):
                self.assertEqual(r["z"], ref["z"])
                self.assertLess(abs(r["gamma"] - ref["gamma_radau"]), 1e-6)

    def test_same_model(self):
        sm = evidence()["same_model"]
        r = sm["rate_ratio_ranges"]
        for k in ("Gamma_HI", "heat_HI"):
            rng = r["3.0<=z<=5.5 (hydrogen ionized)"][k]
            self.assertTrue(0.8 < rng["min"] <= rng["max"] < 1.2, (k, rng))
        g = r["z<=2.3 (helium ionized)"]["Gamma_HI"]
        self.assertTrue(0.9 < g["min"] <= g["max"] < 1.1)
        m = sm["mean_free_path_ratio_ranges"]["3.0<=z<=5.5"]["ratio_912"]
        self.assertTrue(0.9 < m["min"] <= m["max"] < 1.1)
        self.assertAlmostEqual(sm["inputs"]["n_H0_cm3"] / 1.8827e-7, 1.0, delta=2e-3)

    def test_numerics(self):
        n = evidence()["numerics"]
        self.assertLess(n["transparent"]["worst"], 1e-3)
        for k in ("Gamma_HI_2p4", "mfp912_2p4"):
            self.assertLess(abs(n["resolution 280"][k]), 0.01)
            self.assertLess(abs(n["absorber nodes 12 per decade"][k]), 0.01)
            self.assertLess(abs(n["tolerance 1e-9"][k]), 1e-4)

    def test_records(self):
        e = evidence()
        for label in ("fiducial", "fit_evolving_joint"):
            d = e[label]["data"]
            for sect in ("Gamma_HI", "mean_free_path"):
                for name, v in d[sect].items():
                    self.assertEqual(len(v["rows"]), v["n"])
                    self.assertAlmostEqual(v["chi2"], sum(r["pull"] ** 2 for r in v["rows"]), places=9)
            g = e[label]["gas"]
            self.assertTrue(0.03 < g["planck2018"]["tau"] < 0.09)


if __name__ == "__main__":
    unittest.main()
