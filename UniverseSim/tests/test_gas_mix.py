"""Tests of the gas followed patch by patch, and the stored evidence of
validation/gas_mix_check.py (runs/gas_mix_check.json)."""

import json
import math
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "gas_mix_check.json"


def _check():
    try:
        import numpy  # noqa: F401
        import scipy  # noqa: F401
    except ImportError:
        raise unittest.SkipTest("needs numpy and scipy")
    from validation import gas_mix_check
    return gas_mix_check


def _evidence():
    return json.loads(EVIDENCE.read_text(encoding="utf8"))


class Light(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c = _check()

    def test_heat_of_a_bubble(self):
        """Against a sum over the spectrum, photon by photon."""
        import numpy as np
        E = np.geomspace(self.c.HE2, self.c.E_HARD, 200001)
        for index in (0.7, 1.0, 1.29, 1.8):
            n = E ** (-index - 1.0)
            mean = np.trapezoid(n * (E - self.c.HE2), E) / np.trapezoid(n, E)
            heat, share = self.c.bubble_heat(index)
            self.assertAlmostEqual(heat, float(mean), places=4)
            self.assertAlmostEqual(share, 1.0 - (self.c.E_HARD / self.c.HE2) ** -index, places=12)

    def test_only_hard_photons_before_the_bubble(self):
        table = [[z, 1e-12, 1e-11, 1e-12, 1e-11, 1e-14, 1e-12] for z in (0.0, 3.0, 4.0, 4.5, 5.0, 6.0, 8.0, 12.0, 15.0)]
        hard = [[1e-15, 1e-13]] * len(table)
        rows = self.c.parcel_table(table, hard, 7.2, 5.27, 4.4, 30.0)
        z = [r[0] for r in rows]
        self.assertTrue(all(a < b for a, b in zip(z, z[1:])))
        self.assertAlmostEqual(z[-1], 7.2)
        for r in rows:
            if 4.4 < r[0] < 7.15:
                self.assertAlmostEqual(r[5], 1e-15, places=25)
            elif r[0] < 4.37:
                self.assertAlmostEqual(r[5], 1e-14, places=24)
        burst = [r for r in rows if 4.38005 < r[0] <= 4.4]
        self.assertTrue(burst and all(math.isclose(r[6] / r[5], 30.0) for r in burst))
        self.assertTrue(all(math.isclose(r[2] / r[1], 5.27) for r in rows[-2:]))


class Mix(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c, cls.r = _check(), _evidence()
        cls.P = cls.c.Parcels(cls.r["family"])

    def test_one_date_gives_that_parcel(self):
        import numpy as np
        fam, P, main = self.r["family"], self.P, self.c.MAIN
        for i, z_gas in enumerate(self.c.Z_GAS[1:-1], 1):
            row = fam["dim"][main][i]
            with np.errstate(invalid="ignore"):                                              # not ionized yet
                gas = P.gas(P.shares(z_gas=z_gas), None, row["front"])
            for z, stored in zip(P.z, row["rows"]):
                if stored is not None and z_gas > z + self.c.rt.SETTLE + 0.05:
                    self.assertAlmostEqual(gas[z][0] / stored[0], 1.0, delta=0.003, msg=(z_gas, z))
                    self.assertAlmostEqual(gas[z][1], stored[1], delta=0.004, msg=(z_gas, z))

    def test_each_front_gives_its_own_parcels(self):
        P, i = self.P, self.c.Z_GAS.index(6.8)
        for d in self.r["family"]["dim"]:
            T0 = P.gas(P.shares(z_gas=6.8), None, d[i]["front"])[5.0][0]
            self.assertAlmostEqual(T0 / d[i]["rows"][P.z.index(5.0)][0], 1.0, delta=0.003)
        T = [P.gas(P.shares(z_gas=6.8), None, v)[5.0][0] for v in (1.2e4, 1.5e4, 2e4, 2.5e4, 3e4)]
        self.assertTrue(all(a < b for a, b in zip(T, T[1:])))

    def test_shares(self):
        P, c = self.P, self.c
        w = P.shares(lambda z: 1.0 if z > 9.0 else 0.0 if z < 6.0 else (z - 6.0) / 3.0)
        self.assertAlmostEqual(float(w.sum()), 1.0, places=12)
        self.assertAlmostEqual(float(w @ c.DATE), 7.5, delta=0.03)
        j, helium = P.z.index(4.2), lambda z: max(0.0, min(1.0, (6.0 - z) / 6.0))
        self.assertAlmostEqual(float(P.bubble_shares(j, helium).sum()), 1.0 - 0.7 ** P.soft, places=9)
        s, _, _ = P.patches(j, w, helium, P.weights(2e4))
        self.assertAlmostEqual(float(s.sum()), 1.0, places=12)

    def test_a_bubble_heats_the_gas(self):
        """The jump in a new bubble, against the solved parcel that is youngest."""
        P, j = self.P, self.P.z.index(3.98)
        self.assertTrue(7500.0 < P.jump < 9500.0)
        nodes, dt, _ = P.bubbles[j]
        self.assertEqual(nodes[0], 3.98)
        k = int(abs(self.c.DATE - 7.2).argmin())
        young = [float(dt[n][self.c.MAIN][k]) for n in range(3)]
        self.assertTrue(young[0] > young[1] > young[2] > 0.0)
        w = P.shares(z_gas=7.2)
        cold, warm = (P.gas(w, h)[4.2][0] for h in (None, lambda z: 0.15 if z < 4.6 else 0.0))
        self.assertGreater(warm, 1.03 * cold)

    def test_heat_goes_with_time(self):
        P = self.P
        early, late = (P.heat_per_mass(P.shares(z_gas=z), None) for z in (9.0, 6.5))
        self.assertTrue(all(a > b for a, b in zip(early, late)))
        self.assertTrue(early[0] > early[1] > early[2])
        self.assertAlmostEqual(P.heat_per_mass(P.shares(z_gas=5.5), None)[2], 0.0, places=6)   # after z = 6

    def test_joint_limits(self):
        c = self.c
        for z, ((t, u), inner, outer) in c.BOERA_JOINT.items():
            self.assertAlmostEqual(c.joint_pull(z, 1000.0 * t, u), 0.0, places=9)
            for i in (0, 5, 16):
                a = math.radians(20.0 * i)
                for r, want in ((inner[i], c.SIGMA_68), (outer[i], c.SIGMA_95)):
                    got = c.joint_pull(z, 1000.0 * (t + r * math.cos(a)), u + r * math.sin(a))
                    self.assertAlmostEqual(got, want, places=9)

    def test_fast_fronts_are_hot(self):
        """D'Aloisio et al. 2019 give 17,000-22,000 K for most of reionization
        and up to 25,000-30,000 K at its end."""
        T = [float(self.c.front_temperature(v)) for v in (1e3, 3e3, 1e4, 3e4)]
        self.assertTrue(all(a < b for a, b in zip(T, T[1:])))
        self.assertTrue(17000.0 < T[0] < 20000.0 and 28000.0 < T[-1] < 32000.0)

    def test_even_gas_is_seen_as_it_is(self):
        import numpy as np
        from immortalis.recombination import Recombination
        from validation import source_fit_check as sf
        base, _ = sf._context(sf.PARAMETER_SET)
        rec = Recombination(base.bg, helium_fraction=0.2454)
        one = self.c.seen(base.bg, rec, 5.0, 0.16, np.ones(1), np.array([math.log(9e3)]), np.array([1.3]))
        self.assertAlmostEqual(one["T0_seen"] / 9e3, 1.0, places=9)
        self.assertAlmostEqual(one["rate_over_even"], 1.0, places=6)
        two = self.c.seen(base.bg, rec, 5.0, 0.16, np.array([0.5, 0.5]), np.log([6e3, 1.35e4]), np.array([1.3, 1.3]))
        self.assertAlmostEqual(two["T0_mean"] / 9e3, 1.0, places=9)
        self.assertGreater(two["T0_seen"], 1.05 * 9e3)                                      # hot gas lets more through


class Fit(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c, cls.r = _check(), _evidence()

    def test_the_fit_is_the_lowest(self):
        r, best = self.r, self.r["fit"]["chi2_total"]
        self.assertGreaterEqual(min(q["chi2_total"] for q in r["profiles"]["kappa"]["points"]), best - 1e-9)
        self.assertLess(max(s["chi2_total"] for s in r["starts"]) - best, 0.5)
        self.assertEqual(r["fit"]["at_bound"], [])
        self.assertEqual(r["fit"]["n_free"], 10)

    def test_the_front_changes_the_fit_smoothly(self):
        q = self.r["profiles"]["front_temperature"]
        low = min(q["points"], key=lambda v: v["chi2_total"])
        after = [v["chi2_total"] for v in q["points"] if v["value"] >= low["value"]]
        self.assertTrue(all(a <= b + 0.05 for a, b in zip(after, after[1:])))

    def test_counting_the_helium_cools_the_gas(self):
        s = self.r["steps"]
        old, dim, new, hot = (s[k] for k in ("all light on the helium", "only hard light outside the bubbles",
                                             "bubbles as counted", "fronts as fast as in the box"))
        for z in ("4.2", "4.6", "5"):
            self.assertTrue(dim["T0"][z] < new["T0"][z] < old["T0"][z])
            self.assertLess(new["T0"][z], hot["T0"][z])
        self.assertLess(new["chi2"], old["chi2"])

    def test_parcels_hardly_change_with_the_new_light(self):
        a, b = self.r["own_gas"]["T0"], self.r["own_gas_new_light"]["T0"]
        for z in ("4.2", "4.6", "5", "5.4"):
            self.assertAlmostEqual(a[z] / b[z], 1.0, delta=0.02)

    def test_box_still_fits(self):
        b = self.r["box"]
        self.assertAlmostEqual(b["radius_cmpc"] / b["used"]["radius_cmpc"], 1.0, delta=0.05)

    def test_dates_plane(self):
        p = self.r["dates_box"]["main"]["plane"]
        self.assertTrue(all(len(row) == 2 * len(p["rows"]) for row in p["rows"]))
        z = [p["z0"] + p["step"] * int(row[i:i + 2], 16) for row in p["rows"] for i in range(0, len(row), 2)]
        self.assertAlmostEqual(sum(z) / len(z), self.r["dates_box"]["main"]["date_by_volume"], delta=0.35)

    def test_limits_on_neutral_gas(self):
        for q in self.r["limits"]:
            if q["kind"] != "value":
                off = (q["model"] - q["value"]) / q["sigma"] * {"at most": 1, "at least": -1}[q["kind"]]
                self.assertLess(off, 1.0, (q["source"], q["z"]))


if __name__ == "__main__":
    unittest.main()
