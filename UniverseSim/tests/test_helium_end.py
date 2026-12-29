"""Tests of the end of helium reionization from counted photons, of the
modules behind validation/helium_end_check.py (the box of quasars, the
gas of many patches, the helium forest, the X-ray light, the solver in
numpy), and of its stored evidence (runs/helium_end_check.json)."""

import json
import math
from pathlib import Path
import unittest

from immortalis.cosmology import Background
from immortalis.ionizing_sources import IonizingSources
from immortalis.uv_background import E_HEII, E_HI, NEUTRAL_END, UVBackground

ROOT = Path(__file__).resolve().parents[1]
EVIDENCE = ROOT / "runs" / "helium_end_check.json"
PLANCK, MPC = 6.62607015e-27, 3.0856775814913673e24
PATHS = ((0.001, 3000.0, 0.9), (0.03, 500.0, 0.8), (0.3, 80.0, 0.7), (1.0, 20.0, 0.5))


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


def _counted(quasars=2.4e24, top=1000.0, **kw):
    """Steady light: galaxies that ionize hydrogen by z = 6.7, and quasars. Hydrogen and
    helium follow from the counted photons."""
    kw = {**dict(island_radius_cmpc=5.0, z_max=8.0, z_min=2.0, resolution=40, count_photons=True,
                 count_helium=True, helium_paths=PATHS), **kw}
    return UVBackground(lambda z: [(2.5e25, 2.0, 54.4), (quasars, 1.5, top)], None, Background(), **kw)


class Breaks(unittest.TestCase):
    """A spectrum of several power laws."""

    INDEX = ((54.43, 2.3), (248.0, 0.9))

    def level(self, e, alpha=1.2):
        """f_nu over that at 13.6 eV."""
        f, low, a = 1.0, E_HI, alpha
        for top, up in self.INDEX:
            if e <= top:
                break
            f, low, a = f * (top / low) ** -a, top, up
        return f * (e / low) ** -a

    def photons(self, low, high, n=40000):
        d = math.log(high / low) / n
        return d * sum(self.level(low * math.exp((i + 0.5) * d)) for i in range(n))

    def test_the_solver_holds_the_photons(self):
        u = _counted(z_max=3.0, z_min=2.5, resolution=70)
        s = u._shape(1.2, 1000.0, *(v for p in self.INDEX for v in p))
        self.assertAlmostEqual(sum(a * w for a, w in zip(s, u.w["HI"])) / self.photons(E_HI, 1000.0), 1.0, places=6)
        for j in (10, 60, 100, 160, 205):
            self.assertAlmostEqual(s[j] / s[0] / self.level(u.E[j]), 1.0, delta=1e-9)

    def test_the_sources_count_the_same(self):
        e, up = zip(*self.INDEX)
        src = IonizingSources(quasar_alpha=1.2, quasar_break_ev=e, quasar_alpha_high=up)
        tail = self.level(1e5) / 0.9
        per = src.epsilon_912(3.0) / PLANCK
        for band, low in (("all", E_HI), ("He", 4.0 * E_HI)):
            self.assertAlmostEqual(src.n_dot_quasars(3.0, band) / per / (self.photons(low, 1e5) + tail), 1.0, delta=3e-4)

    def test_one_break_or_a_list_of_one(self):
        a = IonizingSources(quasar_break_ev=54.43, quasar_alpha_high=2.0)
        b = IonizingSources(quasar_break_ev=(54.43,), quasar_alpha_high=(2.0,))
        for band in ("all", "H", "He"):
            self.assertAlmostEqual(a.n_dot_quasars(3.0, band) / b.n_dot_quasars(3.0, band), 1.0, places=12)

    def test_bad_values(self):
        for e, up in (((54.4, 54.4), (2.0, 1.0)), ((248.0, 54.4), (2.0, 1.0)), ((54.4,), (2.0, 1.0)),
                      ((10.0,), (2.0,)), ((54.4,), (0.0,)), ((), ())):
            with self.assertRaises(ValueError, msg=(e, up)):
                IonizingSources(quasar_break_ev=e, quasar_alpha_high=up)


class HeliumStep(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.u = _counted(z_max=3.0, z_min=2.5, resolution=20)

    def test_path_between_points(self):
        for v, l, g in PATHS:
            got = self.u._helium_path(v)
            self.assertAlmostEqual(got[0] / l, 1.0, places=12)
            self.assertAlmostEqual(got[1] / g, 1.0, places=12)
        l, g = self.u._helium_path(math.sqrt(0.03 * 0.3))
        self.assertAlmostEqual(l, math.sqrt(500.0 * 80.0), places=8)
        self.assertAlmostEqual(g, math.sqrt(0.8 * 0.7), places=12)

    def test_shared_photons(self):
        """(1 + g kappa l) dV = -dN, beside many small steps of its own."""
        u = self.u
        for v0, used, clouds in ((0.9, 0.5, 0.0), (0.8, 1.0, 0.01), (0.2, 0.6, 0.02), (0.02, 0.1, 0.03)):
            n, v = 20000, v0
            for _ in range(n):
                def slope(x):
                    l, g = u._helium_path(x)
                    return -1.0 / (1.0 + g * clouds * l)
                v += used / n * slope(v + 0.5 * used / n * slope(v))
            self.assertAlmostEqual(u._helium_step(v0, used, clouds) / v, 1.0, delta=1e-5)
        self.assertEqual(u._helium_step(0.1, 0.2, 0.0), 0.0)
        self.assertEqual(u._helium_step(0.0, 0.2, 0.01), 0.0)


class CountedHelium(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.u = _counted()

    def steps(self, value):
        """(node, integral of value(node) over time since the start)."""
        u, total = self.u, 0.0
        last, H = value(u.K - 1), u.bg.H(1.0 / (1.0 + u.z[u.K]))           # the first step takes its end
        for k in range(u.K - 1, u.k_min - 1, -1):
            now, H1 = value(k), u.bg.H(1.0 / (1.0 + u.z[k]))
            total += 0.5 * (now / H1 + last / H) * u.dx
            last, H = now, H1
            yield k, total

    def test_photons_at_the_edge_make_the_bubbles(self):
        u = self.u
        for k, total in self.steps(lambda k: u.light_nodes[k]["edge"] / u.he2_nodes[k]):
            if u.outside_nodes[k] < 0.3:
                break
        self.assertAlmostEqual(total / (1.0 - u.outside_nodes[k]), 1.0, delta=0.03)

    def test_hard_photons_ionize_the_rest_evenly(self):
        u = self.u
        for k, total in self.steps(lambda k: u.light_nodes[k]["Gamma"]):
            if k % 20 == 0:
                self.assertAlmostEqual(u.he2_nodes[k] / math.exp(-total), 1.0, delta=1e-3)
        self.assertTrue(0.05 < u.he2_nodes[u.k_min] < 0.99)

    def test_no_photon_is_lost(self):
        """Emitted and returned light is absorbed, redshifted away, or still on its way."""
        u, js, jm = self.u, self.u.j_split, self.u.j_he2

        def on_its_way(k):
            """Photons per hydrogen atom at a node. J of the light in the bubbles is that there."""
            q = 1.0 - u.outside_nodes[k]
            total = sum(j * w * (q if jm <= i < js else 1.0) for i, (j, w) in enumerate(zip(u.J[k], u.w["HI"])))
            return 4.0 * math.pi * total / (PLANCK * 2.99792458e10 * u.n_H0 * (1.0 + u.z[k]) ** 3)
        for z in (4.0, 3.5, 2.8, 2.3):
            k = int(round(math.log1p(z) / u.dx))
            b = u.photon_budget(z)
            spent = b["clouds_hydrogen"] + b["clouds_helium"] + b["neutral"] + b["redshifted"]
            growth = (on_its_way(k - 1) - on_its_way(k + 1)) / (2.0 * u.dx) * u.bg.H(1.0 / (1.0 + u.z[k]))
            self.assertAlmostEqual((spent + growth) / (b["emitted"] + b["returned"]), 1.0, delta=0.02, msg=z)

    def test_every_photon_counts_without_clouds(self):
        """No clouds, light that meets He II at once and none above the split: the bubbles
        hold as many atoms as photons were made."""
        eps, z = 1.5e24, 5.0
        u = _counted(eps, top=149.0, absorber_scale=0.0, z_min=4.5, resolution=60,
                     helium_paths=((0.001, 1.0, 1.0), (1.0, 1.0, 1.0)))
        k = int(math.log1p(z) / u.dx)
        z = u.z[k]
        made = eps / PLANCK / 1.5 * ((E_HEII / E_HI) ** -1.5 - (149.0 / E_HI) ** -1.5)
        n, top = 4000, u.z[u.K]
        h = (top - z) / n
        t = sum(h / (u.bg.H(1.0 / (1.0 + v)) * (1.0 + v)) for v in (z + (i + 0.5) * h for i in range(n)))
        photons = made * t / (u.n_He0 * MPC ** 3)
        self.assertTrue(0.3 < photons < 0.9)
        self.assertAlmostEqual((1.0 - u.outside(z)) / photons, 1.0, delta=0.03)
        self.assertAlmostEqual(u.he2_outside(z), 1.0, places=9)

    def test_history(self):
        u = self.u
        zs = [2.0 + 0.05 * i for i in range(121)]
        v = [u.outside(z) for z in zs]
        self.assertTrue(all(a <= b for a, b in zip(v, v[1:])))
        self.assertTrue(2.2 < u.z_helium_end < 3.0)
        self.assertEqual((u.outside(9.0), u.outside(u.z_helium_end - 1e-6), u.he2_outside(9.0)), (1.0, 0.0, 1.0))
        self.assertAlmostEqual(u.outside(u.z_helium_end + 1e-9), NEUTRAL_END, places=6)
        self.assertGreater(u.outside(4.0), u.x_HI(4.0))
        for z in (2.5, 3.5, 5.0):
            want = (1.0 - u.outside(z)) + (u.outside(z) - u.x_HI(z)) * (1.0 - u.he2_outside(z))
            self.assertAlmostEqual(u.Q_HeIII(z), want, places=12)

    def test_finer_steps_agree(self):
        fine = _counted(resolution=80)
        self.assertAlmostEqual(self.u.z_helium_end, fine.z_helium_end, delta=0.03)
        for z in (2.8, 3.2, 4.0):
            self.assertAlmostEqual(self.u.outside(z), fine.outside(z), delta=0.02)

    def test_clouds_and_long_paths_delay_the_end(self):
        more = _counted(absorber_scale=1.3)
        far = _counted(helium_paths=tuple((v, 2.0 * l, g) for v, l, g in PATHS))
        thin = _counted(helium_paths=tuple((v, l, 0.5 * g) for v, l, g in PATHS))
        self.assertLess(more.z_helium_end, self.u.z_helium_end - 0.03)
        self.assertLess(far.z_helium_end, self.u.z_helium_end - 0.03)
        self.assertGreater(thin.z_helium_end, self.u.z_helium_end + 0.03)
        self.assertIsNone(_counted(1e24).z_helium_end)

    def test_off_by_default(self):
        u = UVBackground(lambda z: [(1e25, 1.5, 1000.0)], lambda z: (1.0, 0.3), Background(), z_max=6.0, z_min=4.0,
                         resolution=20, count_photons=True, island_radius_cmpc=5.0)
        self.assertFalse({"count_helium", "helium_paths", "helium_split_ev"} & set(u.summary()))
        self.assertIsNone(u.z_helium_end)
        self.assertEqual(u.he2_outside(5.0), 1.0)
        s = self.u.summary()
        self.assertEqual((s["count_helium"], s["z_helium_end"], s["helium_paths"]),
                         (True, self.u.z_helium_end, [list(p) for p in PATHS]))

    def test_bad_values(self):
        for bad in (dict(helium_paths=None), dict(count_helium=False), dict(count_photons=False),
                    dict(helium_island_radius_cmpc=4.0), dict(helium_split_ev=50.0), dict(helium_split_ev=5e3),
                    dict(helium_paths=PATHS[:1]), dict(helium_paths=PATHS[:-1]), dict(helium_paths=PATHS[::-1]),
                    dict(helium_paths=((0.1, 0.0, 1.0), (1.0, 5.0, 1.0))), dict(helium_paths=((0.1, 5.0), (1.0, 5.0)))):
            with self.assertRaises(ValueError, msg=str(bad)):
                _counted(z_max=3.0, z_min=2.5, resolution=20, **bad)


class Fast(unittest.TestCase):
    def test_numpy_gives_the_same(self):
        """The versions for fits beside the solver itself."""
        f = _module("fast_solver")
        plain = _counted(resolution=30, z_min=2.4, absorber_response=(4.6, 1e-12, 0.6))
        with f.fast():
            quick = _counted(resolution=30, z_min=2.4, absorber_response=(4.6, 1e-12, 0.6))
        self.assertIs(UVBackground._absorber_state, f.PLAIN["_absorber_state"])
        self.assertAlmostEqual(plain.z_helium_end, quick.z_helium_end, places=9)
        for k in range(plain.k_min, plain.K):
            for a, b in zip(plain.J[k], quick.J[k]):
                self.assertTrue(math.isclose(a, b, rel_tol=1e-8), (k, a, b))


class Box(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.b = _module("helium_box")

    def test_a_growing_sphere(self):
        """A quasar in even gas: one ion for each photon, and the mean way to the edge of
        a sphere that grows to R is 3 R / 4."""
        import numpy as np
        n, photons, rng = 40, 9000.0, np.random.default_rng(1)
        need = np.ones((n, n, n))
        way = rng.standard_normal((60000, 3))
        way /= np.sqrt((way ** 2).sum(axis=1))[:, None]
        path, taken, lost = self.b.fly(np.full((60000, 3), 0.5 * n), way, np.full(60000, photons / 60000), need, 0.0,
                                       0.5, 3.0, rng)
        self.assertAlmostEqual(taken / photons, 1.0, delta=0.01)
        self.assertAlmostEqual(float((1.0 - need).sum()) / taken, 1.0, delta=1e-3)
        self.assertEqual(lost, 0.0)
        R = 3.0 * (3.0 * photons / (4.0 * math.pi)) ** (1.0 / 3.0)
        self.assertAlmostEqual(path / photons / (0.75 * R), 1.0, delta=0.03)

    def test_clouds_take_their_share(self):
        import numpy as np
        n, rng = 32, np.random.default_rng(2)
        need = np.zeros((n, n, n))                                        # nothing but clouds
        way = rng.standard_normal((20000, 3))
        way /= np.sqrt((way ** 2).sum(axis=1))[:, None]
        path, taken, lost = self.b.fly(rng.random((20000, 3)) * n, way, np.full(20000, 0.05), need, 0.02, 0.8, 5.0, rng)
        self.assertEqual(taken, 0.0)
        self.assertAlmostEqual(lost / 1000.0, 1.0, delta=0.03)
        self.assertAlmostEqual(path / lost, 1.0 / 0.02, delta=1e-3)

    def test_light_of_many_quasars(self):
        """In a clear box the mean light is what the quasars give times the path 1 / kappa."""
        import numpy as np
        n, cell, kappa, rng = 40, 5.0, 0.06, np.random.default_rng(3)
        where = rng.random((300, 3)) * n
        points = rng.random((2000, 3)) * n
        light = self.b.flux(points, where, np.ones(300), np.zeros((n, n, n), dtype=bool), kappa, cell, along=4)
        self.assertAlmostEqual(float(light.mean()) * kappa / (300 / (n * cell) ** 3), 1.0, delta=0.08)
        wall = np.zeros((n, n, n), dtype=bool)
        wall[:, :, ::4] = True
        self.assertLess(self.b.flux(points, where, np.ones(300), wall, kappa, cell).mean(), 0.5 * light.mean())

    def test_a_small_box(self):
        """What the packets lose is what the gas and the clouds take, and the bubbles end."""
        import numpy as np
        from validation import island_box as ib
        rng = np.random.default_rng(4)
        field = rng.standard_normal((32, 32, 32)).astype(np.float32) * 0.3

        class Matter:
            linear, density = field, np.exp(field - 0.045)
        zs = np.linspace(2.0, 7.5, 40)
        rows = [dict(z=z, H=7e-18 * ((1 + z) / 4) ** 1.5, made=2e-17, clouds=0.012, he2=1.0) for z in zs]
        out = self.b.run(self.b.Model(rows), Matter, 200.0, seed=3, packet=4.0, looks=(0.6, 0.2))
        self.assertTrue(2.0 < out["end"] < 5.0)
        flown = [r for r in out["rows"] if "taken" in r]
        for r in flown:
            self.assertAlmostEqual(r["taken"] + r["clouds"], r["made"], delta=0.05 * r["made"])
        # the share of space falls, and mass goes with the photons taken
        self.assertTrue(all(a["v"] >= b["v"] for a, b in zip(flown, flown[1:])))
        used = sum(r["taken"] for r in flown[:-1])
        self.assertAlmostEqual(flown[0]["m"] - flown[-1]["m"], used, delta=2e-3)
        self.assertEqual(len([q for q in out["looks"] if q["v"] > 0.0]), 2)
        self.assertEqual(ib.C_MPC > 0.0, True)

    def test_quasars_of_the_luminosity_function(self):
        """The light of the drawn quasars, and the numbers beside Kulkarni et al. 2019, whose
        Table 3 the function holds: the break at z = 3 is near -26."""
        import numpy as np
        q = self.b.Quasars()
        number, light = q.at(3.0)
        draw = q.draw(3.0, 200000, np.random.default_rng(5))
        self.assertAlmostEqual(float(draw.mean()) / (light / number), 1.0, delta=0.02)
        self.assertAlmostEqual(np.polynomial.chebyshev.chebval(4.0, self.b.LF[1]), -26.4, delta=0.5)


class Patches(unittest.TestCase):
    """The gas of many patches beside the parcels that igm.py followed one by one for
    gas_mix_check, in the same light."""

    @classmethod
    def setUpClass(cls):
        cls.g = _module("patch_gas")
        import numpy as np
        from immortalis.recombination import Recombination
        from validation import source_fit_check as sf
        cls.r = json.loads((ROOT / "runs" / "gas_mix_check.json").read_text(encoding="utf8"))
        base, _ = sf._context(cls.r["parameter_set"])
        rec = Recombination(base.bg, helium_fraction=cls.r["helium_mass_fraction"])
        light = cls.r["light"]
        T, H = np.array(light["table"]), np.array(light["hard"])
        cls.table = dict(z=T[:, 0], bubble=T[:, 1:7], outside=np.concatenate([T[:, 1:5], H], axis=1),
                         edge=np.full(len(T), light["heat_ev"]))
        cls.make = staticmethod(lambda **kw: cls.g.PatchGas(base.bg, rec.n_H0 * 1e-6, rec.fHe, cls.table, **kw))
        cls.p = cls.make(z_min=1.75)

    def at(self, z, z_gas, z_helium=None):
        """T0 and gamma of gas with one date, and with a bubble of a date."""
        import numpy as np
        p = self.p
        k, t = p.node(z)
        out = []
        for q in (k, k + 1):
            a = np.log(p.T_out[q])
            if z_helium is not None:                                      # between the two bubbles around the date
                b = int(np.searchsorted(-p.bubble_dates, -z_helium)) - 1
                s = (p.bubble_dates[b] - z_helium) / (p.bubble_dates[b] - p.bubble_dates[b + 1])
                a = (1.0 - s) * np.log(p.T_in[q][:, b]) + s * np.log(p.T_in[q][:, b + 1])
            ok = np.isfinite(a[0])
            g = 1.0 + (a[1] - a[0]) / p.ln_density[q]
            out.append([np.interp(z_gas, p.dates[ok][::-1], v[ok][::-1]) for v in (a[0], g)])
        lt, g = ((1.0 - t) * a + t * b for a, b in zip(*out))
        return math.exp(lt), g

    def compare(self, rows, least):
        off = []
        for z, z_gas, z_helium, stored in rows:
            T0, g = self.at(z, z_gas, z_helium)
            self.assertAlmostEqual(T0 / stored[0], 1.0, delta=0.02, msg=(z, z_gas, z_helium))
            self.assertAlmostEqual(g, stored[1], delta=0.012, msg=(z, z_gas, z_helium))
            off.append((T0 / stored[0] - 1.0) ** 2)
        self.assertGreater(len(rows), least)
        self.assertLess(math.sqrt(sum(off) / len(off)), 0.006)

    def test_outside_the_bubbles(self):
        rows = []
        for name, main in (("family", 1), ("family_low", 0)):
            f = self.r[name]
            self.assertEqual(f["fronts"][main], 5.27)                     # eV per hydrogen atom, 20,000 K
            rows += [(z, r["z_gas"], None, v) for r in f["dim"][main] for z, v in zip(f["z"], r["rows"])
                     if v is not None and r["z_gas"] > max(z + 0.2, 5.0)]
        self.compare(rows, 200)

    def test_in_the_bubbles(self):
        f = self.r["family_low"]
        self.compare([(z, r["z_gas"], r["z_helium"], v) for r in f["bubbles"][0] for z, v in zip(f["z"], r["rows"])
                      if v is not None and r["z_helium"] > z + 0.1], 300)

    def test_shares(self):
        p = self.p
        w = p.shares(lambda z: min(max((z - 5.0) / 4.0, 0.0), 1.0))
        outside = lambda z: min(max((z - 2.5) / 2.0, 0.0), 1.0)
        for z in (5.6, 5.0, 4.0, 3.3, 2.7, 2.2):
            s, lt, g = p.patches(z, w, outside)
            self.assertAlmostEqual(float(s.sum()), 1.0, places=9, msg=z)
            n = int((p.i_h <= p.node(z)[0]).sum()) + 1
            self.assertAlmostEqual(float(s[:n].sum()), outside(z), places=9, msg=z)
        # gas is the mean of ln T0, and the bubbles alone hold the rest of it
        s, lt, g = p.patches(3.3, w, outside)
        every, inside = (p.gas([3.3], w, outside, b)[3.3] for b in (False, True))
        n = int((p.i_h <= p.node(3.3)[0]).sum()) + 1
        self.assertAlmostEqual(math.log(every[0]), float(s @ lt), places=9)
        self.assertAlmostEqual(math.log(every[0]), float(s[:n] @ lt[:n]) + (1.0 - outside(3.3)) * math.log(inside[0]), places=9)

    def test_a_bubble_heats_the_gas(self):
        """Energy of the photons that stopped, shared by all particles."""
        import numpy as np
        p, f = self.p, self.p.fHe
        T, he = np.full((2, 3), 1e4), np.full((2, 3), 0.9)
        got = float(p.heated(T, he, 5)[0, 0])
        before, after = 2.0 + f * 2.1, 2.0 + 3.0 * f
        want = (1e4 * before + 2.0 / 3.0 * f * 0.9 * self.r["light"]["heat_ev"] / 8.617333e-5) / after
        self.assertAlmostEqual(got / want, 1.0, places=9)

    def test_smooth_with_redshift(self):
        """No steps where gas of a new date comes in."""
        p = self.p
        w = p.shares(lambda z: min(max((z - 5.2) / 4.0, 0.0), 1.0))
        zs = [5.3 + 0.02 * i for i in range(60)]
        t = [math.log(v[0]) for v in p.gas(zs, w, lambda z: 1.0).values()]
        bend = [a - 2.0 * b + c for a, b, c in zip(t, t[1:], t[2:])]
        self.assertLess(max(map(abs, bend)), 2e-3)

    def test_smaller_steps_agree(self):
        fine = self.make(z_min=1.75, step=0.5 * self.g.STEP, every=2 * self.g.EVERY)
        neutral, outside = lambda z: min(max((z - 5.0) / 4.0, 0.0), 1.0), lambda z: min(max((z - 2.6) / 2.0, 0.0), 1.0)
        zs = (2.0, 2.4, 3.0, 3.6, 4.2, 5.0)
        a, b = (p.gas(zs, p.shares(neutral), outside) for p in (self.p, fine))
        for z in zs:
            self.assertAlmostEqual(a[z][0] / b[z][0], 1.0, delta=0.003)
            self.assertAlmostEqual(a[z][1], b[z][1], delta=0.004)


class Forest(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.f = _module("helium_forest")
        cls.bg = Background()
        cls.at = cls.f.Forest(cls.bg, 1.9e-7, 0.082, 2.7)

    def test_line_strength(self):
        """He II at 304 A is hydrogen at 1216 A with a quarter of the wavelength."""
        self.assertAlmostEqual(self.f.SIGMA / (math.pi * 4.80320e-10 ** 2 / (9.10938e-28 * 2.99792458e10)
                                               * 0.4164 * 1215.67e-8), 0.25, delta=2e-4)

    def test_rate_and_depth(self):
        gas = (12000.0, 1.45)
        for d in (1.0, 2.0, 5.0):
            self.assertAlmostEqual(self.at.depth(10.0 ** self.at.rate(d, gas), gas), d, places=7)
        self.assertLess(self.at.rate(2.0, (15000.0, 1.45)), self.at.rate(2.0, gas))   # hot gas recombines slower

    def test_share_left_in_the_light(self):
        """Without light all helium keeps an electron. In strong light the share falls with it,
        and cooler gas, which recombines faster, keeps more."""
        gas = (14000.0, 1.3)
        self.assertGreater(self.at.left(1e-22, gas), 0.999)
        strong = self.at.left(3e-15, gas)
        self.assertTrue(1e-3 < strong < 0.02)
        self.assertAlmostEqual(self.at.left(6e-15, gas) / strong, 0.5, delta=0.02)
        self.assertGreater(self.at.left(3e-15, (9000.0, 1.3)), strong)

    def test_their_simulation(self):
        """Their two tests put its gas at 10,500 K with slope 1.55."""
        for d in (1.43, 1.95, 2.53):
            self.assertAlmostEqual(self.at.zero(d), self.at.rate(d, (10500.0, 1.55)), delta=0.012)
            a, b = (self.at.move(d, g) for g, _ in self.f.THEIR_TESTS)
            self.assertAlmostEqual(a - b, 0.3, delta=0.05)


class XRays(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.x = _module("quasar_xray")

    def test_continuous_evolution(self):
        for l in (43.0, 44.0, 45.0, 46.0):
            for z in (1.86, 3.0):
                a, b = (self.x.xray_function(l, z + d) for d in (-1e-9, 1e-9))
                self.assertAlmostEqual(a / b, 1.0, places=6)

    def test_light_of_a_power_law(self):
        """2-10 keV luminosity turned into light at 2 keV and back."""
        import numpy as np
        g = self.x.PHOTON_INDEX
        e = np.geomspace(2.0, 10.0, 20001)
        total = np.trapezoid((e / 2.0) ** (1.0 - g), e)                   # over the light at 2 keV per keV
        full, clear = self.x.from_xray_counts(3.0)
        lx = np.linspace(41.0, 47.0, 601)
        erg = np.trapezoid([self.x.xray_function(v, 3.0) * 10.0 ** v for v in lx], lx)
        self.assertAlmostEqual(full * self.x.HZ_PER_KEV * total / erg, 1.0, places=5)
        self.assertTrue(0.3 * full < clear < 0.8 * full)

    def test_spectra_reach_the_measured_light(self):
        c = _module("helium_end_check")
        for shape, (join, above) in c.SHAPES.items():
            x = [0.0] * len(c.NAMES)
            x[c.I_S], x[c.I_A], x[c.I_X] = -0.43, 1.2, -3.6
            s = c.bent(x, shape)
            e, up = (v if isinstance(v, tuple) else (v,) for v in (s["quasar_break_ev"], s["quasar_alpha_high"]))
            f, low, a = 10.0 ** x[c.I_S], E_HI, x[c.I_A]
            for top, b in zip(e, up):
                f, low, a = f * (top / low) ** -a, top, b
            if len(e) == 1:                                               # the X-ray index from the end of the grid on
                f, low, a = f * (join / low) ** -a, join, above
            f *= (self.x.E_X / low) ** -a
            self.assertAlmostEqual(math.log10(f), x[c.I_X], delta=2e-3, msg=shape)


class Study(unittest.TestCase):
    """The stored run of validation/helium_end_check.py."""

    @classmethod
    def setUpClass(cls):
        cls.c, cls.r = _module("helium_end_check"), _evidence()

    def test_the_fit_is_the_lowest(self):
        r, best = self.r, self.r["fit"]["chi2_total"]
        others = [q["chi2_total"] for v in r["profiles"].values() for q in v["points"]]
        self.assertGreaterEqual(min(others + [s["chi2_total"] for s in r["starts"]]), best - 1e-9)
        self.assertLess(max(s["chi2_total"] for s in r["starts"]) - best, 0.5)
        self.assertEqual((r["fit"]["at_bound"], r["fit"]["n_free"], r["fit"]["n_data"]), ([], 11, 116))

    def test_two_separate_causes(self):
        """The measured X-rays cure the heat and not the early end, the counted light the end
        and not the heat."""
        steps = self.r["ladder"]
        heat = {n: s["temperatures"]["Gaikwad2021"]["mean_ratio_T0"] for n, s in steps.items()}
        end = {n: s["done"] for n, s in steps.items()}
        for n in ("last study", "helium as before", "and the light counted"):
            self.assertGreater(heat[n], 1.12, n)
        for n in ("last study", "helium as before", "and the X-rays measured"):
            self.assertGreater(end[n], 3.0, n)
        self.assertLess(abs(heat["and the X-rays measured"] - 1.0), 0.05)
        self.assertLess(abs(heat[self.c.BEST] - 1.0), 0.05)
        self.assertLess(max(end["and the light counted"], end[self.c.BEST]), 2.75)
        best = steps[self.c.BEST]["chi2_total"]
        self.assertGreater(min(s["chi2_total"] for n, s in steps.items() if n != self.c.BEST), best + 8.0)

    def test_gas_clouds_take_more_photons_toward_the_end(self):
        """Of the photons above 54.4 eV, the share that ionizes helium: steady in the last study,
        where only recombination takes any, and falling in this one."""
        before, now = self.r["ladder"]["last study"], self.r["final"]
        early = [q for z, q in before["taken"].items() if float(z) > before["done"] + 0.2]
        self.assertGreater(len(early), 2)
        self.assertLess(max(early) - min(early), 0.02)
        falls = [q for _, q in sorted((float(z), q) for z, q in now["taken"].items())]
        self.assertTrue(all(a < b for a, b in zip(falls, falls[1:])))
        self.assertTrue(0.05 < falls[0] < 0.25 and 0.5 < falls[-1] < 0.9)
        self.assertGreater(now["photons_per_helium"]["end"], before["photons_per_helium"]["end"] + 0.8)

    def test_the_end_in_every_version(self):
        for n, v in self.r["variants"].items():
            self.assertTrue(2.3 < v["done"] < 2.9, n)
            self.assertEqual(v["at_bound"], [], n)

    def test_no_version_ends_as_abruptly_as_measured(self):
        """The helium left, beside the 68% ranges of Gaikwad et al. 2025 at z = 3.16 and 2.88."""
        for n, v in {**self.r["variants"], "final": self.r["final"]}.items():
            q = {w["z"]: w for w in v["left"]}
            inside = [q[z]["value"] - q[z]["minus"] < q[z]["model"] < q[z]["value"] + q[z]["plus"] for z in (3.16, 2.88)]
            self.assertFalse(all(inside), n)

    def test_boxes_agree(self):
        end = lambda b: sum(q["end"] for q in b["runs"]) / len(b["runs"])
        main = self.r["boxes"]["main"]
        for b in (self.r["boxes"]["smaller cells"], self.r["boxes"]["smaller box"], self.r["again"]):
            self.assertAlmostEqual(end(b), end(main), delta=0.05)
            for p, q in zip(b["paths"], main["paths"]):
                if 0.01 <= p[0] <= 0.75:                                  # the last quasars and the first differ more
                    self.assertAlmostEqual(math.log(p[1] / q[1]), 0.0, delta=0.15, msg=p[0])
        again = self.r["again"]["fit"]
        self.assertAlmostEqual(again["done"], self.r["ladder"][self.c.BEST]["done"], delta=0.03)
        self.assertLess(abs(again["chi2_total"] - self.r["fit"]["chi2_total"]), 2.0)

    def test_neutral_patches_still_fit(self):
        b = self.r["box"]
        self.assertAlmostEqual(b["radius_cmpc"] / b["used"]["radius_cmpc"], 1.0, delta=0.05)

    def test_finer_steps(self):
        a, b = (next(q for q in self.r["numerics"] if q["resolution"] == n) for n in (70, 210))
        self.assertAlmostEqual(a["helium_done"], b["helium_done"], delta=0.03)
        for z, t in a["T0"].items():
            self.assertAlmostEqual(t / b["T0"][z], 1.0, delta=0.02)
        self.assertLess(self.r["models"][self.c.BEST]["uv_background"]["summary"]["max_iterations"], 20)     # of 30

    def test_light_through_time(self):
        rows = self.r["light"]
        self.assertTrue(all(0.0 < q["typical"] <= q["mean"] for q in rows))
        for a, b in zip(rows, rows[1:]):                                  # toward earlier times
            self.assertLess(a["he2"], b["he2"])
            self.assertLessEqual(a["outside"], b["outside"])
        end = self.r["ladder"][self.c.BEST]["done"]
        self.assertTrue(all((q["outside"] == 0.0) == (q["z"] < end - 0.05) for q in rows if abs(q["z"] - end) > 0.05))

    def test_stored_plane(self):
        p = self.r["planes"]
        for q in p["planes"]:
            cells = "".join(format(int(row, 16), f"0{p['cells']}b") for row in q["rows"])
            self.assertEqual(len(cells), p["cells"] ** 2)
            self.assertAlmostEqual(cells.count("1") / len(cells), q["outside"], delta=0.15)


if __name__ == "__main__":
    unittest.main()
