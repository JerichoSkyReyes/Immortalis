"""Tests for worldsim.gravity (task T22): spherical-harmonic sums, frames, level surfaces, tides
and the stored evidence."""
import math
import random
import sys
import tempfile
import unittest
from pathlib import Path

from worldsim import gravity as G

ROOT = Path(__file__).resolve().parents[1]
GM, R0 = 4.9028e12, 1.738e6


def write_model(path, coeffs, nmax, sigma=None):
    """Write a SHADR-style text file: {(n, m): (C, S)} and optionally {(n, m): (sC, sS)}."""
    lines = [f"{GM:.13e} {R0:.13e} {nmax} {nmax}"]
    for n in range(2, nmax + 1):
        for m in range(n + 1):
            c, s = coeffs.get((n, m), (0.0, 0.0))
            row = f"{n} {m} {c:.16e} {s:.16e}"
            if sigma is not None:
                sc, ss = sigma.get((n, m), (0.0, 0.0))
                row += f" {sc:.16e} {ss:.16e}"
            lines.append(row)
    path.write_text("\n".join(lines) + "\n", encoding="ascii")


def model_from(coeffs, nmax, sigma=None):
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "m.txt"
        write_model(p, coeffs, nmax, sigma)
        return G.Model(p, name="test")


def random_model(nmax, seed=1, sigma=False):
    rnd = random.Random(seed)
    co, sg = {}, {}
    for n in range(2, nmax + 1):
        k = 1e-4 / n ** 2      # Kaula-like size
        for m in range(n + 1):
            co[(n, m)] = (rnd.gauss(0, k), 0.0 if m == 0 else rnd.gauss(0, k))
            sg[(n, m)] = (0.1 * k * (1 + rnd.random()), 0.0 if m == 0 else 0.1 * k * (1 + rnd.random()))
    return model_from(co, nmax, sg if sigma else None)


class SynthesisTests(unittest.TestCase):
    def test_c20_closed_form(self):
        c20 = -9.09e-5
        m = model_from({(2, 0): (c20, 0.0)}, 2)
        for colat_deg in (30.0, 90.0, 179.4):
            th = math.radians(colat_deg)
            t, u = math.cos(th), math.sin(th)
            r = 1.7394e6
            q2 = (R0 / r) ** 2
            p20 = math.sqrt(5.0) * (3 * t * t - 1) / 2
            dp20 = -3 * math.sqrt(5.0) * t * u
            f = G.synthesize(m, r, th, 0.7)
            self.assertAlmostEqual(f["V"] / (GM / r * (1 + q2 * c20 * p20)), 1.0, places=14)
            self.assertAlmostEqual(f["gr"] / (-GM / r ** 2 * (1 + 3 * q2 * c20 * p20)), 1.0, places=14)
            self.assertAlmostEqual(f["gt"] / (GM / r ** 2 * q2 * c20 * dp20), 1.0, places=10)
            self.assertAlmostEqual(f["gl"], 0.0, delta=1e-20)
            self.assertAlmostEqual(f["fa"], GM / r ** 2 * q2 * c20 * p20, delta=1e-18)

    def test_sectoral_c22_s22_closed_form(self):
        c22, s22 = 3.47e-5, 1.2e-6
        m = model_from({(2, 2): (c22, s22)}, 2)
        th, lam, r = math.radians(70.0), math.radians(33.0), 1.738e6
        u = math.sin(th)
        p22 = math.sqrt(15.0) / 2 * u * u
        f = G.synthesize(m, r, th, lam)
        self.assertAlmostEqual(f["V"], GM / r * (1 + p22 * (c22 * math.cos(2 * lam) + s22 * math.sin(2 * lam))), delta=1e-8)
        gl = GM / r ** 2 * p22 * 2 * (-c22 * math.sin(2 * lam) + s22 * math.cos(2 * lam)) / u
        self.assertAlmostEqual(f["gl"], gl, delta=1e-18)

    def test_gradient_matches_finite_differences(self):
        m = random_model(30)
        # near the pole the longitude signal is small, so a wider step keeps rounding out of the difference
        for colat_deg, lon, ht, hl in ((179.3, 1.0, 1e-5, 1e-3), (60.0, 4.0, 1e-6, 1e-5)):
            th, r = math.radians(colat_deg), 1.7395e6
            f = G.synthesize(m, r, th, lon)
            hr = 1.0
            V = lambda rr, tt, ll: G.synthesize(m, rr, tt, ll)["V"] - GM / rr     # angle-free part removed
            gr = (V(r + hr, th, lon) - V(r - hr, th, lon)) / (2 * hr) - GM / r ** 2
            gt = (V(r, th + ht, lon) - V(r, th - ht, lon)) / (2 * ht * r)
            gl = (V(r, th, lon + hl) - V(r, th, lon - hl)) / (2 * hl * r * math.sin(th))
            self.assertAlmostEqual(f["gr"] / gr, 1.0, places=7)
            self.assertLess(abs(f["gt"] - gt), 1e-6 * abs(f["gt"]))
            self.assertLess(abs(f["gl"] - gl), 1e-6 * abs(f["gl"]))

    def test_laplace_equation(self):
        m = random_model(25, seed=3)
        r, th, lam = 1.739e6, math.radians(178.0), 2.0
        h, d = 2.0, 2e-6
        f = lambda rr, tt, ll: G.synthesize(m, rr, tt, ll)
        a = ((r + h) ** 2 * f(r + h, th, lam)["gr"] - (r - h) ** 2 * f(r - h, th, lam)["gr"]) / (2 * h) / r ** 2
        b = (math.sin(th + d) * f(r, th + d, lam)["gt"] - math.sin(th - d) * f(r, th - d, lam)["gt"]) / (2 * d) / (r * math.sin(th))
        c = (f(r, th, lam + d)["gl"] - f(r, th, lam - d)["gl"]) / (2 * d) / (r * math.sin(th))
        scale = 2 * GM / r ** 3                   # size of a single second derivative
        self.assertLess(abs(a + b + c) / scale, 1e-6)

    def test_order_cut_near_pole_changes_nothing(self):
        m = random_model(300, seed=5)
        th = math.radians(179.44)
        a = G.synthesize(m, 1.7393e6, th, 3.89)
        b = G.synthesize(m, 1.7393e6, th, 3.89, all_orders=True)
        for k in ("V", "gr", "gt", "gl", "fa"):
            self.assertLessEqual(abs(a[k] - b[k]), 1e-15 * max(abs(b[k]), 1e-3), k)

    def test_polar_axis_is_refused(self):
        m = random_model(4)
        with self.assertRaises(ValueError):
            G.synthesize(m, 1.738e6, 0.0, 0.0)

    def test_formal_variance_matches_term_by_term_sum(self):
        m = random_model(6, seed=7, sigma=True)
        r, th, lam = 1.7392e6, math.radians(178.5), 1.3
        f = G.synthesize(m, r, th, lam, variance=True)
        sums = {"gr": 0.0, "gt": 0.0, "gl": 0.0, "V": 0.0}
        for n in range(2, 7):
            for mm in range(n + 1):
                k = n * (n + 1) // 2 + mm
                for arr, sig in ((m.c, m.sc[k]), (m.s, m.ss[k])):
                    if sig == 0.0:
                        continue
                    old = arr[k]
                    arr[k] = old + sig
                    hi = G.synthesize(m, r, th, lam)
                    arr[k] = old - sig
                    lo = G.synthesize(m, r, th, lam)
                    arr[k] = old
                    for key in sums:
                        sums[key] += ((hi[key] - lo[key]) / 2) ** 2
        for key in sums:
            self.assertAlmostEqual(f["var_" + key] / sums[key], 1.0, places=6, msg=key)


class FileTests(unittest.TestCase):
    def test_parse_with_and_without_errors(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "m.txt"
            write_model(p, {(2, 0): (-9e-5, 0.0), (3, 1): (2.6e-5, 5.4e-6)}, 3, {(3, 1): (1e-9, 2e-9)})
            m = G.Model(p)
            self.assertEqual((m.gm, m.r0, m.nmax), (GM, R0, 3))
            self.assertEqual(m.coefficient(3, 1), (2.6e-5, 5.4e-6))
            self.assertEqual((m.sc[7], m.ss[7]), (1e-9, 2e-9))
            with self.assertRaises(ValueError):
                G.Model(p, expect_sha256="0" * 64)
            self.assertEqual(G.Model(p, nmax=2).nmax, 2)

    def test_pins(self):
        self.assertEqual(G.MAIN, "GRGM1200L")
        for info in list(G.MODELS.values()) + [G.ANOMALY_GRID]:
            self.assertTrue(info["url"].startswith("https://pgda.gsfc.nasa.gov/data/"))
            self.assertEqual(len(info["sha256"]), 64)


class GeometryTests(unittest.TestCase):
    def test_me_to_pa_is_a_rotation_of_about_0_6_km_at_cr1(self):
        m = G.me_to_pa()
        for i in range(3):
            for j in range(3):
                dot = sum(m[i][k] * m[j][k] for k in range(3))
                self.assertAlmostEqual(dot, 1.0 if i == j else 0.0, places=14)
        p = G._cart(G.R_LOLA_M, *G.CR1)
        q = G._mv(m, p)
        shift = math.dist(p, q)
        self.assertTrue(500.0 < shift < 800.0, shift)

    def test_degree2_cross_terms_after_rotation(self):
        # a principal-axis field shows no cross terms; tilted by beta about y, C21 becomes beta (sqrt3 C20 - C22)
        c20, c22 = -9.09e-5, 3.47e-5
        m = model_from({(2, 0): (c20, 0.0), (2, 2): (c22, 0.0)}, 2)
        pa, me = G.degree2_offdiagonal(m)
        self.assertEqual(pa, 0.0)
        self.assertAlmostEqual(me / (78.56 * G.ARCSEC * abs(math.sqrt(3.0) * c20 - c22)), 1.0, delta=0.01)
        ident = ((1.0, 0.0, 0.0), (0.0, 1.0, 0.0), (0.0, 0.0, 1.0))
        self.assertLess(G.degree2_offdiagonal(m, ident)[1], 1e-20)

    def test_rotation_equals_ephem_when_kernels_present(self):
        sys.path.insert(0, str(ROOT / "tools"))
        try:
            import fetch_maps
            have = fetch_maps.have_kernels(str(G.DATA))
            paths = fetch_maps.kernel_paths(str(G.DATA))
        finally:
            sys.path.pop(0)
        if not have:
            self.skipTest("JPL/NAIF files not in data/nasa/eph")
        from worldsim.ephem import _read_tk_angles
        ang, axes = _read_tk_angles(paths[2], 31007)
        self.assertEqual(tuple(axes), G.ME_TO_PA_AXES)
        for a, b in zip(ang, G.ME_TO_PA_ARCSEC):
            self.assertAlmostEqual(a / G.ARCSEC, b, places=9)

    def test_grid_points(self):
        pts = G.grid_points(2000.0, 500.0)
        self.assertEqual(len(pts), 81)
        c = pts[40]
        self.assertAlmostEqual(c["lat"], G.CR1[0], places=9)
        self.assertAlmostEqual(c["lon_e"], G.CR1[1], places=9)
        d = G.surface_distance_m(c["lat"], c["lon_e"], pts[41]["lat"], pts[41]["lon_e"])
        self.assertAlmostEqual(d, 500.0, delta=0.5)

    def test_level_surface_of_an_oblate_moon(self):
        c20 = -9.09e-5
        m = model_from({(2, 0): (c20, 0.0)}, 2)
        p0 = G.gravity_at(m, *G.CR1, 1958.0)
        lat, lon = -89.2, 200.0
        h, res = G.level_height(m, lat, lon, p0["W"], 1958.0)
        self.assertLess(res, 1e-6)
        # same potential, worked out directly in the PA frame
        rr, th, lam = G._sph(G._mv(G.me_to_pa(), G._cart(G.R_LOLA_M + h, lat, lon)))
        t = math.cos(th)
        w = GM / rr * (1 + (R0 / rr) ** 2 * c20 * math.sqrt(5.0) * (3 * t * t - 1) / 2) \
            + 0.5 * G.OMEGA ** 2 * (rr * math.sin(th)) ** 2
        self.assertAlmostEqual(w, p0["W"], delta=2e-6)
        # a plumb line of an axially symmetric field leans along the meridian only
        self.assertAlmostEqual(G.gravity_at(m, -60.0, 0.0, 0.0, frame=False)["pull_azimuth_deg"] % 180.0, 0.0, places=6)


class TideTests(unittest.TestCase):
    def test_earth_on_horizon_and_overhead(self):
        r, d, gm = 1.7394e6, 3.844e8, 3.986e14
        site = (0.0, 0.0, -r)                 # south pole
        a = G.tide_accel(site, (d, 0.0, 0.0), gm)
        self.assertAlmostEqual(a[2], gm * r / d ** 3, delta=1e-20)    # toward +z = down at the south pole
        b = G.tide_accel(site, (0.0, 0.0, -d), gm)
        self.assertAlmostEqual(-b[2], 2 * gm * r / d ** 3, delta=1e-20)   # Earth overhead lifts by 2 GM r / d^3


class ReportTests(unittest.TestCase):
    def test_evidence_file(self):
        ev = G.load_evidence()
        self.assertEqual(ev["task"], "T22")
        self.assertEqual(set(ev["models"]), set(G.MODELS))
        for name, f in ev["files"].items():
            pin = G.MODELS[name]["sha256"] if name in G.MODELS else G.ANOMALY_GRID["sha256"]
            self.assertEqual(f["sha256"], pin)
        self.assertGreater(ev["anomaly_grid_check"]["correlation"], 0.99)

    def test_offline_report_uses_evidence(self):
        with tempfile.TemporaryDirectory() as td:
            out = G.report(td)
        self.assertTrue(out["computed"].startswith("stored evidence"))
        self.assertIsNone(out["tides"])
        self.assertTrue(all(c["ok"] for c in out["checks"]), out["checks"])
        c = out["cr1"]
        self.assertTrue(1.62 < c["g_m_s2"] < 1.63)
        self.assertTrue(0 < c["deflection_arcsec"] < 600)

    def test_cached_model_reproduces_evidence(self):
        if not (G.have(G.MAIN) and G.terrain() is not None):
            self.skipTest("GRGM1200L or the 20 m LOLA window not in data/nasa (step 3 fetches them)")
        m = G.Model(G.model_path(G.MAIN), name=G.MAIN, expect_sha256=G.MODELS[G.MAIN]["sha256"])
        live = G.run_model(m, grids=False)
        ref = G.load_evidence()["main"]
        self.assertEqual(live["cr1"]["ground_m"], ref["cr1"]["ground_m"])
        self.assertAlmostEqual(live["cr1"]["g_m_s2"], ref["cr1"]["g_m_s2"], places=8)
        self.assertAlmostEqual(live["cr1"]["deflection_arcsec"], ref["cr1"]["deflection_arcsec"], delta=2e-3)
        self.assertEqual([c["nmax"] for c in live["convergence"]], [100, 300, 600, 900, 1199])

    def test_stored_terrain_fit(self):
        tr = G.load_evidence()["main"]["terrain"]
        self.assertGreater(tr["density_fit"]["correlation"], 0.8)
        self.assertTrue(2000 < tr["density_kg_m3"] < 3000)
        self.assertGreater(tr["band_check"]["correlation"], 0.7)
        self.assertLess(abs(tr["cr1"]["resolution_check_mgal"]), 1.0)

    def test_cached_terrain_reproduces_evidence(self):
        from worldsim import rtm
        if not rtm.have_maps(G.DATA):
            self.skipTest("the LOLA windows are not in data/nasa (step 3 fetches them)")
        from worldsim.site import xy_south_polar
        ev = G.load_evidence()["main"]
        tr = ev["terrain"]
        x0, y0 = xy_south_polar(*G.CR1, G.R_LOLA_M)
        T = rtm.Terrain(G.DATA, (x0, y0), degrees=(1199,))
        T.rho = tr["density_kg_m3"]
        e = T.effect(x0, y0, ev["cr1"]["ground_m"], potential=False)
        east, north = rtm.east_north(x0, y0, e["gx"], e["gy"])
        self.assertAlmostEqual(east / G.MGAL, tr["cr1"]["terrain_pull_mgal"][0], delta=2e-3)
        self.assertAlmostEqual(north / G.MGAL, tr["cr1"]["terrain_pull_mgal"][1], delta=2e-3)


if __name__ == "__main__":
    unittest.main()
