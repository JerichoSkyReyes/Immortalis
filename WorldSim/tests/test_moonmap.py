"""Offline checks of the zoomable Moon map: coding, stored evidence, sites and the built page."""
import json
import math
import random
import statistics
import tempfile
import unittest
from array import array
from pathlib import Path

from worldsim import moonmap as m


def _rasters():
    return json.loads(m.RASTERS.read_text(encoding="ascii"))


def _places():
    return json.loads(m.PLACES.read_text(encoding="ascii"))


class Coding(unittest.TestCase):
    def test_heights_round_trip_with_wrap(self):
        rng = random.Random(7)
        cols = 37
        q = array("i", (rng.randint(-32767, 32767) for _ in range(cols*23)))
        self.assertEqual(m.decode_heights(m.encode_heights(q, cols), 23, cols), q)

    def test_bytes_round_trip(self):
        rng = random.Random(3)
        values = bytes(rng.randrange(256) for _ in range(19*11))
        self.assertEqual(bytes(m.decode_bytes(m.encode_bytes(values, 19), 11, 19)), values)

    def test_quantize_limits(self):
        with self.assertRaises(ValueError):
            m._quantize([0.0, 70000.0], 2.0)

    def test_polar_projection(self):
        x, y = m.xy_polar(*m.CR1)
        self.assertAlmostEqual(x, -11551.5, delta=0.1)
        self.assertAlmostEqual(y, -12471.7, delta=0.1)
        for lat, lon in ((-89.99, 10.0), (-84.0, 300.0), (-70.0, 135.5)):
            back = m.latlon_polar(*m.xy_polar(lat, lon))
            self.assertAlmostEqual(back[0], lat, places=9)
            self.assertAlmostEqual(back[1], lon, places=9)


NO_EVIDENCE = "the map evidence is left out of PROJECT_BUNDLE.txt"


@unittest.skipUnless(m.has_evidence(), NO_EVIDENCE)
class Evidence(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        r = _rasters()
        cls.r = r
        cls.p240, cls.p80, cls.nest = m.Grid(r["p240"]), m.Grid(r["p80"]), m.Grid(r["cr1"])

    def test_global_digest_and_extremes(self):
        g = self.r["global"]
        q = m.decode_heights(g["heights"], g["rows"], g["cols"])
        import hashlib
        self.assertEqual(hashlib.sha256(q.tobytes()).hexdigest(), g["sha256"])
        self.assertEqual((g["rows"], g["cols"]), (1440, 2880))
        self.assertEqual(min(q)*g["unit_m"], g["min_m"])
        self.assertEqual(max(q)*g["unit_m"], g["max_m"])
        # LOLA relief spans about -9.1 to +10.8 km around the 1737.4 km sphere.
        self.assertTrue(-9500 < g["min_m"] < -8500 and 10000 < g["max_m"] < 11000)

    def test_polar_grids_line_up(self):
        # Each 240 m cell is the mean of the 3 x 3 cells of the 80 m grid under it (both from the same map).
        worst = 0.0
        for r in range(0, self.p240.n, 7):
            y = self.p240.y0 - r*240
            if abs(y) > 49000:
                continue
            for c in range(0, self.p240.n, 7):
                x = self.p240.x0 + c*240
                if abs(x) > 49000:
                    continue
                rr, cc = self.p80.index(x, y)
                mean = sum(self.p80.height(rr+i, cc+j) for i in (-1, 0, 1) for j in (-1, 0, 1))/9
                worst = max(worst, abs(self.p240.height(r, c) - mean))
        self.assertLess(worst, 1.0 + 0.25 + 1e-9)   # the two rounding steps

    def test_20m_window_matches_80m_map(self):
        # Means of 4 x 4 cells of the separate 20 m map agree with the 80 m map only when aligned.
        def median_gap(dc):
            gaps = []
            for r in range(0, self.nest.n-4, 8):
                for c in range(dc, self.nest.n-4, 8):
                    x, y = self.nest.x0 + (c+1.5)*20, self.nest.y0 - (r+1.5)*20
                    rr, cc = self.p80.index(x, y)
                    mean = sum(self.nest.height(r+i, c+j) for i in range(4) for j in range(4))/16
                    gaps.append(abs(self.p80.height(rr, cc) - mean))
            return statistics.median(gaps)
        self.assertLess(median_gap(2), 0.6)
        self.assertGreater(median_gap(0), 1.5)

    def test_illumination_at_cr1(self):
        r, c = self.p240.index(*m.xy_polar(*m.CR1))
        i = r*self.p240.n + c
        sun = self.p240.layers["sun"][i]/self.p240.steps["sun"]
        # Ground level in a 240 m cell sees less sun than a point 2 m up (88%, S-MARCOFIGUERA-2014).
        self.assertTrue(0.6 < sun < 0.9, sun)
        best = max(self.p240.layers["sun"][(r+i)*self.p240.n + c+j] for i in (-1, 0, 1) for j in (-1, 0, 1))
        self.assertGreaterEqual(best/self.p240.steps["sun"], 0.9)
        self.assertEqual(self.p240.layers["psr"][r*self.p240.n + c], 0)
        # Shackleton's floor is in permanent shadow.
        r, c = self.p240.index(*m.xy_polar(-89.67, 129.78))
        self.assertEqual(self.p240.layers["psr"][r*self.p240.n + c], 1)

    def test_names(self):
        names = _places()["names"]
        f = {row[0]: row for row in names["features"]}
        self.assertEqual(len(names["features"]), 9087)
        self.assertAlmostEqual(f["Shackleton"][3], 20.924, places=2)
        self.assertAlmostEqual(f["Shackleton"][1], -89.67, places=2)
        self.assertEqual(f["Shackleton"][4], "crater")
        sizes = [row[3] for row in names["features"]]
        self.assertEqual(sizes, sorted(sizes, reverse=True))
        self.assertTrue(set(row[4] for row in names["features"]) <= set(m.TYPE_CODES.values()))

    def test_composition(self):
        comp = _places()["composition"]
        import base64
        import zlib
        vals = array("h", zlib.decompress(base64.b64decode(comp["values"])))
        n, k = comp["pixels"], len(comp["fields"])
        self.assertEqual((n, len(vals)), (11306, n*k))
        self.assertEqual(sum(b[2] for b in comp["bands"]), n)
        col = {f: sorted(vals[i*k+j] for i in range(n)) for j, f in enumerate(comp["fields"])}
        self.assertAlmostEqual(col["FeO"][n//2]/100, 5.5, delta=0.1)
        self.assertAlmostEqual(col["Th"][n//2]/100, 0.97, delta=0.05)

        def at(lat, lon, field):
            start, b = 0, 0
            while comp["bands"][b][1] <= lat:
                start += comp["bands"][b][2]
                b += 1
            cells = comp["bands"][b][2]
            idx = start + math.floor(((lon + 180) % 360)/360*cells)
            return vals[idx*k + comp["fields"].index(field)]/100
        # The KREEP-rich Procellarum region is thorium-rich; the southern highlands are not.
        self.assertGreater(at(26.13, 3.63, "Th"), 4.0)     # Apollo 15
        self.assertGreater(at(-3.65, -17.47, "Th"), 4.0)   # Apollo 14
        self.assertLess(at(*m.CR1, "Th"), 2.0)
        self.assertGreater(at(20.19, 30.77, "TiO2"), 2.0)  # Apollo 17, high-titanium basalt
        self.assertLess(at(-8.97, 15.50, "FeO"), 7.0)      # Apollo 16, highlands


@unittest.skipUnless(m.has_evidence(), NO_EVIDENCE)
class Sites(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.sites = m.site_payload(_rasters(), _places()["names"])
        cls.by_id = {s["id"]: s for s in cls.sites}

    def test_every_site_has_a_place_and_known_sources(self):
        ledger = m.ledger()
        for s in self.sites:
            self.assertTrue(-90 <= s["lat"] <= 90 and 0 <= s["lon"] < 360, s["id"])
            for k in s["sources"]:
                self.assertIn(k, ledger)
        self.assertEqual(set(m.site_sources(self.sites)), {k for s in self.sites for k in s["sources"]})

    def test_viper_uses_the_named_feature_without_invented_coordinates(self):
        raw = next(s for s in m.read_sites() if s["id"] == "viper")
        self.assertEqual(raw["fly"], "Mons Mouton")
        self.assertNotIn("lat", raw)
        self.assertNotIn("lon", raw)
        self.assertIn("S-VIPER-SCIENCE", raw["sources"])
        feature = next(f for f in _places()["names"]["features"] if f[0] == raw["fly"])
        site = self.by_id["viper"]
        self.assertEqual((site["lat"], site["lon"]), (feature[1], feature[2]))

    def test_artemis_lists(self):
        groups = [s["group"] for s in self.sites]
        self.assertEqual(groups.count("Artemis landing regions"), 9)
        self.assertEqual(groups.count("Artemis 2022 regions (dropped)"), 7)
        for s in self.sites:
            if s["group"].startswith("Artemis"):
                self.assertIn("box", s)
                self.assertLess(s["lat"], -83.0)

    def test_cr1_lies_on_the_connecting_ridge(self):
        x, y = m.xy_polar(*m.CR1)
        for key in ("a3x-cr", "moonbase1", "cr1"):
            bx, by, w, h = self.by_id[key]["box"]
            self.assertLessEqual(abs(x - bx), w/2)
            self.assertLessEqual(abs(y - by), h/2)
        s = self.by_id["cr1"]["stats"]["cell_240"]
        self.assertGreaterEqual(s["sunlight_max_pct"], 90)
        self.assertLess(s["permanent_shadow_pct"], 5)

    def test_feature_places(self):
        self.assertAlmostEqual(self.by_id["ce7"]["ring_km"], 20.924, places=2)
        self.assertAlmostEqual(self.by_id["ce8-amundsen"]["lat"], -84.44, places=2)

    def test_landed_coordinates_agree_with_iau_stations(self):
        names = {row[0]: row for row in _places()["names"]["features"]}
        a11, st = self.by_id["land-a11"], names["Statio Tranquillitatis"]
        self.assertLess(abs(a11["lat"] - st[1]) + abs(a11["lon"] - st[2]), 2e-4)


@unittest.skipUnless(m.has_evidence(), NO_EVIDENCE)
class Page(unittest.TestCase):
    def test_build(self):
        with tempfile.TemporaryDirectory() as tmp:
            page = m.build(Path(tmp))
            html = page.read_text(encoding="utf8")
            raw = page.read_bytes()
        self.assertNotIn(b"\r\n", raw)
        self.assertTrue(html.rstrip().endswith("</html>"))
        self.assertIn('<script id="viewer-links">', html)
        self.assertIn('"sites":[{"id":"cr1"', html)
        body = html.split('<script id="payload" type="application/json">', 1)[1].split("</script>", 1)[0]
        self.assertNotIn("<", body)
        data = json.loads(body)
        self.assertEqual(len(data["sites"]), len(m.read_sites()))
        self.assertEqual(data["context"]["sunlight"][0]["observer_m"], 2.0)


if __name__ == "__main__":
    unittest.main()
