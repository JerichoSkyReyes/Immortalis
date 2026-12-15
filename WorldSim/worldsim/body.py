"""A spherically symmetric planet or moon built from radial layers.

Everything is computed by summing thin spherical shells, split exactly at layer
boundaries. Density models per layer (column `model` in layers.csv):
  poly_x  density g/cm3 = p0 + p1*x + p2*x^2 + p3*x^3, x = r / 6371 km  (PREM form)
  linear  density interpolated between p0 and p1 (kg/m3)
  const   density = p0 kg/m3
  exp_h   density = p0 * exp(-(r - r_in) / (p1 km))      (atmosphere)
  solve   constant density chosen so the body mass equals a target mass
"""

import bisect
import math
from dataclasses import dataclass

from .constants import G
from .data import read_csv

FOUR_THIRDS_PI = 4.0 * math.pi / 3.0


@dataclass
class Layer:
    name: str
    r_in: float          # metres
    r_out: float         # metres
    model: str
    p: tuple
    zone: str
    confidence: str = ""
    note: str = ""
    fluid: bool = False

    def density(self, r):
        """Density in kg/m3 at radius r (metres)."""
        if self.model == "poly_x":
            x = r / 6.371e6
            return 1000.0 * (self.p[0] + self.p[1] * x + self.p[2] * x**2 + self.p[3] * x**3)
        if self.model == "linear":
            f = (r - self.r_in) / (self.r_out - self.r_in)
            return self.p[0] + (self.p[1] - self.p[0]) * f
        if self.model == "const":
            return self.p[0]
        if self.model == "exp_h":
            return self.p[0] * math.exp(-(r - self.r_in) / (self.p[1] * 1000.0))
        raise ValueError(f"layer {self.name}: model {self.model!r} is not ready (unsolved?)")


def layers_from_csv(body_name):
    layers = []
    for row in read_csv("layers.csv"):
        if row["body"] != body_name:
            continue
        p = tuple(float(row[k]) if row[k] else 0.0 for k in ("p0", "p1", "p2", "p3"))
        layers.append(
            Layer(
                name=row["name"],
                r_in=float(row["r_in_km"]) * 1000.0,
                r_out=float(row["r_out_km"]) * 1000.0,
                model=row["model"],
                p=p,
                zone=row["zone"],
                confidence=row["confidence"],
                note=row["note"],
                fluid=row["zone"] == "moon_core" and row["name"] == "outer_core",
            )
        )
    layers.sort(key=lambda layer: layer.r_in)
    return layers


class Body:
    def __init__(self, name, layers, surface_radius_m, mass_target_kg=None, dr_m=1000.0):
        self.name = name
        self.layers = layers
        self.surface_radius = surface_radius_m
        if not math.isfinite(dr_m) or dr_m <= 0:
            raise ValueError('Step size must be positive and finite')
        self.dr = dr_m
        self._solve_density(mass_target_kg)
        self._build()

    # ----- construction -------------------------------------------------
    def _steps(self, layer):
        step = 100.0 if layer.model == "exp_h" else self.dr
        n = max(10, math.ceil((layer.r_out - layer.r_in) / step))
        h = (layer.r_out - layer.r_in) / n
        for k in range(n):
            a = layer.r_in + k * h
            yield a, a + h, a + h / 2.0

    def _layer_mass(self, layer):
        return sum(
            layer.density(mid) * FOUR_THIRDS_PI * (b**3 - a**3) for a, b, mid in self._steps(layer)
        )

    def _solve_density(self, mass_target_kg):
        unsolved = [layer for layer in self.layers if layer.model == "solve"]
        if not unsolved:
            return
        if len(unsolved) > 1 or mass_target_kg is None:
            raise ValueError("exactly one 'solve' layer and a mass target are required")
        target_layer = unsolved[0]
        others = sum(self._layer_mass(l) for l in self.layers if l is not target_layer)
        volume = FOUR_THIRDS_PI * (target_layer.r_out**3 - target_layer.r_in**3)
        target_layer.p = ((mass_target_kg - others) / volume, 0.0, 0.0, 0.0)
        target_layer.model = "const"

    def _build(self):
        steps = []          # (a, b, rho_mid, zone, layer_name, mass_below_a)
        enclosed = 0.0
        for layer in self.layers:
            for a, b, mid in self._steps(layer):
                rho = layer.density(mid)
                steps.append((a, b, rho, layer.zone, layer.name, enclosed))
                enclosed += rho * FOUR_THIRDS_PI * (b**3 - a**3)
        self.steps = steps
        self.total_mass = enclosed
        self._starts = [s[0] for s in steps]

        # Hydrostatic pressure, integrated from the top of the body down to the centre.
        pressure_at_start = [0.0] * len(steps)
        p_above = 0.0
        for i in range(len(steps) - 1, -1, -1):
            a, b, rho, _zone, _name, m_below = steps[i]
            mid = (a + b) / 2.0
            m_mid = m_below + rho * FOUR_THIRDS_PI * (mid**3 - a**3)
            g_mid = G * m_mid / mid**2
            p_above += rho * g_mid * (b - a)
            pressure_at_start[i] = p_above
        self._pressure_start = pressure_at_start
        self._top_radius = steps[-1][1]

    # ----- queries -------------------------------------------------------
    def _index(self, r):
        return max(0, min(len(self.steps) - 1, bisect.bisect_right(self._starts, r) - 1))

    def mass_within(self, r):
        """Mass (kg) inside radius r (metres)."""
        r = min(r, self._top_radius)
        a, _b, rho, _z, _n, m_below = self.steps[self._index(r)]
        return m_below + rho * FOUR_THIRDS_PI * (r**3 - a**3)

    def density_at(self, r):
        return self.steps[self._index(r)][2]

    def gravity_at(self, r):
        return 0.0 if r <= 0 else G * self.mass_within(r) / r**2

    def pressure_at(self, r):
        """Hydrostatic pressure in pascals."""
        i = self._index(r)
        a, b, *_ = self.steps[i]
        p_a = self._pressure_start[i]
        p_b = self._pressure_start[i + 1] if i + 1 < len(self.steps) else 0.0
        return p_a + (p_b - p_a) * (r - a) / (b - a)

    @property
    def solid_mass(self):
        """Mass below the surface radius (excludes any atmosphere above it)."""
        return self.mass_within(self.surface_radius)

    @property
    def surface_gravity(self):
        return self.gravity_at(self.surface_radius)

    @property
    def central_pressure(self):
        return self._pressure_start[0]

    def moment_of_inertia(self):
        """About any axis through the centre, kg m^2, for the whole model."""
        return sum(rho * (8.0 * math.pi / 15.0) * (b**5 - a**5) for a, b, rho, *_ in self.steps)

    def solid_moon_inertia(self):
        """The solid lunar figure includes a solid inner core and excludes the fluid outer core."""
        liquid = {layer.name for layer in self.layers if layer.zone == "moon_core" and layer.fluid}
        if len(liquid) != 1:
            raise ValueError("The lunar fluid layer must be identified unambiguously")
        return math.fsum(rho * (8.0 * math.pi / 15.0) * (b**5 - a**5)
                         for a, b, rho, _, name, _ in self.steps if name not in liquid)

    def c_over_mr2(self):
        """Dimensionless moment of inertia factor using solid mass and surface radius."""
        return self.moment_of_inertia() / (self.solid_mass * self.surface_radius**2)

    def zone_masses(self):
        """{zone: kg}"""
        out = {}
        for a, b, rho, zone, *_ in self.steps:
            out[zone] = out.get(zone, 0.0) + rho * FOUR_THIRDS_PI * (b**3 - a**3)
        return out

    def layer_masses(self):
        """{layer name: kg}"""
        out = {}
        for a, b, rho, _zone, name, _m in self.steps:
            out[name] = out.get(name, 0.0) + rho * FOUR_THIRDS_PI * (b**3 - a**3)
        return out

    def profile_rows(self):
        """One row per step start: radius, density, gravity, pressure, layer."""
        rows = []
        for i, (a, _b, rho, _zone, name, _m) in enumerate(self.steps):
            rows.append(
                {
                    "r_km": a / 1000.0,
                    "layer": name,
                    "density_kg_m3": rho,
                    "gravity_m_s2": self.gravity_at(a),
                    "pressure_GPa": self._pressure_start[i] / 1e9,
                    "mass_below_kg": self.steps[i][5],
                }
            )
        return rows
