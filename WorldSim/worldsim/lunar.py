"""Selectable spherical models. All public radii in m, densities in kg/m^3.

T15's five crust choices are unchanged. Two additional stress tests let
pressure close porosity self-consistently. The total mass and solid moment
are inputs whenever a mantle is solved. The legacy default stays separate.
"""
from bisect import bisect_right
from dataclasses import replace
import math

from . import constants as c
from .body import Body, Layer
from .moon_interior import (Shell, _check_contiguous, load_crust_scenarios, load_models,
                            solve_linear_mantle, with_crust_scenario)

RADII = {"jpl": c.R_MOON_M, "lola": c.R_MOON_LOLA_M}
CORES = ("weber2011", "garcia2011")
THICKNESSES = (34, 40, 43)
# Derive two illustrative Pc scales from the depth ranges in the supplied
# linear cases. These are sensitivity choices, not published best fits.
PRESSURE_CASES = {"pressure_10": "han2014_close10_grain2800",
                  "pressure_20": "han2014_close20_grain2900"}
# Three-point Gaussian quadrature is exact for polynomials through degree five.
NODES = ((-math.sqrt(3/5), 5/9), (0.0, 8/9), (math.sqrt(3/5), 5/9))


def positive(*args):
    if any(not math.isfinite(x) or x <= 0 for x in args):
        raise ValueError("Expected finite positive SI parameters")


def pressure_crust(surface, thickness, surface_density, grain, pc_pa, *, n=128,
                   target_mass=c.M_MOON_KG, coefficient=6.15):
    """Integrate inward in depth with RK4, then sample as linear shell segments.

    dM/dz = -4 pi r^2 rho, dP/dz = G M rho / r^2. Vacuum pores,
    rho = grain - (grain - rho_surface) exp(-coefficient P / Pc).
    This is a scenario inspired by Han et al. 2014, section 2, using
    spatially varying gravity. No gravity-spectrum fit is implied.
    """
    positive(surface, thickness, surface_density, grain, pc_pa, target_mass, coefficient)
    if not (surface_density <= grain and thickness < surface and type(n) is int and n >= 2):
        raise ValueError("Invalid compaction inputs")
    h = thickness/n
    def rho(p):
        return grain - (grain-surface_density)*math.exp(-coefficient*p/pc_pa)

    def deriv(z, mass, p):
        r = surface-z
        d = rho(p)
        return -4*math.pi*r*r*d, c.G*mass*d/(r*r)

    m, p = target_mass, 0.
    layers = []
    for i in range(n):
        z = h*i
        d0 = rho(p)
        k1, l1 = deriv(z, m, p)
        k2, l2 = deriv(z+h/2, m+h*k1/2, p+h*l1/2)
        k3, l3 = deriv(z+h/2, m+h*k2/2, p+h*l2/2)
        k4, l4 = deriv(z+h, m+h*k3, p+h*l3)
        m += h*(k1+2*k2+2*k3+k4)/6
        p += h*(l1+2*l2+2*l3+l4)/6
        positive(m, p)
        layers.append(Shell(f"porous_{i:03d}", surface-(i+1)*h, surface-z,
                            rho(p), d0, False, "moon_crust", "SCENARIO-PRESSURE", "low"))
    return list(reversed(layers)), {"Pc_Pa": pc_pa, "coefficient": coefficient, "n": n,
                                    "moho_mass_kg": m, "moho_pressure_Pa": p}


def scenario(core, crust, thickness_km, radius="jpl", *, n=128):
    """Construct a two-constraint candidate, never overwriting layers.csv."""
    if core not in CORES or radius not in RADII:
        raise ValueError("Unknown core or surface convention")
    positive(thickness_km)
    surface = RADII[radius]
    table = load_crust_scenarios()
    linear = PRESSURE_CASES.get(crust, crust)
    if linear not in table:
        raise ValueError(f"Unknown crust scenario {crust}")
    row = table[linear]
    diagnostics = {}
    if crust in PRESSURE_CASES:
        inner = load_models(surface, thickness_km)[core]
        grain = float(row["grain_density_kg_m3"])
        rho0 = float(row["surface_density_kg_m3"])
        pc = (rho0+grain)/2 * c.GM_MOON_M3_S2/surface**2 * float(row["closure_depth_km"])*1000
        layers, diagnostics = pressure_crust(surface, thickness_km*1000, rho0, grain, pc, n=n)
        raw = [s for s in inner if s.zone != "moon_crust"] + layers
    else:
        raw = with_crust_scenario(core, thickness_km, row, surface)
    solved, _ = solve_linear_mantle(raw)
    return solved, diagnostics


def as_body(shells, dr_m=500.):
    """Use the 0.4 Body midpoint solver for a separate numerical integration."""
    _check_contiguous(shells)
    layers = [Layer(s.name, s.r_in, s.r_out, "linear", (s.rho_in, s.rho_out), s.zone,
                    s.confidence, s.source_id, s.fluid) for s in shells]
    return Body("moon_scenario", layers, shells[-1].r_out, dr_m=dr_m)


class Profile:
    """Spherical mass, gravity and pressure through every material interface."""
    def __init__(self, shells, step_m=20000.):
        positive(step_m)
        _check_contiguous(shells)
        self.shells = tuple(shells)
        self.radius = self.shells[-1].r_out
        self.edges = tuple(s.r_in for s in shells)
        self.step = step_m
        self.below = [0.]
        self.above = [0.]*len(shells)
        for s in shells:
            self.below.append(self.below[-1] + s.mass())
        p = 0.
        for i in reversed(range(len(shells))):
            self.above[i] = p
            p += self._weight(i, self.edges[i])
        self.central_pressure = p

    def _index(self, r):
        if not math.isfinite(r) or not 0 <= r <= self.radius:
            raise ValueError("Radius outside the model")
        return bisect_right(self.edges, r)-1

    def _weight(self, i, start):
        """Integrate rho*g only inside a single smooth layer."""
        s = self.shells[i]
        width = s.r_out-start
        if width <= 0:
            return 0.
        n = max(1, math.ceil(width/self.step))
        h = width/(2*n)
        def term(r):
            return s.density(r)*c.G*(self.below[i]+s.mass_within(r))/(r*r)
        return h*math.fsum(w*term(start+(2*k+1+t)*h) for k in range(n) for t,w in NODES)

    def at(self, r):
        """Outer material at an interface. P, M and g are continuous there."""
        i = self._index(r)
        s = self.shells[i]
        mass = self.below[i]+s.mass_within(r)
        return {"r_m": r, "depth_m": self.radius-r, "layer": s.name, "zone": s.zone,
                "density_kg_m3": s.density(r), "mass_kg": mass,
                "gravity_m_s2": c.G*mass/r**2 if r else 0.,
                "pressure_Pa": self.above[i]+self._weight(i, r)}

    def samples(self, step=10000.):
        positive(step)
        points = set(self.edges) | {self.radius}
        points.update(i*step for i in range(math.ceil(self.radius/step)))
        return [self.at(r) for r in sorted(points)]


def alternate_mantle(shells, top_shift):
    """Add a midpoint node and change the top density at fixed mass and inertia.

    Shift is a deliberate perturbation in kg/m^3. Solve for the compensation
    in bottom and mid densities. This exhibits a genuine null direction.
    """
    _check_contiguous(shells)
    indices = [i for i,s in enumerate(shells) if s.zone == "moon_mantle"]
    if len(indices) != 1 or not math.isfinite(top_shift):
        raise ValueError("Exactly one linear mantle and a finite perturbation required")
    i = indices[0]
    base = shells[i]
    if base.fluid:
        raise ValueError("Expected a solid mantle")
    a,b = base.r_in, base.r_out
    mid = (a+b)/2
    def weights(power):
        vals = [0.,0.,0.]
        for j,(left,right) in enumerate(((a, mid), (mid,b))):
            for node,w in NODES:
                f = .5*(node+1)
                val = w*((left+f*(right-left))/b)**power
                vals[j] += (1-f)*val
                vals[j+1] += f*val
        return vals
    m,p = weights(2), weights(4)
    det = m[0]*p[1]-p[0]*m[1]
    db = top_shift*(p[2]*m[1]-m[2]*p[1])/det
    dm = top_shift*(p[0]*m[2]-m[0]*p[2])/det
    center = base.density(mid)+dm
    return list(shells[:i])+[
        replace(base, name="mantle_lower", r_out=mid, rho_in=base.rho_in+db, rho_out=center),
        replace(base, name="mantle_upper", r_in=mid, rho_in=center, rho_out=base.rho_out+top_shift)
    ]+list(shells[i+1:])
