"""Tidal Love numbers of a layered, self-gravitating, elastic or creeping sphere (tasks T15c, T15d and T15f, standard library only).

A tidal potential of degree n stretches a planet. The Love numbers say by how much: k is the
extra gravitational potential the deformed planet adds (as a fraction of the tidal potential), h
the radial and l the sideways surface displacement. They depend on how stiff (shear modulus mu),
how compressible (bulk modulus K) and how dense each layer is, so a measured k2 tests an interior
model independently of its mass and moment of inertia.

Method: the static spheroidal deformation equations of Takeuchi and Saito (1972, Eq. 82, in the
form of Kamata et al. 2015, Eqs. 4-9) for compressible solid layers, six variables y1..y6
(radial displacement, radial stress, tangential displacement, tangential stress, potential and
Saito's potential gradient y6 = dy5/dr - 4 pi G rho y1 + (n+1) y5 / r). Fluid layers are static
liquids with the two variables y5, y7 of Saito (1974, Eqs. 18, 20, 21). Three regular solutions
start near the centre, are carried outward with fourth-order Runge-Kutta steps, are combined at
every solid-liquid boundary and finally fitted to the free-surface conditions y2 = y4 = 0 and
y6 = (2n+1)/a. Then k = y5(a) - 1, h = g(a) y1(a), l = g(a) y3(a).

Without creep the result is the purely elastic response. Real rock also creeps a little over a
month (anelasticity), which raises the tidal k2 above the elastic value. A solid segment can carry
a creep law (worldsim/creep.py): a function that turns its unrelaxed shear modulus into the complex
shear modulus at one tidal frequency. By the correspondence principle (Biot 1954) the same equations
then give complex Love numbers, whose phase is the tidal lag (T15d). love_profile returns the same
solution at every radial step, which the strain integrals of a laterally varying Moon need (T15f).

Layers are given as segments (r_in, r_out, rho_in, rho_out, K_in, K_out, mu_in, mu_out) in SI
units, with properties linear in radius inside a segment. mu = 0 on both ends marks a liquid.
"""

import math

from .constants import G

FOUR_PI_G = 4.0 * math.pi * G
H_MAX = 1000.0                  # largest radial step (m)
START_FRACTION = 1e-3           # first radius, as a fraction of the innermost layer's top


class Segment:
    __slots__ = ("r_in", "r_out", "rho_in", "rho_out", "k_in", "k_out", "mu_in", "mu_out", "liquid", "creep")

    def __init__(self, r_in, r_out, rho_in, rho_out, k_in, k_out, mu_in, mu_out, creep=None):
        if not 0.0 <= r_in < r_out:
            raise ValueError("segments need 0 <= r_in < r_out")
        if min(rho_in, rho_out, k_in, k_out) <= 0.0 or min(mu_in, mu_out) < 0.0:
            raise ValueError("density and bulk modulus must be positive, shear modulus not negative")
        if (mu_in == 0.0) != (mu_out == 0.0):
            raise ValueError("a segment is either liquid (mu = 0 at both ends) or solid")
        self.r_in, self.r_out = float(r_in), float(r_out)
        self.rho_in, self.rho_out = float(rho_in), float(rho_out)
        self.k_in, self.k_out = float(k_in), float(k_out)
        self.mu_in, self.mu_out = float(mu_in), float(mu_out)
        self.liquid = mu_in == 0.0
        if creep is not None and self.liquid:
            raise ValueError("a creep law needs a solid segment")
        self.creep = creep

    def at(self, r):
        """Density, bulk and shear modulus at radius r (linear inside the segment). With a creep law
        the shear modulus is the complex one that law gives for the unrelaxed value there."""
        t = (r - self.r_in) / (self.r_out - self.r_in)
        mu = self.mu_in + t * (self.mu_out - self.mu_in)
        return (self.rho_in + t * (self.rho_out - self.rho_in), self.k_in + t * (self.k_out - self.k_in),
                mu if self.creep is None else self.creep(mu))

    def with_creep(self, creep):
        """The same segment with a creep law (None for elastic)."""
        return Segment(self.r_in, self.r_out, self.rho_in, self.rho_out, self.k_in, self.k_out, self.mu_in,
                       self.mu_out, creep)

    def mass_between(self, r1, r2):
        """Mass of the shell r1..r2 inside this segment (exact for linear density)."""
        b = (self.rho_out - self.rho_in) / (self.r_out - self.r_in)
        a = self.rho_in - b * self.r_in
        return 4.0 * math.pi * (a * (r2 ** 3 - r1 ** 3) / 3.0 + b * (r2 ** 4 - r1 ** 4) / 4.0)


class Body:
    """A spherically layered body: segments from the centre out, touching end to end."""

    def __init__(self, segments):
        segs = [s if isinstance(s, Segment) else Segment(*s) for s in segments]
        if not segs or segs[0].r_in != 0.0:
            raise ValueError("the first segment must start at the centre")
        for lo, hi in zip(segs, segs[1:]):
            if abs(lo.r_out - hi.r_in) > 1e-6:
                raise ValueError("segments must touch end to end")
        self.segments = segs
        self.radius = segs[-1].r_out
        self._mass_below = []
        m = 0.0
        for s in segs:
            self._mass_below.append(m)
            m += s.mass_between(s.r_in, s.r_out)
        self.mass = m

    def gravity(self, seg_index, r):
        s = self.segments[seg_index]
        m = self._mass_below[seg_index] + s.mass_between(s.r_in, r)
        return G * m / (r * r) if r > 0.0 else 0.0

    @property
    def surface_gravity(self):
        return G * self.mass / self.radius ** 2


# --- the equations -----------------------------------------------------------------

def _solid_rhs(n, r, rho, k, mu, g, y):
    """d/dr of (y1..y6) in a static, compressible, solid layer (TS72 Eq. 82; KMN15 Eqs. 4-9)."""
    y1, y2, y3, y4, y5, y6 = y
    ll = n * (n + 1)
    lam = k - 2.0 * mu / 3.0
    beta = lam + 2.0 * mu
    ri = 1.0 / r
    rg = rho * g
    grav = FOUR_PI_G * rho
    term = 2.0 * y1 - ll * y3
    d1 = (y2 - lam * term * ri) / beta
    d2 = ri * (-2.0 * rg * y1 - 2.0 * y2 + ll * y4 + rho * (n + 1) * y5 - rho * r * y6 + 2.0 * lam * d1
               + term * (2.0 * (lam + mu) * ri - rg))
    d3 = -y1 * ri + y3 * ri + y4 / mu
    d4 = ri * ((rg + 2.0 * mu * ri) * y1 - 2.0 * mu * ri * y3 - 3.0 * y4 - rho * y5 - lam * d1 - term * beta * ri)
    d5 = grav * y1 - (n + 1) * y5 * ri + y6
    d6 = ri * (grav * (n - 1) * y1 + (n - 1) * y6 + grav * term)
    return (d1, d2, d3, d4, d5, d6)


def _liquid_rhs(n, r, rho, g, y):
    """d/dr of (y5, y7) in a static liquid layer (Saito 1974, Eq. 18); y7 = y6 + (4 pi G / g) y2."""
    y5, y7 = y
    a = FOUR_PI_G * rho / g
    return ((a - (n + 1) / r) * y5 + y7, 2.0 * (n - 1) * a / r * y5 + ((n - 1) / r - a) * y7)


def _rk4(f, r, h, y):
    k1 = f(r, y)
    k2 = f(r + 0.5 * h, tuple(a + 0.5 * h * b for a, b in zip(y, k1)))
    k3 = f(r + 0.5 * h, tuple(a + 0.5 * h * b for a, b in zip(y, k2)))
    k4 = f(r + h, tuple(a + h * b for a, b in zip(y, k3)))
    return tuple(a + h / 6.0 * (b + 2.0 * c + 2.0 * d + e) for a, b, c, d, e in zip(y, k1, k2, k3, k4))


def _steps(r0, r1, h_max):
    """Radii from r0 to r1: steps of at most h_max and at most 5% of the radius."""
    out = [r0]
    r = r0
    while r < r1:
        h = min(h_max, 0.05 * r, r1 - r)
        if r1 - (r + h) < 1e-9 * r1:
            h = r1 - r
        r += h
        out.append(r)
    out[-1] = r1
    return out


def _propagate(body, i, sols, r0, n, h_max, record=None):
    """Carry the solutions through segment i. With a record (dict with "rows" and "scale"), keep every
    step's solutions and the running rescale factor, so a profile can be rebuilt afterwards."""
    s = body.segments[i]
    radii = _steps(r0, s.r_out, h_max)
    if record is not None:
        record["rows"].append((i, radii[0], sols, record["scale"]))
    if s.liquid:
        def f(r, y):
            rho = s.at(r)[0]
            return _liquid_rhs(n, r, rho, body.gravity(i, r), y)
    else:
        def f(r, y):
            rho, k, mu = s.at(r)
            return _solid_rhs(n, r, rho, k, mu, body.gravity(i, r), y)
    for ra, rb in zip(radii, radii[1:]):
        sols = [_rk4(f, ra, rb - ra, y) for y in sols]
        big = max(max(abs(v) for v in y) for y in sols)
        if big > 1e200:                       # keep the numbers finite; only ratios matter
            sols = [tuple(v / big for v in y) for y in sols]
            if record is not None:
                record["scale"] *= big
        if record is not None:
            record["rows"].append((i, rb, sols, record["scale"]))
    return sols


# --- starting solutions and interfaces ----------------------------------------------

def _solid_start(n, r, rho, k, mu):
    """Three regular solutions near the centre of a homogeneous solid (leading order in r)."""
    lam = k - 2.0 * mu / 3.0
    grav = FOUR_PI_G * rho
    # (a) u = grad(r^n Y): no volume change
    y1, y3 = n * r ** (n - 1), r ** (n - 1)
    a = (y1, 2.0 * mu * n * (n - 1) * r ** (n - 2), y3, 2.0 * mu * (n - 1) * r ** (n - 2), 0.0, -grav * y1)
    # (b) potential alone: y5 = r^n
    b = (0.0, 0.0, 0.0, 0.0, r ** n, (2 * n + 1) * r ** (n - 1))
    # (c) u = r^2 grad(r^n Y) + alpha r^n Y r_vec, the regular Navier solution with volume change
    alpha = -(2.0 * n * (lam + mu) + (4.0 * n + 2.0) * mu) / ((n + 3) * (lam + mu) + 2.0 * mu)
    y1 = (n + alpha) * r ** (n + 1)
    div = (2.0 * n + alpha * (n + 3)) * r ** n
    c = (y1, lam * div + 2.0 * mu * (n + alpha) * (n + 1) * r ** n, r ** (n + 1), mu * (2.0 * n + alpha) * r ** n,
         0.0, -grav * y1)
    return [a, b, c]


def _liquid_start(n, r):
    """The regular static-liquid solution near the centre of a homogeneous liquid core."""
    return [(r ** n, 2.0 * (n - 1) * r ** (n - 1))]


def _solid_to_liquid(sols, rho_l, g):
    """Saito (1974) Eq. 21: the one combination of three solid solutions that a static liquid
    above can continue (no shear stress, radial stress = rho (g y1 - y5))."""
    a = [y[3] for y in sols]
    b = [y[1] - rho_l * (g * y[0] - y[4]) for y in sols]
    c = (a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0])
    y = [sum(ci * s[j] for ci, s in zip(c, sols)) for j in range(6)]
    return [(y[4], y[5] + FOUR_PI_G / g * y[1])]


def _liquid_to_solid(sol, rho_l, g):
    """Saito (1974) Eq. 20: three solid solutions above a static liquid (y1 and y3 free there)."""
    y5, y7 = sol[0]
    return [(0.0, -rho_l * y5, 0.0, 0.0, y5, y7 + FOUR_PI_G * rho_l / g * y5),
            (1.0, rho_l * g, 0.0, 0.0, 0.0, -FOUR_PI_G * rho_l),
            (0.0, 0.0, 1.0, 0.0, 0.0, 0.0)]


def _solve3(m, v):
    """Solve the 3 x 3 system m x = v (Cramer's rule with column scaling)."""
    def det(a):
        return (a[0][0] * (a[1][1] * a[2][2] - a[1][2] * a[2][1]) - a[0][1] * (a[1][0] * a[2][2] - a[1][2] * a[2][0])
                + a[0][2] * (a[1][0] * a[2][1] - a[1][1] * a[2][0]))
    scale = [max(abs(m[i][j]) for i in range(3)) or 1.0 for j in range(3)]
    ms = [[m[i][j] / scale[j] for j in range(3)] for i in range(3)]
    d = det(ms)
    x = []
    for j in range(3):
        mj = [[v[i] if jj == j else ms[i][jj] for jj in range(3)] for i in range(3)]
        x.append(det(mj) / d / scale[j])
    return x


# --- driver -----------------------------------------------------------------------------

def _surface_solutions(body, n, h_max, record=None):
    """The regular solutions carried from the centre to the surface; with a record, every step above
    the outermost liquid layer is kept (below it the solutions are not combinations of the final ones)."""
    segs = body.segments
    first = segs[0]
    r0 = START_FRACTION * first.r_out
    rho, k, mu = first.at(r0)
    sols = _liquid_start(n, r0) if first.liquid else _solid_start(n, r0, rho, k, mu)
    r = r0
    last_liquid = max((i for i, s in enumerate(segs) if s.liquid), default=-1)
    for i, s in enumerate(segs):
        if i > 0:
            prev = segs[i - 1]
            g = body.gravity(i, s.r_in) if s.r_in > 0 else 0.0
            if prev.liquid and not s.liquid:
                sols = _liquid_to_solid(sols, prev.at(prev.r_out)[0], g)
            elif s.liquid and not prev.liquid:
                sols = _solid_to_liquid(sols, s.at(s.r_in)[0], g)
            r = s.r_in
        sols = _propagate(body, i, sols, r, n, h_max, record if i > last_liquid else None)
    return sols


def love_numbers(body, n=2, h_max=H_MAX):
    """Tidal Love numbers (k, h, l) of degree n at the surface of `body`: real for elastic layers,
    complex when a segment carries a creep law (the imaginary part is negative for a lag)."""
    if not isinstance(body, Body):
        body = Body(body)
    segs = body.segments
    sols = _surface_solutions(body, n, h_max)
    a = body.radius
    ga = body.surface_gravity
    top = segs[-1]
    if top.liquid:
        y5, y7 = sols[0]
        c = (2 * n + 1) / a / y7
        k_n = c * y5 - 1.0
        return {"k": k_n, "h": 1.0 + k_n, "l": float("nan"), "surface_gravity": ga, "mass": body.mass}
    m = [[y[1] for y in sols], [y[3] for y in sols], [y[5] for y in sols]]
    c = _solve3(m, [0.0, 0.0, (2 * n + 1) / a])
    y = [sum(ci * s[j] for ci, s in zip(c, sols)) for j in range(6)]
    return {"k": y[4] - 1.0, "h": ga * y[0], "l": ga * y[2], "surface_gravity": ga, "mass": body.mass}


def love_profile(body, n=2, h_max=H_MAX):
    """The tidal solution y1..y6 of degree n at every radial step above the outermost liquid layer, for
    a unit tidal potential at the surface (the same solution love_numbers ends with). Returns
    (k, rows) with rows (segment index, r, (y1, ..., y6)) from the bottom up; a solid surface is needed."""
    if not isinstance(body, Body):
        body = Body(body)
    if body.segments[-1].liquid:
        raise ValueError("love_profile needs a solid surface layer")
    record = {"rows": [], "scale": 1.0}
    sols = _surface_solutions(body, n, h_max, record)
    a = body.radius
    m = [[y[1] for y in sols], [y[3] for y in sols], [y[5] for y in sols]]
    c = _solve3(m, [0.0, 0.0, (2 * n + 1) / a])
    rows = []
    for i, r, step, scale in record["rows"]:
        f = scale / record["scale"]
        rows.append((i, r, tuple(sum(ci * s[j] for ci, s in zip(c, step)) * f for j in range(6))))
    return rows[-1][2][4] - 1.0, rows


def kelvin(n, rho, mu, radius):
    """Love numbers of a homogeneous, incompressible, elastic sphere (Kelvin; Love 1911)."""
    g = 4.0 / 3.0 * math.pi * G * rho * radius
    mu_t = (2 * n * n + 4 * n + 3) / n * mu / (rho * g * radius)
    k = 3.0 / (2.0 * (n - 1)) / (1.0 + mu_t)
    h = (2 * n + 1) / (2.0 * (n - 1)) / (1.0 + mu_t)
    return {"k": k, "h": h}
