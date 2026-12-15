"""Regolith temperatures day and night: 1-D heat conduction (task T19, standard library only).

The model, its numbers and its grid are those of Hayne et al. 2017, Appendix A
(S-HAYNE-2017), the thermal model behind NASA's Diviner global regolith maps:

  rho c_p dT/dt = d/dz (K dT/dz)                          z = depth (m), down positive
  K   = K_c (1 + chi (T / 350 K)^3)                       contact + radiative conductivity
  K_c = K_d - (K_d - K_s)(rho_d - rho) / (rho_d - rho_s)  (A5)
  rho = rho_d - (rho_d - rho_s) exp(-z / H)               (A3)
  c_p = c0 + c1 T + c2 T^2 + c3 T^3 + c4 T^4              (A6)
  top:    K dT/dz + Q_s = eps sigma T^4,  Q_s = (1 - A(theta)) F   (A7)
          A(theta) = A0 + a (theta / 45 deg)^3 + b (theta / 90 deg)^8   (A8)
  bottom: K dT/dz = Q, the heat flowing up from the Moon's interior   (A30)

Discretisation is the paper's: nodes z_0 = 0 < z_1 < ... < z_N with
dz_0 = z_s / m and dz_i = dz_(i-1) (1 + 1/n) (A31-A33, z_s = diurnal skin depth); the
flux between nodes i and i+1 uses K_i; the surface temperature has no heat capacity
and comes from the energy balance with the 3-point slope (-3 T0 + 4 T1 - T2) / (2 dz_0);
the bottom node is T_N = T_(N-1) + Q dz_(N-1) / K_(N-1).

Time: the paper steps explicitly (A17). With a 3 mm top layer that needs steps of about
a second (2.5 million per lunar day), far too slow in plain Python, so this module solves
the SAME discrete equations implicitly (backward Euler: K and c_p iterated to the new
temperatures, surface balance by Newton). Same equations, so the same steady and periodic
answers; the time-step error is checked in tests by halving the step.

Deep layers: below `z_bottom` the temperature barely changes during a day or a year, so
`deep_profile` extends the column with the steady solution of K dT/dz = Q. That gives
temperatures at the depths where a habitat would be buried without integrating metres
of slow ground through decades of spin-up.

Not modelled (each small at a sunlit ridge, large in permanently dark craters):
sunlight scattered and heat radiated by surrounding terrain, earthshine, rocks
(Hayne 2017 appendix B), ice, and the polynomial c_p below about 30 K.
"""

import math

# --- constants and standard parameters (S-HAYNE-2017 Table A1 unless noted) ------------------
SIGMA_SB = 5.670374419e-8      # W m-2 K-4, exact in the 2019 SI (CODATA 2018)
SOLAR_CONSTANT = 1361.0        # W m-2 at 1 au (Kopp & Lean 2011)
SOLAR_CONSTANT_SIGMA = 0.5     # W m-2 (Kopp & Lean 2011: 1360.8 +/- 0.5 at solar minimum)
SYNODIC_DAY_S = 2.55024e6      # s, 29.5306 d
EMISSIVITY = 0.95              # infrared emissivity
A0_MOON_AVERAGE = 0.12         # Bond albedo at normal incidence, lunar average
ALBEDO_A = 0.06                # incidence-angle albedo terms (A8)
ALBEDO_B = 0.25
K_SURFACE = 7.4e-4             # W m-1 K-1, contact conductivity at the surface (K_s)
K_DEEP = 3.4e-3                # W m-1 K-1, contact conductivity at depth (K_d)
CHI = 2.7                      # radiative conductivity parameter
RHO_SURFACE = 1100.0           # kg m-3 (rho_s)
RHO_DEEP = 1800.0              # kg m-3 (rho_d)
H_STANDARD = 0.06              # m, density e-folding scale (map average; range 0 to >0.2 m)
H_RANGE = (0.0, 0.2)
CP_COEFFS = (-3.6125, 2.7431, 2.3616e-3, -1.2340e-5, 8.9093e-9)   # J kg-1 K-(1..5)
Q_GEOTHERMAL = 0.018           # W m-2 (Langseth et al. 1976: 0.021 Apollo 15, 0.016 Apollo 17)
Q_GEOTHERMAL_RANGE = (0.014, 0.021)
LOLA_TO_BOLOMETRIC = 0.49      # bolometric albedo = 0.49 x LOLA 1064 nm normal albedo (sec. 3.2.2)
CP_FOR_GRID = 600.0            # J kg-1 K-1, only used to size the grid (as heat1d's cp0)
AU_KM = 149597870.7


# --- material properties --------------------------------------------------------------------

def heat_capacity(t):
    """Specific heat c_p (J/kg/K) at temperature t (K), the paper's polynomial.

    Fitted to lunar samples from below 90 K to above 400 K. It is too high below about
    30 K (it should fall as T^3) and negative below 1.3 K, so it is clamped there.
    """
    c0, c1, c2, c3, c4 = CP_COEFFS
    return max(c0 + t * (c1 + t * (c2 + t * (c3 + t * c4))), 1.0)


def density(z, h=H_STANDARD):
    """Bulk density (kg/m^3) at depth z (m). h = 0 means dense soil right to the surface."""
    if h <= 0.0:
        return RHO_DEEP
    return RHO_DEEP - (RHO_DEEP - RHO_SURFACE) * math.exp(-z / h)


def contact_conductivity(rho, ks=K_SURFACE, kd=K_DEEP):
    """K_c (W/m/K) for bulk density rho, linear between the surface and deep values (A5)."""
    return kd - (kd - ks) * (RHO_DEEP - rho) / (RHO_DEEP - RHO_SURFACE)


def conductivity(kc, t, chi=CHI):
    """Total conductivity: contact part plus radiation across pores (grows as T^3)."""
    return kc * (1.0 + chi * (t / 350.0) ** 3)


def albedo(theta, a0=A0_MOON_AVERAGE, a=ALBEDO_A, b=ALBEDO_B):
    """Bond albedo for sunlight arriving at incidence angle theta (rad) from the surface normal.

    Empirical (Keihm 1984 form, constants refitted to Diviner by Hayne 2017). It climbs
    steeply at grazing light: at 88 deg it is about A0 + 0.66. That is how the model
    matches Diviner at high latitude; at the poles it is an extrapolation and a main
    uncertainty (see tools/thermal_validation.py, which tests it against Diviner at CR1).
    """
    return a0 + a * (theta / (math.pi / 4.0)) ** 3 + b * (theta / (math.pi / 2.0)) ** 8


def bolometric_albedo_from_lola(normal_albedo_1064):
    return LOLA_TO_BOLOMETRIC * normal_albedo_1064


def skin_depth(kappa, period=SYNODIC_DAY_S):
    """Depth (m) where a periodic temperature wave falls to 1/e: sqrt(kappa P / pi) (A31)."""
    return math.sqrt(kappa * period / math.pi)


def surface_skin_depth(period=SYNODIC_DAY_S, ks=K_SURFACE):
    return skin_depth(ks / (RHO_SURFACE * CP_FOR_GRID), period)


def hayne_grid(z_bottom, m=10, n=5, zs=None):
    """Node depths (m): dz_0 = zs/m, each layer (1 + 1/n) thicker, until z_bottom is passed.

    Paper default m = 10, n = 5 (n = 20 'for accuracy'); zs = diurnal skin depth of the
    surface layer (3.0 cm with the standard parameters).
    """
    if zs is None:
        zs = surface_skin_depth()
    z = [0.0]
    dz = zs / m
    while z[-1] < z_bottom:
        z.append(z[-1] + dz)
        dz *= 1.0 + 1.0 / n
    return z


# --- the column ------------------------------------------------------------------------------

class Column:
    """One column of regolith: grid, properties and temperatures, stepped implicitly."""

    def __init__(self, z_bottom=1.0, h=H_STANDARD, m=10, n=5, q_geo=Q_GEOTHERMAL,
                 emissivity=EMISSIVITY, chi=CHI, ks=K_SURFACE, kd=K_DEEP, z=None):
        self.z = list(z) if z is not None else hayne_grid(z_bottom, m, n)
        self.n = len(self.z) - 1                       # index of the bottom node
        if self.n < 3:
            raise ValueError("need at least 4 nodes")
        self.dz = [self.z[i + 1] - self.z[i] for i in range(self.n)]
        self.h, self.q_geo, self.emissivity, self.chi = h, q_geo, emissivity, chi
        self.ks, self.kd = ks, kd
        self.rho = [density(zi, h) for zi in self.z]
        self.kc = [contact_conductivity(r, ks, kd) for r in self.rho]
        # geometric factors of the interior update (A17): alpha_i = g1_i K_(i-1), beta_i = g2_i K_i
        self.g1 = [0.0] * (self.n + 1)
        self.g2 = [0.0] * (self.n + 1)
        for i in range(1, self.n):
            d3 = self.dz[i] * self.dz[i - 1] * (self.dz[i] + self.dz[i - 1])
            self.g1[i] = 2.0 * self.dz[i] / d3
            self.g2[i] = 2.0 * self.dz[i - 1] / d3
        self.t = [250.0] * (self.n + 1)
        self.iterations = 0                            # Picard/Newton iterations used (diagnostic)

    # initial profile (A34-A36)
    def init_profile(self, t_noon):
        """Start from the paper's profile: bottom T0/sqrt(2), exponential toward the top."""
        tn = t_noon / math.sqrt(2.0)
        hh = self.h if self.h > 0 else 0.06
        self.t = [tn - (tn - t_noon) * math.exp(-zi / hh) for zi in self.z]

    def set_uniform(self, t):
        self.t = [float(t)] * (self.n + 1)

    def conductivities(self, temps=None):
        temps = self.t if temps is None else temps
        chi = self.chi
        return [kc * (1.0 + chi * (tt / 350.0) ** 3) for kc, tt in zip(self.kc, temps)]

    def step(self, dt, qs, tol=1e-3, max_iter=12):
        """Advance dt seconds with absorbed surface flux qs (W/m^2) held over the step.

        Backward Euler; K and c_p are taken at the new temperatures by repeated solves.
        Returns the new surface temperature.
        """
        n = self.n
        told = self.t
        cur = list(told)
        z_dz0 = self.dz[0]
        eps_sigma = self.emissivity * SIGMA_SB
        chi350 = self.chi / 350.0 ** 3
        kc, rho, g1, g2 = self.kc, self.rho, self.g1, self.g2
        q_geo = self.q_geo
        a = [0.0] * n       # sub-diagonal
        b = [0.0] * n       # diagonal
        c = [0.0] * n       # super-diagonal
        r = [0.0] * n       # right-hand side
        for it in range(max_iter):
            k = [kc[i] * (1.0 + chi350 * cur[i] ** 3) for i in range(n + 1)]
            # interior rows 1..n-1
            for i in range(1, n):
                ti = cur[i]
                cp = CP_COEFFS[0] + ti * (CP_COEFFS[1] + ti * (CP_COEFFS[2] + ti * (CP_COEFFS[3] + ti * CP_COEFFS[4])))
                if cp < 1.0:
                    cp = 1.0
                cap = rho[i] * cp / dt
                al = g1[i] * k[i - 1]
                be = g2[i] * k[i]
                a[i] = -al
                b[i] = cap + al + be
                c[i] = -be
                r[i] = cap * told[i]
            # bottom: T_n = T_(n-1) + q_b, folded into row n-1
            qb = q_geo * self.dz[n - 1] / k[n - 1]
            be_last = -c[n - 1]
            b[n - 1] -= be_last
            r[n - 1] += be_last * qb
            c[n - 1] = 0.0
            # surface: f(T0, T1, T2) = K0 D + qs - eps sigma T0^4 = 0, linearised (Newton)
            t0, t1, t2 = cur[0], cur[1], cur[2]
            k0 = k[0]
            dk0 = 3.0 * kc[0] * chi350 * t0 * t0
            dd = (-3.0 * t0 + 4.0 * t1 - t2) / (2.0 * z_dz0)
            f = k0 * dd + qs - eps_sigma * t0 ** 4
            a00 = dk0 * dd - 3.0 * k0 / (2.0 * z_dz0) - 4.0 * eps_sigma * t0 ** 3
            a01 = 2.0 * k0 / z_dz0
            a02 = -k0 / (2.0 * z_dz0)
            r0 = -f + a00 * t0 + a01 * t1 + a02 * t2
            # eliminate T2 with row 1:  row0 += (a02 / beta1) * row1
            w = a02 / (-c[1])
            b0 = a00 + w * a[1]
            c0 = a01 + w * b[1]
            r0 += w * r[1]
            # Thomas algorithm on rows 0..n-1 (row 0: b0 T0 + c0 T1 = r0)
            cp_ = [0.0] * n
            dp_ = [0.0] * n
            cp_[0] = c0 / b0
            dp_[0] = r0 / b0
            for i in range(1, n):
                m_ = b[i] - a[i] * cp_[i - 1]
                cp_[i] = c[i] / m_
                dp_[i] = (r[i] - a[i] * dp_[i - 1]) / m_
            new = [0.0] * (n + 1)
            new[n - 1] = dp_[n - 1]
            for i in range(n - 2, -1, -1):
                new[i] = dp_[i] - cp_[i] * new[i + 1]
            new[n] = new[n - 1] + q_geo * self.dz[n - 1] / (kc[n - 1] * (1.0 + chi350 * new[n - 1] ** 3))
            if new[0] < 2.0:                     # guard against a wild first Newton step
                new[0] = 2.0
            change = max(abs(x - y) for x, y in zip(new, cur))
            cur = new
            if change < tol:
                break
        self.iterations += it + 1
        self.t = cur
        return cur[0]

    def surface_flux_residual(self, qs):
        """Energy balance error at the surface (W/m^2) for the current temperatures."""
        t0, t1, t2 = self.t[0], self.t[1], self.t[2]
        k0 = conductivity(self.kc[0], t0, self.chi)
        return k0 * (-3.0 * t0 + 4.0 * t1 - t2) / (2.0 * self.dz[0]) + qs - self.emissivity * SIGMA_SB * t0 ** 4

    def temperature_at(self, depth):
        """Linear interpolation between nodes; raises if below the column."""
        z = self.z
        if depth < 0 or depth > z[-1]:
            raise ValueError("depth outside the column; use deep_profile below it")
        for i in range(self.n):
            if z[i + 1] >= depth:
                f = (depth - z[i]) / (z[i + 1] - z[i])
                return self.t[i] * (1 - f) + self.t[i + 1] * f
        return self.t[-1]


def deep_profile(t_top, z_top, depths, q_geo=Q_GEOTHERMAL, h=H_STANDARD, chi=CHI,
                 ks=K_SURFACE, kd=K_DEEP, step=0.005):
    """Steady temperatures (K) at `depths` (m, each >= z_top) below a column bottom.

    Integrates dT/dz = Q / K(T, z) downward from T(z_top) = t_top (midpoint rule, 5 mm
    steps). Valid where the day/night and yearly waves have died out (several skin
    depths): there the time-mean heat flow equals Q at every depth.
    """
    out = []
    z, t = z_top, t_top

    def grad(zz, tt):
        return q_geo / conductivity(contact_conductivity(density(zz, h), ks, kd), tt, chi)
    for d in sorted(depths):
        if d < z_top - 1e-12:
            raise ValueError("depth above the column bottom")
        while z < d - 1e-12:
            s = min(step, d - z)
            tm = t + 0.5 * s * grad(z, t)
            t += s * grad(z + 0.5 * s, tm)
            z += s
        out.append(t)
    order = sorted(range(len(depths)), key=lambda i: depths[i])
    res = [0.0] * len(depths)
    for k, i in enumerate(order):
        res[i] = out[k]
    return res


# --- sunlight on a surface -----------------------------------------------------------------

def absorbed_flux(cos_inc, visible_fraction=1.0, r_au=1.0, a0=A0_MOON_AVERAGE,
                  a=ALBEDO_A, b=ALBEDO_B, solar_constant=SOLAR_CONSTANT):
    """Absorbed sunlight Q_s (W/m^2) on a surface whose normal makes angle acos(cos_inc) with the Sun."""
    if cos_inc <= 0.0 or visible_fraction <= 0.0:
        return 0.0
    theta = math.acos(min(cos_inc, 1.0))
    alb = min(albedo(theta, a0, a, b), 1.0)
    return (1.0 - alb) * solar_constant / (r_au * r_au) * cos_inc * visible_fraction


def flat_cos_incidence(lat_rad, dec_rad, hour_angle_rad):
    """cos of the Sun's zenith angle on level ground (A9)."""
    return (math.sin(lat_rad) * math.sin(dec_rad)
            + math.cos(lat_rad) * math.cos(dec_rad) * math.cos(hour_angle_rad))


def noon_equilibrium_temperature(a0=A0_MOON_AVERAGE, r_au=1.0, cos_inc=1.0, emissivity=EMISSIVITY):
    """Radiative equilibrium temperature under the noon Sun (A34)."""
    q = absorbed_flux(cos_inc, 1.0, r_au, a0)
    return (q / (emissivity * SIGMA_SB)) ** 0.25


# --- periodic runs on level ground (validation cases) --------------------------------------

def periodic_flat(lat_deg, a0=A0_MOON_AVERAGE, r_au=1.0, dec_deg=0.0, h=H_STANDARD,
                  z_bottom=0.6, steps_per_day=2880, spinup_steps_per_day=96,
                  spinup_days_max=400, tol_k=0.002, m=10, n=5, depths=(),
                  q_geo=Q_GEOTHERMAL, keep_series=True):
    """Repeat the same lunar day until it repeats itself; return that day.

    Level ground at latitude lat_deg, Sun at declination dec_deg and r_au. Spin-up uses
    coarse implicit steps and, after each day, resets the part of the column below ~6
    skin depths to the steady profile under the current mean at that depth (it would
    otherwise take decades to settle); it stops when that mean moves less than tol_k
    per day. Then one day at the fine step is recorded (after one unrecorded fine day).

    Returns dict: t_surface (list over the day, starting at noon), times_s, local hours,
    max/min/mean surface T, mean T at each requested depth (from the column, or the
    steady extension below it), and spin-up diagnostics.
    """
    lat, dec = math.radians(lat_deg), math.radians(dec_deg)
    col = Column(z_bottom=z_bottom, h=h, m=m, n=n, q_geo=q_geo)
    ceq = max(flat_cos_incidence(lat, dec, 0.0), 0.0)
    col.init_profile(noon_equilibrium_temperature(a0, r_au, max(ceq, 0.05)))
    p = SYNODIC_DAY_S

    def qs_at(tsec):
        ci = flat_cos_incidence(lat, dec, 2.0 * math.pi * tsec / p)
        return absorbed_flux(ci, 1.0, r_au, a0)

    # anchor depth for the reset: about 6 diurnal skin depths of the deep material
    kap_deep = K_DEEP * (1 + CHI * (250.0 / 350.0) ** 3) / (RHO_DEEP * heat_capacity(250.0))
    z_anchor = min(6.0 * skin_depth(kap_deep, p), 0.5 * col.z[-1])
    ia = next(i for i, zz in enumerate(col.z) if zz >= z_anchor)
    dt = p / spinup_steps_per_day
    last = None
    days_used = 0
    for day in range(spinup_days_max):
        sums = [0.0] * (col.n + 1)
        for s in range(spinup_steps_per_day):
            col.step(dt, qs_at((s + 1) * dt))
            for i in range(col.n + 1):
                sums[i] += col.t[i]
        mean = [x / spinup_steps_per_day for x in sums]
        # reset below the anchor to the steady profile under the anchor's mean
        target = deep_profile(mean[ia], col.z[ia], col.z[ia:], q_geo, h)
        for j, i in enumerate(range(ia, col.n + 1)):
            col.t[i] += target[j] - mean[i]
        days_used = day + 1
        if last is not None and abs(mean[ia] - last) < tol_k:
            break
        last = mean[ia]
    dt = p / steps_per_day
    for s in range(steps_per_day):                       # settle at the fine step
        col.step(dt, qs_at((s + 1) * dt))
    ts, times = [], []
    sums = [0.0] * (col.n + 1)
    for s in range(steps_per_day):
        tsec = (s + 1) * dt
        ts.append(col.step(dt, qs_at(tsec)))
        times.append(tsec)
        for i in range(col.n + 1):
            sums[i] += col.t[i]
    mean_nodes = [x / steps_per_day for x in sums]
    out = {
        "lat_deg": lat_deg, "a0": a0, "r_au": r_au, "dec_deg": dec_deg, "h_m": h,
        "z_bottom_m": col.z[-1], "nodes": col.n + 1, "dt_s": dt,
        "spinup_days": days_used,
        "t_max": max(ts), "t_min": min(ts), "t_mean": sum(ts) / len(ts),
        "t_noon": ts[-1],                       # last step lands exactly on noon
        "t_midnight": ts[steps_per_day // 2 - 1],
        "mean_at_depth": {},
        "z_nodes": col.z, "mean_nodes": mean_nodes,
    }
    for d in depths:
        if d <= col.z[-1]:
            for i in range(col.n):
                if col.z[i + 1] >= d:
                    f = (d - col.z[i]) / (col.z[i + 1] - col.z[i])
                    out["mean_at_depth"][d] = mean_nodes[i] * (1 - f) + mean_nodes[i + 1] * f
                    break
        else:
            out["mean_at_depth"][d] = deep_profile(mean_nodes[-1], col.z[-1], [d], q_geo, h)[0]
    if keep_series:
        out["t_surface"] = ts
        out["times_s"] = times
        out["local_hour"] = [(12.0 + 24.0 * tt / p) % 24.0 for tt in times]
    return out


# --- real dates at a real site (polar sites: sun near the horizon, shadows, slopes) --------------

def sun_track(sun, et_start, n_steps, step_s=3600.0):
    """[(et, unit Sun vector in MOON_ME, distance in au)] at et_start + k step_s, k = 0..n_steps.

    sun: worldsim.ephem.SunInMoonFrame (DE421 + Moon orientation).
    """
    out = []
    for k in range(n_steps + 1):
        et = et_start + k * step_s
        s, dist_km = sun.sun_vector(et)
        out.append((et, s, dist_km / AU_KM))
    return out


def facet_geometry(grid, i, j):
    """Local frame (up, map-x, map-y) and the ground's unit normal at cell (i, j), Moon body frame.

    The normal comes from the height gradient by central differences over 2 cells:
    n = up - dh/dx ex - dh/dy ey, normalised. Returns (frame, normal, slope_deg, aspect_deg),
    aspect = map direction the slope faces (deg from +y toward +x).
    """
    from worldsim.site import local_frame
    up, ex, ey = local_frame(grid, i, j)
    i1, i2 = max(i - 1, 0), min(i + 1, grid.n_rows - 1)
    j1, j2 = max(j - 1, 0), min(j + 1, grid.n_cols - 1)
    gx = (grid.height(i, j2) - grid.height(i, j1)) / ((j2 - j1) * grid.cell)
    gy = (grid.height(i1, j) - grid.height(i2, j)) / ((i2 - i1) * grid.cell)
    nv = [up[k] - gx * ex[k] - gy * ey[k] for k in range(3)]
    norm = math.sqrt(sum(c * c for c in nv))
    normal = tuple(c / norm for c in nv)
    slope = math.degrees(math.atan(math.hypot(gx, gy)))
    aspect = math.degrees(math.atan2(-gx, -gy)) % 360.0
    return (up, ex, ey), normal, slope, aspect


def facet_flux(track, frame, normal, horizon, a0, a=ALBEDO_A, b=ALBEDO_B,
               solar_constant=SOLAR_CONSTANT):
    """Absorbed sunlight (W/m^2) on one facet at each point of a sun track.

    Direct sunlight only: the visible part of the solar disk above the terrain horizon
    (worldsim.site, disk-area weighted) times the incidence on the tilted facet, times
    (1 - A(theta)). Light scattered or emitted by surrounding terrain is left out.
    """
    from worldsim.site import sun_in_grid_vec, horizon_at, visible_sun_fraction
    out = []
    nx, ny, nz = normal
    for _et, s, r_au in track:
        el, az = sun_in_grid_vec(frame, s)
        f = visible_sun_fraction(el, horizon_at(horizon, az))
        if f <= 0.0:
            out.append(0.0)
            continue
        c = nx * s[0] + ny * s[1] + nz * s[2]
        out.append(absorbed_flux(c, f, r_au, a0, a, b, solar_constant))
    return out


def run_flux_series(flux, step_s, record_from=0, z_bottom=1.5, h=H_STANDARD,
                    q_geo=Q_GEOTHERMAL, reset_every=0, resets=0,
                    depths=(0.1, 0.3, 0.5, 1.0), deep_depths=(2.0, 3.0), t_init=None,
                    surface_callback=None, m=10, n=5):
    """Run one regolith column through an absorbed-flux series; collect temperature statistics.

    flux[k] is the absorbed flux at time k step_s; step k -> k+1 uses flux[k+1] (implicit).
    Steps before `record_from` are spin-up. During spin-up, after each of the first `resets`
    blocks of `reset_every` steps, the column below about 0.4 m is shifted so that its mean
    over the block matches the steady profile under the block-mean temperature at 0.4 m: the
    slow deep layers then settle in a few years instead of decades. Leave at least a year
    without resets before recording.

    Returns dict with, over the recorded steps: surface min/max/mean and the steps where the
    extremes happened; min/max/mean at each depth in `depths` (inside the column); steady
    temperatures at `deep_depths` (below the column) from the mean bottom temperature; and the
    yearly-type swing still left at the column bottom (max - min there).
    surface_callback(k, t_surface), if given, is called at every recorded step k.
    """
    col = Column(z_bottom=z_bottom, h=h, q_geo=q_geo, m=m, n=n)
    if t_init is None:
        span = flux[: max(2, min(len(flux), record_from or len(flux)))]
        q_mean = sum(span) / len(span)
        t_init = ((q_mean + q_geo) / (col.emissivity * SIGMA_SB)) ** 0.25
    col.set_uniform(t_init)
    z_anchor = 0.4 if z_bottom > 0.8 else 0.5 * z_bottom
    ia = next(i for i, zz in enumerate(col.z) if zz >= z_anchor)
    nn = col.n + 1
    block_sum = [0.0] * nn
    block_count = 0
    resets_done = 0
    idx = []
    for d in depths:
        if d > col.z[-1]:
            raise ValueError("depth %.2f m is below the column (z_bottom %.2f m)" % (d, col.z[-1]))
        i = next(i for i in range(col.n) if col.z[i + 1] >= d)
        idx.append((d, i, (d - col.z[i]) / (col.z[i + 1] - col.z[i])))
    st = {d: [1e9, -1e9, 0.0] for d in depths}
    s_min, s_max, s_sum, k_min, k_max = 1e9, -1e9, 0.0, -1, -1
    b_min, b_max, b_sum = 1e9, -1e9, 0.0
    nrec = 0
    for k in range(1, len(flux)):
        ts = col.step(step_s, flux[k])
        if k < record_from:
            if resets_done < resets and reset_every > 0:
                tt = col.t
                for i in range(nn):
                    block_sum[i] += tt[i]
                block_count += 1
                if block_count == reset_every:
                    mean = [x / block_count for x in block_sum]
                    target = deep_profile(mean[ia], col.z[ia], col.z[ia:], q_geo, h)
                    for jj, i in enumerate(range(ia, nn)):
                        col.t[i] += target[jj] - mean[i]
                    block_sum = [0.0] * nn
                    block_count = 0
                    resets_done += 1
            continue
        nrec += 1
        if ts < s_min:
            s_min, k_min = ts, k
        if ts > s_max:
            s_max, k_max = ts, k
        s_sum += ts
        tt = col.t
        for d, i, f in idx:
            v = tt[i] * (1 - f) + tt[i + 1] * f
            rec = st[d]
            if v < rec[0]:
                rec[0] = v
            if v > rec[1]:
                rec[1] = v
            rec[2] += v
        tb = tt[-1]
        b_sum += tb
        if tb < b_min:
            b_min = tb
        if tb > b_max:
            b_max = tb
        if surface_callback is not None:
            surface_callback(k, ts)
    if nrec == 0:
        raise ValueError("nothing recorded: record_from beyond the series")
    b_mean = b_sum / nrec
    out = {
        "steps_recorded": nrec, "step_s": step_s, "z_bottom_m": col.z[-1], "nodes": nn,
        "surface": {"min": s_min, "max": s_max, "mean": s_sum / nrec, "k_min": k_min, "k_max": k_max},
        "depths": {d: {"min": v[0], "max": v[1], "mean": v[2] / nrec} for d, v in st.items()},
        "bottom": {"min": b_min, "max": b_max, "mean": b_mean},
        "deep": {},
        "resets_done": resets_done,
        "iterations_per_step": col.iterations / max(1, len(flux) - 1),
    }
    if deep_depths:
        vals = deep_profile(b_mean, col.z[-1], [max(d, col.z[-1]) for d in deep_depths], q_geo, h)
        out["deep"] = {d: v for d, v in zip(deep_depths, vals)}
    return out
