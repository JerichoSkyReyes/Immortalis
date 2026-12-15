"""A nearside-farside difference in mantle stiffness and the Moon's degree-3 tide (task T15f, standard library only).

GRAIL's newest degree-3 Love number, k3 = 0.0163 +/- 0.0007 (Park et al. 2025, with the extended
mission), is about 70% above what any layered Moon gives (0.0093-0.0100 in T15d and T15g, 0.00945
in Park et al.). Park et al. explain it by a 2-3% difference in mantle shear modulus between the
near and the far side. The mechanism: Earth's degree-2 tide acting on a Moon whose stiffness has a
degree-1 (nearside-farside) pattern raises degree-3 gravity that varies in step with the tide.
GRAIL fits time-varying degree-3 gravity with k3 times the degree-3 tide, which is about 200 times
weaker than the degree-2 tide, so a small coupling shows up as a large change in k3.

Method: first-order perturbation theory through the reciprocity theorem. For unit tidal potentials
V_A = (r/a)^l_A Y_A with displacements u_A from the layered solver (worldsim.love.love_profile), a
change dmu(r, theta, phi) of the shear modulus changes the response of harmonic B to forcing A by

    dK_BA = -4 pi G / ((2 l_B + 1) a) * integral 2 dmu dev(eps(u_A)) : dev(eps(u_B)) dV

(real orthonormal harmonics Y, no Condon-Shortley phase; potentials positive, as in love.py). The
strain contraction splits into three radial and three angular integrals; the angular ones are done
on a Gauss-Legendre grid. For B = A and a uniform dmu this is the derivative of the layered k,
which the checks compare with the solver itself. The apparent k_3m GRAIL would find is

    k_3m = k3 + sum_A dK_BA cov(v_A, v_B) / var(v_B),   B = (3, m, cos and sin),

with v(t) Earth's tidal forcing coefficients in the Moon's principal-axis frame (DE421 and its
lunar orientation) over the GRAIL mapping (1 March - 29 May and 30 August - 14 December 2012),
time-variable parts only (the constant part is absorbed in the static gravity field). Love numbers
are restated to the 1738 km reference radius of the measurements.

The pattern follows Park et al. (2025, Eq. 6): dmu/mu = 0.01 * mu11 * Y11 over the mantle (Moho to
core), with Y11 = sqrt(3/4pi) sin(theta) cos(phi), largest at the sub-Earth point. Here a negative
mu11 is a softer (warmer) near side.

    python -m worldsim.moon_lateral              computes everything (about 15 s) when the VPREMOON
                                                 table and the JPL kernels are in data/nasa
    python -m worldsim.moon_lateral --evidence   also stores the result in evidence/moon_lateral.json
"""

import argparse
import datetime
import json
import math
import sys
from pathlib import Path

from . import creep
from . import love
from . import moon_creep as mc
from . import moon_love
from . import moon_soft_layer as sl
from .constants import G

ROOT = Path(__file__).resolve().parents[1]
DATA = mc.DATA
EVIDENCE = ROOT / "evidence" / "moon_lateral.json"
REF_RADIUS_M = mc.REF_RADIUS_M

# Measured and published (S-PARK-2025, GL1800F, 15 x formal sigma)
K3_SINGLE = mc.K3_PARK                                         # case 1: one k3 for all orders
K3_BY_ORDER = {0: (0.0159, 0.0011), 1: (0.0141, 0.0015), 2: (0.0173, 0.0015), 3: (0.0145, 0.0024)}   # case 2
K3_LAYERED_PARK = mc.K3_SPHERICAL_PARK                         # their 1D reference model
PARK_MU11 = (2.74, 1.3)                                        # preferred value and 3-sigma half-width (percent)
PARK_PEAK_DEPTH_KM = 600.0                                     # "peak sensitivity at roughly 600 km depth"
PARK_TEMPERATURE_K = (100.0, 200.0)                            # nearside-farside temperature difference
PARK_DMU_DT_PA_K = -1.35e7                                     # olivine, -1.35e-2 GPa/K
PARK_FORCING_RATIO = (1.0 / 300.0, 1.0 / 200.0)               # their V3m / V2m
PARK_LVZ_DROP = 0.97                                           # 97% lower monthly shear modulus 1257-1407 km deep
PARK_LVZ_DEPTH_KM = 1257.0
GRAIL_WINDOWS = ((datetime.datetime(2012, 3, 1), datetime.datetime(2012, 5, 30)),
                 (datetime.datetime(2012, 8, 30), datetime.datetime(2012, 12, 15)))
STEP_HOURS = 1.0
GRID = (36, 48)                                                # Gauss-Legendre nodes in colatitude, points in longitude
CAP_GRID = (36, 384)                                           # the hemispheric cap needs a fine longitude grid
DEPTH_SHELL_KM = 100.0
TEMPERATURE_DEPTH_KM = 700.0                                   # where the rigidity for the temperature estimate is read


# --- spherical harmonics (degree <= 3) ------------------------------------------------------

def _plm(l, m, c, s):
    """Unnormalised associated Legendre function P_lm(cos t), no Condon-Shortley phase, and its
    first and second derivatives in the colatitude t (degree <= 3)."""
    tab = {
        (0, 0): (1.0, 0.0, 0.0),
        (1, 0): (c, -s, -c),
        (1, 1): (s, c, -s),
        (2, 0): ((3 * c * c - 1) / 2, -3 * c * s, -3 * (c * c - s * s)),
        (2, 1): (3 * c * s, 3 * (c * c - s * s), -12 * c * s),
        (2, 2): (3 * s * s, 6 * s * c, 6 * (c * c - s * s)),
        (3, 0): ((5 * c ** 3 - 3 * c) / 2, 1.5 * s * (1 - 5 * c * c), 1.5 * (c + 10 * c * s * s - 5 * c ** 3)),
        (3, 1): (1.5 * s * (5 * c * c - 1), 1.5 * (5 * c ** 3 - c - 10 * c * s * s), 1.5 * (s + 10 * s ** 3 - 35 * c * c * s)),
        (3, 2): (15 * c * s * s, 15 * (2 * c * c * s - s ** 3), 15 * (2 * c ** 3 - 7 * c * s * s)),
        (3, 3): (15 * s ** 3, 45 * s * s * c, 45 * (2 * s * c * c - s ** 3)),
    }
    return tab[(l, m)]


def _norm(l, m):
    return math.sqrt((2 * l + 1) / (4 * math.pi) * math.factorial(l - m) / math.factorial(l + m) * (1 if m == 0 else 2))


def ylm(h, t, p):
    """Real orthonormal harmonic h = (l, m, 'c' or 's') at colatitude t, longitude p, with its
    derivatives: (Y, Y_t, Y_tt, Y_p, Y_pp, Y_tp)."""
    l, m, kind = h
    big_p, pt, ptt = _plm(l, m, math.cos(t), math.sin(t))
    n = _norm(l, m)
    if kind == "c":
        f, fp, fpp = math.cos(m * p), -m * math.sin(m * p), -m * m * math.cos(m * p)
    else:
        f, fp, fpp = math.sin(m * p), m * math.cos(m * p), -m * m * math.sin(m * p)
    return (n * big_p * f, n * pt * f, n * ptt * f, n * big_p * fp, n * big_p * fpp, n * pt * fp)


def harmonics(degrees=(2, 3)):
    return [(l, m, k) for l in degrees for m in range(l + 1) for k in (("c",) if m == 0 else ("c", "s"))]


def gauss_legendre(n):
    """Nodes and weights of n-point Gauss-Legendre quadrature on [-1, 1]."""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = math.cos(math.pi * (i - 0.25) / (n + 0.5))
        for _ in range(100):
            p0, p1 = 1.0, x
            for k in range(2, n + 1):
                p0, p1 = p1, ((2 * k - 1) * x * p1 - (k - 1) * p0) / k
            dp = n * (x * p1 - p0) / (x * x - 1.0)
            dx = p1 / dp
            x -= dx
            if abs(dx) < 1e-16:
                break
        xs.append(x)
        ws.append(2.0 / ((1.0 - x * x) * dp * dp))
    return xs, ws


def sphere_grid(n_theta, n_phi):
    """(theta, phi, weight) over the unit sphere; the weights sum to 4 pi."""
    xs, ws = gauss_legendre(n_theta)
    return [(math.acos(x), 2.0 * math.pi * (j + 0.5) / n_phi, w * 2.0 * math.pi / n_phi)
            for x, w in zip(xs, ws) for j in range(n_phi)]


def y11(t, p):
    """Park et al.'s nearside-farside pattern: orthonormal Y11, largest at the sub-Earth point."""
    return math.sqrt(3.0 / (4.0 * math.pi)) * math.sin(t) * math.cos(p)


def nearside_cap(t, p):
    """1 on the hemisphere centred on the sub-Earth point, 0 on the far side."""
    return 1.0 if math.cos(p) > 0.0 else 0.0


def uniform(t, p):
    return 1.0


def angular_integrals(a, b, pattern, grid):
    """I0 = int P Y_a Y_b, IG = int P (Y_tt Y'_tt + W W' + 2 Z Z'), IH = int P grad Y . grad Y' over the
    unit sphere, with W = Y_pp / sin^2 + cot Y_t and Z = (Y_tp - cot Y_p) / sin."""
    i0 = ig = ih = 0.0
    for t, p, w in grid:
        wp = w * pattern(t, p)
        if wp == 0.0:
            continue
        s, c = math.sin(t), math.cos(t)
        ya, yb = ylm(a, t, p), ylm(b, t, p)
        wa, wb = ya[4] / (s * s) + c / s * ya[1], yb[4] / (s * s) + c / s * yb[1]
        za, zb = (ya[5] - c / s * ya[3]) / s, (yb[5] - c / s * yb[3]) / s
        i0 += wp * ya[0] * yb[0]
        ig += wp * (ya[2] * yb[2] + wa * wb + 2.0 * za * zb)
        ih += wp * (ya[1] * yb[1] + ya[3] * yb[3] / (s * s))
    return i0, ig, ih


_ANGULAR = {}


def angular_table(pattern, grid, degrees=(2, 3)):
    """angular_integrals for every pair of harmonics of the given degrees, in one pass over the grid
    (the same sums in the same order). Kept per pattern and grid: they do not depend on the interior."""
    key = (pattern, id(grid), degrees)
    hit = _ANGULAR.get(key)
    if hit is not None and hit[0] is grid:
        return hit[1]
    hs = harmonics(degrees)
    pairs = [(a, b) for i, a in enumerate(hs) for b in hs[i:]]
    sums = {pr: [0.0, 0.0, 0.0] for pr in pairs}
    for t, p, w in grid:
        wp = w * pattern(t, p)
        if wp == 0.0:
            continue
        s, c = math.sin(t), math.cos(t)
        vals = {}
        for h in hs:
            y = ylm(h, t, p)
            vals[h] = (y, y[4] / (s * s) + c / s * y[1], (y[5] - c / s * y[3]) / s)
        for a, b in pairs:
            (ya, wa, za), (yb, wb, zb) = vals[a], vals[b]
            acc = sums[(a, b)]
            acc[0] += wp * ya[0] * yb[0]
            acc[1] += wp * (ya[2] * yb[2] + wa * wb + 2.0 * za * zb)
            acc[2] += wp * (ya[1] * yb[1] + ya[3] * yb[3] / (s * s))
    table = {pr: tuple(v) for pr, v in sums.items()}
    _ANGULAR[key] = (grid, table)
    return table


# --- radial part ----------------------------------------------------------------------------

def strain_terms(body, n, h_max=love.H_MAX):
    """Radial strain functions of the degree-n tidal solution (unit potential at the surface) in the
    solid layers above the core: (segment index, r, mu, a1, a2, a3, a4, t) with
    eps_rr = a1 Y, eps_tt = a2 Y + a3 Y_tt, eps_pp = a2 Y + a3 W, eps_rt = a4 Y_t, eps_rp = a4 Y_p / sin,
    eps_tp = a3 Z and trace t Y."""
    k, prof = love.love_profile(body, n, h_max)
    ll = n * (n + 1)
    out = []
    for i, r, y in prof:
        _rho, kb, mu = body.segments[i].at(r)
        lam = kb - 2.0 * mu / 3.0
        a1 = (y[1] - lam * (2.0 * y[0] - ll * y[2]) / r) / (lam + 2.0 * mu)
        a2, a3, a4 = y[0] / r, y[2] / r, y[3] / (2.0 * mu)
        out.append((i, r, mu, a1, a2, a3, a4, a1 + 2.0 * a2 - ll * a3))
    return k, out


def radial_integrals(ta, tb, la, lb, weight):
    """J0, JG, JH = integral of 2 mu w(r) r^2 [...] dr for the three angular factors (trapezoid rule on
    the solver's own radii, never across a layer boundary)."""
    big_la, big_lb = la * (la + 1), lb * (lb + 1)
    out = [0.0, 0.0, 0.0]
    prev = None
    for (i, r, mu, a1, a2, a3, a4, t), (j, r2, _mu, b1, b2, b3, b4, u) in zip(ta, tb):
        if i != j or r != r2:
            raise ValueError("the two solutions are not on the same radii")
        f = 2.0 * mu * weight(r) * r * r
        val = (f * (a1 * b1 + 2.0 * a2 * b2 - big_lb * a2 * b3 - big_la * a3 * b2 - t * u / 3.0),
               f * a3 * b3, f * 2.0 * a4 * b4)
        if prev is not None and prev[0] == i:
            h = r - prev[1]
            for q in range(3):
                out[q] += 0.5 * h * (val[q] + prev[2][q])
        prev = (i, r, val)
    return out


def couplings(body, weight, pattern, grid, h_max=love.H_MAX):
    """Layered k2 and k3 and the first-order changes dK[(B, A)] for dmu = mu * weight(r) * pattern, at
    the body's own radius (restate() moves them to the 1738 km reference radius)."""
    ks, terms = {}, {}
    for n in (2, 3):
        ks[n], terms[n] = strain_terms(body, n, h_max)
    rad = {(la, lb): radial_integrals(terms[la], terms[lb], la, lb, weight) for la in (2, 3) for lb in (2, 3)}
    hs = harmonics()
    ang = angular_table(pattern, grid)
    out = {}
    for a in hs:
        for b in hs:
            i0, ig, ih = ang[(a, b)] if (a, b) in ang else ang[(b, a)]
            j = rad[(a[0], b[0])]
            out[(b, a)] = -4.0 * math.pi * G / ((2 * b[0] + 1) * body.radius) * (j[0] * i0 + j[1] * ig + j[2] * ih)
    return ks, out


# --- Earth's tide during the GRAIL mapping ----------------------------------------------------

def earth_forcing(data_dir=DATA, windows=GRAIL_WINDOWS, step_hours=STEP_HOURS):
    """Coefficients v_h(t) of Earth's tidal potential on (r/R0)^l Y_h in the Moon's principal-axis
    frame (common factor GM_Earth left out; R0 = 1738 km, the reference radius of the measured Love
    numbers), or None without the JPL kernels."""
    sys.path.insert(0, str(ROOT / "tools"))
    try:
        import fetch_maps
        if not fetch_maps.have_kernels(str(data_dir)):
            return None
        paths = fetch_maps.kernel_paths(str(data_dir))
    finally:
        sys.path.pop(0)
    from . import ephem
    eph = ephem.SunInMoonFrame(*paths)
    a_km = REF_RADIUS_M / 1e3
    hs = harmonics()
    series = {h: [] for h in hs}
    for t0, t1 in windows:
        et, et1 = ephem.utc_to_et(t0), ephem.utc_to_et(t1)
        while et < et1:
            phi, theta, psi = eph.pck.euler(et)
            to_pa = ephem._mm(ephem._mm(ephem._rot(psi, 3), ephem._rot(theta, 1)), ephem._rot(phi, 3))
            earth, moon = eph.spk.position(399, 3, et), eph.spk.position(301, 3, et)
            v = ephem._mv(to_pa, [e - m for e, m in zip(earth, moon)])
            d = math.sqrt(sum(c * c for c in v))
            th, ph = math.acos(v[2] / d), math.atan2(v[1], v[0])
            for h in hs:
                l = h[0]
                series[h].append(a_km ** l / d ** (l + 1) * 4.0 * math.pi / (2 * l + 1) * ylm(h, th, ph)[0])
            et += step_hours * 3600.0
    return series


def covariances(series):
    hs = list(series)
    n = len(series[hs[0]])
    dev = {}
    for h in hs:
        mean = sum(series[h]) / n
        dev[h] = [x - mean for x in series[h]]
    return {(a, b): sum(x * y for x, y in zip(dev[a], dev[b])) / n for a in hs for b in hs}


def apparent_k3(k3, dk, cov, scale=1.0):
    """Apparent k3 for each degree-3 harmonic, each order and all together (least squares, every
    coefficient weighted alike) when the coupling dk is multiplied by scale."""
    hs = harmonics()
    per = {}
    for b in hs:
        if b[0] != 3:
            continue
        per[b] = (k3 + scale * sum(dk[(b, a)] * cov[(a, b)] for a in hs) / cov[(b, b)], cov[(b, b)])

    def avg(items):
        return sum(k * w for k, w in items) / sum(w for _k, w in items)
    by_order = {m: avg([v for b, v in per.items() if b[1] == m]) for m in range(4)}
    return {"single": avg(list(per.values())), "by_order": by_order,
            "by_harmonic": {f"{b[0]}{b[1]}{b[2]}": k for b, (k, _w) in per.items()}}


def _real(x):
    return x.real if isinstance(x, complex) else x


def _sig(x, n=6):
    return float(f"{x:.{n}g}")


def _tiny(x):
    """Round-off sized numbers as 0, others to two digits (so Windows and Linux write the same file)."""
    return 0.0 if abs(x) < 1e-12 else float(f"{x:.1e}")


# --- interiors -----------------------------------------------------------------------------------

def _scaled(body, factor):
    """The body with the shear modulus of each solid segment multiplied by factor(segment)."""
    segs = []
    for s in body.segments:
        f = factor(s)
        segs.append(s if f == 1.0 else love.Segment(s.r_in, s.r_out, s.rho_in, s.rho_out, s.k_in, s.k_out,
                                                    s.mu_in * f, s.mu_out * f))
    return love.Body(segs)


def _best_soft_fit():
    """The T15g fit closest to the yearly tide and h2, or None without that evidence."""
    if not sl.EVIDENCE.is_file():
        return None
    ev = sl.load_evidence()
    rows = sl._rows(ev.get("fit_rows") or [])
    if not rows:
        return None
    best = min(rows, key=lambda r: sum(mc._sigma(r[x], m) ** 2 for x, m in
                                       (("k2_yearly", mc.K2_YEARLY), ("Q_yearly", mc.Q_YEARLY), ("h2", mc.H2))))
    return next(f for f in ev["fits"] if (f["model"], f["top_km"], f["mu_gpa"], f["alpha"]) ==
                (best["model"], best["top_km"], best["mu_gpa"], best["alpha"]) and
                f["params"]["branch"] == best["branch"])


def interiors(data_dir=DATA):
    """The layered bases: three elastic interiors, weber2011 with Park et al.'s deep soft layer, and the
    T15g creep fit closest to the yearly tide, at a month."""
    models = mc.base_models(moon_love.read_table(moon_love.table_path(data_dir)))
    out = [{"label": f"{name}, elastic", "body": models[name]["body"], "moho_m": models[name]["moho_m"]}
           for name in ("VPREMOON", "weber2011", "garcia2011")]
    w = models["weber2011"]
    core_top = max(s.r_out for s in w["body"].segments if s.liquid)
    lvz_top = w["body"].radius - PARK_LVZ_DEPTH_KM * 1e3
    cut = sl.soften(w, lvz_top, None)["body"]
    body = _scaled(cut, lambda s: 1.0 - PARK_LVZ_DROP
                   if not s.liquid and core_top <= 0.5 * (s.r_in + s.r_out) <= lvz_top else 1.0)
    out.append({"label": f"weber2011, layer {core_top / 1e3:.0f}-{lvz_top / 1e3:.0f} km from the centre 97% softer "
                         "(Park et al. 2025)", "body": body, "moho_m": w["moho_m"]})
    fit = _best_soft_fit()
    if fit:
        soft = sl.soften(models[fit["model"]], fit["top_km"] * 1e3, None if fit["mu_gpa"] is None else fit["mu_gpa"] * 1e9)
        out.append({"label": f"{fit['model']} with the T15g soft layer (top {fit['top_km']:.1f} km, {fit['mu_gpa']:.0f} GPa, "
                             f"alpha {fit['alpha']:.2f}), crept at a month",
                    "body": mc.crept(soft, fit["params"], creep.MONTH_DAYS), "moho_m": soft["moho_m"]})
    return out


def mantle_weight(body, moho_m, r_lo=None, r_hi=None):
    core_top = max(s.r_out for s in body.segments if s.liquid)
    lo = core_top if r_lo is None else max(core_top, r_lo)
    hi = moho_m if r_hi is None else min(moho_m, r_hi)
    return lambda r: 1.0 if lo <= r <= hi else 0.0


def restate(body, ks, dk):
    """Love numbers at the body's radius a restated to the 1738 km reference radius R0: forcing A and
    response B scale as (a / R0)^(l_A + l_B + 1)."""
    q = body.radius / REF_RADIUS_M
    return ({n: _real(k) * q ** (2 * n + 1) for n, k in ks.items()},
            {(b, a): _real(v) * q ** (a[0] + b[0] + 1) for (b, a), v in dk.items()})


def _mu_at(body, r):
    for s in body.segments:
        if s.r_in <= r <= s.r_out and not s.liquid:
            mu = s.at(r)[2]
            return abs(mu) if isinstance(mu, complex) else mu
    return None


def analyse(base, cov, grid, cap_grid):
    """k3 of one interior and the nearside-farside difference that gives the measured k3."""
    body, moho = base["body"], base["moho_m"]
    w = mantle_weight(body, moho)
    ks, dk = restate(body, *couplings(body, w, y11, grid))
    k3 = ks[3]
    slope = apparent_k3(k3, dk, cov, 0.01)["single"] - k3          # per percent of mu11
    mu11 = (K3_SINGLE[0] - k3) / slope
    band = sorted(((K3_SINGLE[0] + s * K3_SINGLE[1]) - k3) / slope for s in (-1.0, 1.0))
    fit = apparent_k3(k3, dk, cov, 0.01 * mu11)
    chi2 = sum(((fit["by_order"][m] - v) / e) ** 2 for m, (v, e) in K3_BY_ORDER.items())
    _k, dcap = restate(body, *couplings(body, w, nearside_cap, cap_grid))
    cap = (K3_SINGLE[0] - k3) / (apparent_k3(k3, dcap, cov, 1.0)["single"] - k3)
    swing = 2.0 * abs(mu11) * 0.01 * math.sqrt(3.0 / (4.0 * math.pi))      # peak-to-peak fraction
    mu_mid = _mu_at(body, body.radius - TEMPERATURE_DEPTH_KM * 1e3)
    return {"interior": base["label"], "k2": round(ks[2], 6), "k3_layered": round(k3, 6),
            "k3_per_percent_mu11": round(slope, 7), "mu11_for_measured_k3": round(mu11, 3),
            "mu11_one_sigma": [round(band[0], 3), round(band[1], 3)],
            "nearside_farside_swing_pct": round(100.0 * swing, 2),
            "rigidity_at_700_km_gpa": round(mu_mid / 1e9, 1),
            "temperature_difference_k": round(swing * mu_mid / abs(PARK_DMU_DT_PA_K)),
            "k3_by_order_at_fit": {str(m): round(v, 5) for m, v in fit["by_order"].items()},
            "chi2_by_order": round(chi2, 2), "hemisphere_step_pct": round(100.0 * cap, 2),
            "couplings_per_percent": {f"{b[0]}{b[1]}{b[2]}<-{a[0]}{a[1]}{a[2]}": _sig(0.01 * v)
                                      for (b, a), v in sorted(dk.items()) if abs(v) > 1e-9}}


def depth_kernel(base, cov, grid, shell_km=DEPTH_SHELL_KM):
    """Change of the single apparent k3 per percent mu11 placed in one depth shell at a time."""
    body, moho = base["body"], base["moho_m"]
    core_top = max(s.r_out for s in body.segments if s.liquid)
    out = []
    top = moho
    while top > core_top + 1.0:
        lo = max(core_top, top - shell_km * 1e3)
        ks, dk = restate(body, *couplings(body, mantle_weight(body, moho, lo, top), y11, grid))
        d = apparent_k3(ks[3], dk, cov, 0.01)["single"] - ks[3]
        out.append({"depth_km": [round((body.radius - top) / 1e3, 1), round((body.radius - lo) / 1e3, 1)],
                    "dk3_per_percent": _sig(d, 4), "per_100_km": _sig(d * 100e3 / (top - lo), 4)})
        top = lo
    return out


def numeric_checks(base, grid):
    """The perturbation formula against the layered solver: uniform dmu in the mantle (central
    difference), the symmetry of dK and the parity rule."""
    body, moho = base["body"], base["moho_m"]
    w = mantle_weight(body, moho)
    _ks, dk = couplings(body, w, uniform, grid)
    eps = 1e-5
    inside = lambda s: not s.liquid and w(0.5 * (s.r_in + s.r_out))
    up = _scaled(body, lambda s: 1.0 + eps if inside(s) else 1.0)
    dn = _scaled(body, lambda s: 1.0 - eps if inside(s) else 1.0)
    diag = []
    for h in ((2, 0, "c"), (2, 2, "s"), (3, 1, "c"), (3, 3, "c")):
        fd = (love.love_numbers(up, h[0])["k"] - love.love_numbers(dn, h[0])["k"]) / (2.0 * eps)
        diag.append(abs(dk[(h, h)] / fd - 1.0))
    big = max(abs(v) for v in dk.values())
    off = max(abs(v) for (b, a), v in dk.items() if b != a) / big
    _ks, dy = couplings(body, w, y11, grid)
    top = max(abs(v) for v in dy.values())
    sym = max(abs((2 * b[0] + 1) * dy[(b, a)] - (2 * a[0] + 1) * dy[(a, b)]) for (b, a) in dy) / top
    parity = max(abs(v) for (b, a), v in dy.items() if b[0] == a[0]) / top
    return {"uniform_vs_solver_max_rel": _tiny(max(diag)), "uniform_off_diagonal_rel": _tiny(off),
            "symmetry_rel": _tiny(sym), "same_degree_coupling_rel": _tiny(parity)}


def angular_checks(grid):
    hs = harmonics((1, 2, 3))
    orth = ident = 0.0
    for a in hs:
        for b in hs:
            i0, ig, ih = angular_integrals(a, b, uniform, grid)
            want = 1.0 if a == b else 0.0
            ll = a[0] * (a[0] + 1)
            orth = max(orth, abs(i0 - want))
            ident = max(ident, abs(ih - want * ll) / max(ll, 1), abs(ig - want * ll * (ll - 1)) / max(ll * (ll - 1), 1))
    return {"orthonormality": _tiny(orth), "gradient_identities_rel": _tiny(ident)}


def compute(data_dir=DATA):
    """Everything, or None without the VPREMOON table or the JPL kernels."""
    if not moon_love.have_table(data_dir):
        return None
    series = earth_forcing(data_dir)
    if series is None:
        return None
    cov = covariances(series)
    grid, cap_grid = sphere_grid(*GRID), sphere_grid(*CAP_GRID)
    bases = interiors(data_dir)
    rms = {f"{b[0]}{b[1]}{b[2]}": _sig(math.sqrt(cov[(b, b)]), 4) for b in harmonics()}
    v2 = math.sqrt(sum(cov[(b, b)] for b in harmonics((2,))))
    v3 = math.sqrt(sum(cov[(b, b)] for b in harmonics((3,))))
    return {"samples": len(series[(2, 0, "c")]), "forcing_rms_by_harmonic": rms,
            "degree3_to_degree2_forcing": _sig(v3 / v2, 4),
            "interiors": [analyse(b, cov, grid, cap_grid) for b in bases],
            "depth_kernel": depth_kernel(bases[0], cov, grid),
            "numeric_checks": numeric_checks(bases[0], grid), "angular_checks": angular_checks(grid)}


# --- evidence, findings, checks -------------------------------------------------------------------

def build_evidence(data_dir=DATA):
    res = compute(data_dir)
    if res is None:
        raise FileNotFoundError("needs data/nasa/seis/vpremoon.dat and the JPL kernels in data/nasa/eph "
                                "(run tools/fetch_maps.py)")
    ev = dict(res, task="T15f", made=datetime.date.today().isoformat())
    EVIDENCE.parent.mkdir(exist_ok=True)
    EVIDENCE.write_text(json.dumps(ev, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    return ev


def load_evidence(path=None):
    with open(path or EVIDENCE, encoding="utf-8") as fh:
        return json.load(fh)


def peak_depth(kernel):
    row = max(kernel, key=lambda r: abs(r["per_100_km"]))
    return 0.5 * (row["depth_km"][0] + row["depth_km"][1])


def _span(vals, fmt):
    lo, hi = f"{min(vals):{fmt}}", f"{max(vals):{fmt}}"
    return lo if lo == hi else f"{lo} to {hi}"


def _diff(a, b):
    """Largest relative difference between two nested results (numbers only)."""
    if isinstance(a, dict):
        return max([_diff(a[k], b.get(k)) for k in a] or [0.0]) if isinstance(b, dict) and set(a) == set(b) else math.inf
    if isinstance(a, list):
        return max([_diff(x, y) for x, y in zip(a, b)] or [0.0]) if isinstance(b, list) and len(a) == len(b) else math.inf
    if isinstance(a, (int, float)) and isinstance(b, (int, float)):
        return 0.0 if a == b else abs(a - b) / max(abs(a), abs(b))
    return 0.0 if a == b else math.inf


def findings(res):
    rows = res["interiors"]
    mu = [r["mu11_for_measured_k3"] for r in rows]
    out = [f"Layered interiors give k3 {_span([r['k3_layered'] for r in rows], '.5f')} at a month (Park et al.'s "
           f"layered model {K3_LAYERED_PARK}); GRAIL measured {K3_SINGLE[0]} +/- {K3_SINGLE[1]}."]
    out.append(f"A nearside-farside rigidity pattern (Y11 over the whole mantle) raises the apparent k3 by "
               f"{_span([abs(r['k3_per_percent_mu11']) for r in rows], '.5f')} per percent of mu11 when the near side is "
               f"softer. The measured k3 needs mu11 = {_span(mu, '.2f')} (1 sigma: "
               f"{min(r['mu11_one_sigma'][0] for r in rows):.2f} to {max(r['mu11_one_sigma'][1] for r in rows):.2f}): a near side "
               f"{_span([r['nearside_farside_swing_pct'] for r in rows], '.2f')}% softer than the far side, peak to peak. "
               f"Park et al. (2025) find a warmer near side with |mu11| = {PARK_MU11[0]} +/- {PARK_MU11[1]} (3 sigma), so "
               "the size needed here is at the low end of theirs.")
    out.append(f"The same k3 from a uniform step between the hemispheres needs a near side "
               f"{_span([abs(r['hemisphere_step_pct']) for r in rows], '.2f')}% softer.")
    out.append(f"With olivine's {abs(PARK_DMU_DT_PA_K) / 1e9:.4f} GPa/K and the rigidity at {TEMPERATURE_DEPTH_KM:.0f} km depth "
               f"({_span([r['rigidity_at_700_km_gpa'] for r in rows], '.0f')} GPa), that is a near side "
               f"{_span([r['temperature_difference_k'] for r in rows], '.0f')} K warmer, peak to peak "
               f"(Park et al.: {PARK_TEMPERATURE_K[0]:.0f}-{PARK_TEMPERATURE_K[1]:.0f} K).")
    chi = [r["chi2_by_order"] for r in rows]
    by = rows[0]["k3_by_order_at_fit"]
    out.append(f"At that difference the k3 GRAIL would find for each order is {', '.join(f'{by[str(m)]:.4f}' for m in range(4))} "
               f"(orders 0-3, {rows[0]['interior']}); measured {', '.join(f'{v:.4f}' for v, _e in K3_BY_ORDER.values())}. "
               f"Chi-square {_span(chi, '.1f')} for 4 values.")
    out.append(f"Depth: the mantle at {peak_depth(res['depth_kernel']):.0f} km depth matters most per km "
               f"(Park et al.: about {PARK_PEAK_DEPTH_KM:.0f} km); the top 100 km and the deepest mantle matter least.")
    out.append(f"Earth's time-varying degree-3 tide over the GRAIL mapping is 1/{1.0 / res['degree3_to_degree2_forcing']:.0f} "
               f"of the degree-2 tide (Park et al. quote 1/{1.0 / PARK_FORCING_RATIO[1]:.0f}-1/{1.0 / PARK_FORCING_RATIO[0]:.0f}); "
               "that is why a coupling of a few 1e-5 moves k3 by 0.007.")
    out.append("The pattern does not change k2 at first order (a degree-1 pattern couples degree 2 only to degree 3), so "
               "the T15d and T15g fits to k2, Q and h2 stand.")
    return out


def checks(res, ev=None, live=False):
    out = []

    def add(name, value, expected, ok, note=""):
        out.append({"check": name, "value": value, "expected": expected, "ok": bool(ok), "note": note})

    def small(x):
        return "below 1e-12" if x == 0.0 else f"{x:.1e}"
    nc, ac = res["numeric_checks"], res["angular_checks"]
    add("Perturbation formula vs the layered solver: uniform change of mantle rigidity",
        f"{small(nc['uniform_vs_solver_max_rel'])} relative", "below 1e-3", nc["uniform_vs_solver_max_rel"] < 1e-3,
        f"dk/dmu of k2 and k3 (four harmonics) against a central difference of the solver, {res['interiors'][0]['interior']}")
    add("A uniform change couples no harmonic to another", small(nc["uniform_off_diagonal_rel"]), "below 1e-12",
        nc["uniform_off_diagonal_rel"] < 1e-12)
    add("Reciprocity: (2 l_B + 1) dK_BA = (2 l_A + 1) dK_AB", small(nc["symmetry_rel"]), "below 1e-12", nc["symmetry_rel"] < 1e-12)
    add("The nearside-farside pattern couples degree 2 only to degree 3", small(nc["same_degree_coupling_rel"]),
        "below 1e-12", nc["same_degree_coupling_rel"] < 1e-12, "so k2 and the layered part of k3 do not change")
    add("Angular quadrature: orthonormal harmonics and the gradient identities",
        f"{small(ac['orthonormality'])}, {small(ac['gradient_identities_rel'])}", "below 1e-10",
        ac["orthonormality"] < 1e-10 and ac["gradient_identities_rel"] < 1e-10)
    rows = res["interiors"]
    mu = [abs(r["mu11_for_measured_k3"]) for r in rows]
    lo, hi = PARK_MU11[0] - PARK_MU11[1], PARK_MU11[0] + PARK_MU11[1]
    add("Size of the needed nearside-farside difference vs Park et al. (2025)", f"|mu11| {_span(mu, '.2f')}",
        f"{lo:.2f}-{hi:.2f} (their 3 sigma)", all(lo <= m <= hi for m in mu))
    add("The measured k3 needs a softer (warmer) near side, as Park et al. find",
        f"mu11 {_span([r['mu11_for_measured_k3'] for r in rows], '.2f')}", "negative (softer near side)",
        all(r["mu11_for_measured_k3"] < 0 for r in rows))
    pk = peak_depth(res["depth_kernel"])
    add("Depth of greatest sensitivity vs Park et al.", f"{pk:.0f} km", f"{PARK_PEAK_DEPTH_KM:.0f} +/- 100 km",
        abs(pk - PARK_PEAK_DEPTH_KM) <= 100.0)
    chi = [r["chi2_by_order"] for r in rows]
    add("k3 of each order at the fitted difference vs GRAIL's per-order values", f"chi-square {_span(chi, '.1f')}",
        "below 9.5 (4 values, 95%)", all(c < 9.5 for c in chi), "Park et al. (2025) case 2")
    if ev is not None and live:
        keep = [k for k in ev if k not in ("task", "made")]
        d = max(_diff(ev[k], res.get(k)) for k in keep)
        add("This run reproduces the stored evidence", "identical at the stored precision" if d == 0 else f"{d:.1e} relative",
            "below 1e-6", d < 1e-6)
    return out


def report(data_dir=DATA, live=True):
    ev = load_evidence() if EVIDENCE.is_file() else None
    res = compute(data_dir) if live else None
    if res is None:
        if ev is None:
            raise FileNotFoundError("no evidence/moon_lateral.json and no data to compute it")
        res = ev
    return {
        "task": "T15f",
        "computed": "live from data/nasa (VPREMOON table, JPL kernels)" if res is not ev else f"stored evidence ({ev['made']})",
        "measured": {"k3": list(K3_SINGLE), "k3_by_order": {str(m): list(v) for m, v in K3_BY_ORDER.items()},
                     "source": "S-PARK-2025 (GL1800F, 15 x formal sigma), 1738 km reference radius",
                     "park_mu11_pct": list(PARK_MU11), "park_layered_k3": K3_LAYERED_PARK,
                     "park_peak_depth_km": PARK_PEAK_DEPTH_KM, "park_temperature_k": list(PARK_TEMPERATURE_K)},
        "setup": {"pattern": "dmu/mu = 0.01 * mu11 * Y11 (orthonormal, no Condon-Shortley phase) from the Moho to the core",
                  "forcing": "Earth's tide in the principal-axis frame (DE421 and its lunar orientation), every "
                             f"{STEP_HOURS:g} h over 2012-03-01 to 05-30 and 08-30 to 12-15, time-varying part",
                  "samples": res["samples"], "grid": list(GRID), "cap_grid": list(CAP_GRID),
                  "forcing_rms_by_harmonic": res["forcing_rms_by_harmonic"],
                  "degree3_to_degree2_forcing": res["degree3_to_degree2_forcing"]},
        "interiors": res["interiors"],
        "depth_kernel": res["depth_kernel"],
        "findings": findings(res),
        "checks": checks(res, ev, live=res is not ev),
        "evidence": {"file": "evidence/moon_lateral.json", "made": ev["made"] if ev else None},
        "limits": [
            "First order in the rigidity change (2-3% changes; the next order is about 100 times smaller).",
            "One pattern (Y11 or a hemispheric step) with the same fraction at every depth of the mantle; the crust and "
            "the core are unchanged. Real structure has other harmonics and depth dependence.",
            "GRAIL's k3 comes from orbit fits; here every degree-3 coefficient and every hour is weighted alike. The "
            "Sun's tide is left out, as Park et al. do for k3.",
            "Per percent of mu11 these interiors move k3 about 1.6 times more than Park et al.'s model (1.7% needed "
            "against their 2.74%); the reason (their weighting, normalisation or interior) is not traced.",
            "The temperature uses one olivine derivative and the rigidity at 700 km depth only.",
        ],
    }


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--data", default=str(DATA))
    ap.add_argument("--evidence", action="store_true", help="recompute and store evidence/moon_lateral.json")
    ap.add_argument("--out", default=str(ROOT / "outputs" / "moon_lateral.json"))
    a = ap.parse_args(argv)
    if a.evidence:
        build_evidence(a.data)
        print("evidence written")
    out = report(a.data)
    Path(a.out).parent.mkdir(exist_ok=True)
    Path(a.out).write_text(json.dumps(out, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    for line in out["findings"]:
        print("-", line)
    for ch in out["checks"]:
        print(f"[{'ok' if ch['ok'] else 'CHECK'}] {ch['check']}: {ch['value']}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
