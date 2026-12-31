"""Published formulas and measurements for the universe between z = 2 and today.

  counts of halos      Watson et al. 2013 (arXiv:1212.0095, all epochs) for groups of friends,
                       Tinker et al. 2008 (arXiv:0803.2706) for spheres of 200 times the mean density
  growth of halos      Fakhouri, Ma & Boylan-Kolchin 2010 (arXiv:1001.2304, equation 2, the mean rate) and
                       Correa et al. 2015 (arXiv:1409.5228, equations 19 to 23)
  all waves            HMCode2020 (Mead et al. 2021, arXiv:2009.01858) as CAMB has it
  growth of structure  f sigma_8 from the motions of galaxies: 6dFGS (Beutler et al. 2012,
                       arXiv:1204.4725), SDSS (Alam et al. 2021, arXiv:2007.08991, table 3) and
                       DESI (2024, arXiv:2411.12021, table 9 times table 13)
  clusters             seen in X-rays by REFLEX II (Boehringer, Chon & Fukugita 2017, arXiv:1708.02449,
                       equation 1 and table 1) and eROSITA (Ghirardini et al. 2024, arXiv:2402.08458)
  groups and clusters  from the motions of their galaxies in GAMA and SDSS (Driver et al. 2022,
                       arXiv:2203.08540, tables 2 and 3). Their masses are the least certain ones: the
                       new GAMA count of Lambert et al. 2026 (arXiv:2611.40539) makes "no claims
                       regarding the actual number density"

Masses are in suns and lengths in Mpc, without factors of h.
"""
import math

import numpy as np

RHO = 2.77536627e11                          # critical density for H0 = 100 km/s/Mpc [suns / Mpc^3]
WARREN = 0.6                                 # exponent of the correction for groups of few particles

# (z, value, error down, error up)
SPEEDS = {
    "6dFGS": ((0.067, 0.423, 0.055, 0.055),),
    "SDSS": ((0.15, 0.53, 0.16, 0.16), (0.38, 0.500, 0.047, 0.047), (0.51, 0.455, 0.039, 0.039),
             (0.70, 0.448, 0.043, 0.043), (0.85, 0.315, 0.095, 0.095), (1.48, 0.462, 0.045, 0.045)),
    "DESI": tuple((z, round(r * v, 4), round(r * lo, 4), round(r * hi, 4)) for z, r, v, lo, hi in (
        (0.295, 0.4723, 0.84, 0.19, 0.19), (0.510, 0.4733, 1.16, 0.13, 0.13), (0.706, 0.4608, 1.04, 0.092, 0.11),
        (0.919, 0.4398, 0.997, 0.084, 0.10), (1.317, 0.3944, 0.945, 0.077, 0.097), (1.491, 0.3750, 1.16, 0.12, 0.12)))}

# (log10 of the mass within 200 times the critical density, log10 of the number per Mpc^3 and
# factor of ten in mass, relative error), corrected by the authors for the scatter of the masses
GROUPS = {
    "GAMA": ((15.4, -6.389, .94), (15.2, -6.485, .60), (15.0, -5.599, .32), (14.8, -5.261, .26), (14.6, -5.035, .24),
             (14.4, -4.735, .21), (14.2, -4.195, .19), (14.0, -3.859, .24), (13.8, -3.659, .26), (13.6, -3.523, .28),
             (13.4, -3.611, .33), (13.2, -3.277, .36), (13.0, -3.484, .38), (12.8, -3.222, .45)),
    "SDSS": ((15.05, -5.989, .64), (14.95, -6.094, .58), (14.85, -5.676, .41), (14.75, -5.672, .36),
             (14.65, -5.282, .31), (14.55, -5.535, .29), (14.45, -4.952, .22), (14.35, -4.970, .21),
             (14.25, -4.768, .20), (14.15, -4.471, .18), (14.05, -4.210, .18), (13.95, -4.173, .17),
             (13.85, -3.798, .16), (13.75, -3.663, .17), (13.65, -3.597, .17), (13.55, -3.532, .17),
             (13.45, -3.428, .16), (13.35, -3.327, .18), (13.25, -3.270, .18), (13.15, -3.103, .20),
             (13.05, -3.398, .21), (12.95, -3.041, .22))}
Z_GROUPS = 0.1

# Clusters at z = 0 heavier than M within 200 times the critical density, per (Mpc / h70)^3:
# number * (M / 2)^-slope * exp(-M^bend / scale) with M in 1e14 suns / h70. The abstract gives
# errors below 10% between 3e12 and 5e14
REFLEX = dict(number=1.237e-5, slope=0.907, scale=0.961, bend=0.625, error=0.10)
# the share of all matter in them (section 5.2): lightest mass in suns / h70, share, error
REFLEX_SHARE = ((1e13, 0.14, 0.01), (1e14, 0.044, 0.004))
# What the 5,259 clusters of eROSITA say of all matter (abstract). error is that of sigma8
EROSITA = dict(omega_m=0.29, sigma8=0.88, error=0.02)
CUTS = (1e13, 3e13, 1e14, 3e14)              # masses that clusters are counted above [suns / h70]


def sigma(mass, k, power, density):
    """Spread of the density in spheres that hold `mass` on average."""
    y = np.multiply.outer((3.0 * np.asarray(mass) / (4.0 * math.pi * density)) ** (1.0 / 3.0), k)
    w = np.where(y < 1e-3, 1.0, 3.0 * (np.sin(y) - y * np.cos(y)) / np.maximum(y, 1e-3) ** 3)
    return np.sqrt(np.trapezoid(k ** 3 * power * w * w / (2.0 * math.pi ** 2), np.log(k), axis=-1))


def watson(s):
    """Share of the matter per ln(1/sigma) in groups of friends."""
    return 0.282 * ((1.406 / s) ** 2.163 + 1.0) * np.exp(-1.210 / s ** 2)


def tinker(s, z):
    """The same in spheres of 200 times the mean density."""
    alpha = 10.0 ** -((0.75 / math.log10(200.0 / 75.0)) ** 1.2)
    A, a, b = 0.186 * (1 + z) ** -0.14, 1.47 * (1 + z) ** -0.06, 2.57 * (1 + z) ** -alpha
    return A * ((s / b) ** -a + 1.0) * np.exp(-1.19 / s ** 2)


def number(edges, spread, density, share, fine=8):
    """Halos per Mpc^3 between the masses `edges`, from the spread of the density in spheres that
    hold a mass and the share of the matter share(sigma)."""
    x = np.concatenate([np.linspace(lo, hi, fine + 1) for lo, hi in zip(np.log(edges), np.log(edges[1:]))]).reshape(-1, fine + 1)
    m = np.exp(x)
    h = 0.02
    s, up, down = (spread(m * f) for f in (1.0, math.exp(h), math.exp(-h)))
    n = density / m * share(s) * np.log(down / up) / (2.0 * h)               # per ln M
    return np.trapezoid(n, x, axis=1)


def concentration(mass_critical, h):
    """Radius of 200 times the critical density over the core radius (Dutton & Maccio 2014, z = 0)."""
    return 10.0 ** (0.905 - 0.101 * np.log10(mass_critical * h / 1e12))


def to_critical(mass_mean, omega, h, steps=60):
    """Mass within 200 times the critical density of a halo with a profile of Navarro, Frenk
    and White whose mass within 200 times the mean density is given. omega is the share of matter."""
    inner = lambda c: np.log1p(c) - c / (1.0 + c)
    low, high = 0.3 * mass_mean, np.array(mass_mean, dtype=float)
    for _ in range(steps):
        m = np.sqrt(low * high)
        c = concentration(m, h)
        # radius with 200 times the mean density around a halo of mass m
        a, b = c, 6.0 * c
        for _ in range(steps):
            r = np.sqrt(a * b)
            dense = inner(r) / r ** 3 > omega * inner(c) / c ** 3
            a, b = np.where(dense, r, a), np.where(dense, b, r)
        big = m * inner(r) / inner(c) > mass_mean
        low, high = np.where(big, low, m), np.where(big, m, high)
    return m


def above(cuts, spread, density, omega, h, share=watson):
    """Halos per Mpc^3 heavier than each of `cuts` [suns] within 200 times the critical density."""
    grid = np.geomspace(6e12, 2e16, 701)
    n = number(grid, spread, density, share)
    return np.interp(np.log(cuts), np.log(to_critical(grid, omega, h)), np.append(np.cumsum(n[::-1])[::-1], 0.0))


def reflex(cuts, h):
    """The same as REFLEX II finds it."""
    m, q = np.asarray(cuts) * h / 0.7 / 1e14, REFLEX
    return q["number"] * (m / 2.0) ** -q["slope"] * np.exp(-m ** q["bend"] / q["scale"]) * (h / 0.7) ** 3


def counted(data, cut):
    """The same from numbers in bins of mass, and the error."""
    step, x = abs(data[0][0] - data[1][0]), math.log10(cut)
    part = [step * min(1.0, max(0.0, (m + 0.5 * step - x) / step)) * 10.0 ** v for m, v, _ in data]
    return sum(part), math.sqrt(sum((p * e) ** 2 for p, (_, _, e) in zip(part, data)))


def implied(cuts, omega_m, sigma8):
    """The same for average waves of matter with other parameters, from CAMB and the formula."""
    import camb
    from immortalis.parameters import get_parameters
    p = get_parameters()
    h = p.H0 / 100.0
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=p.H0, ombh2=p.omega_b, omch2=omega_m * h * h - p.omega_b, mnu=0.0, nnu=p.N_eff, TCMB=p.T_cmb_K, tau=p.tau_reio)
    pars.InitPower.set_params(As=math.exp(p.ln10As) / 1e10, ns=p.n_s, pivot_scalar=0.05)
    pars.WantCls = False
    pars.set_matter_power(redshifts=[0.0], kmax=30.0, k_per_logint=30)
    k, _, power = camb.get_results(pars).get_linear_matter_power_spectrum(hubble_units=False, k_hunit=False, nonlinear=False)
    density = RHO * h * h * omega_m
    now = sigma(4.0 / 3.0 * math.pi * (8.0 / h) ** 3 * density, k, power[0], density)
    return above(cuts, lambda m: sigma8 / now * sigma(m, k, power[0], density), density, omega_m, h)


def growth_of_halos(mass, z, bg):
    """Mass at the redshifts z, rising from 0, of a halo that has `mass` at z = 0, from the mean rate
    of growth. Its sum over time comes close to the middle one of many halos, while the sum
    of the middle rates does not (section 4 of the paper)."""
    first, bend = 46.1, 1.11
    om, ol = bg.Omega_m0, 1.0 - bg.Omega_m0
    year, m, out = 9.77792e11 / bg.params.H0, float(mass), [float(mass)]       # 1 / H0 in years

    def rate(m, z):                                                           # d ln M / d z
        e = math.sqrt(om * (1 + z) ** 3 + ol)
        return -first * (m / 1e12) ** 1.1 * (1 + bend * z) * e / m * year / ((1 + z) * e)
    for left, right in zip(z, z[1:]):
        n = max(1, math.ceil((right - left) / 0.02))
        d = (right - left) / n
        for i in range(n):
            y = left + i * d
            half = m * math.exp(0.5 * d * rate(m, y))
            m *= math.exp(d * rate(half, y + 0.5 * d))
        out.append(m)
    return np.array(out)


def history_of_halos(mass, z, spread, slope):
    """The same from the spread of the density of the matter at hand. spread: of a mass, today.
    slope: d ln D / dz of small waves today."""
    x = math.log10(mass)
    q = 4.137 * (-0.0064 * x * x + 0.0237 * x + 1.8837) ** -0.9476
    f = float(spread(mass / q) ** 2 - spread(mass) ** 2) ** -0.5
    z = np.asarray(z, dtype=float)
    return mass * (1.0 + z) ** ((1.686 * math.sqrt(2.0 / math.pi) * slope + 1.0) * f) * np.exp(-f * z)


def boost(z, k):
    """Power of all waves over that of small waves, for matter without neutrinos: shape (z, k)."""
    import camb
    from immortalis.parameters import get_parameters
    p = get_parameters()
    pars = camb.CAMBparams()
    pars.set_cosmology(H0=p.H0, ombh2=p.omega_b, omch2=p.omega_cdm, omk=p.Omega_k, mnu=p.sum_m_nu_eV, nnu=p.N_eff,
                       TCMB=p.T_cmb_K, tau=p.tau_reio, num_massive_neutrinos=p.n_massive, neutrino_hierarchy="degenerate")
    pars.InitPower.set_params(As=math.exp(p.ln10As) / 1e10, ns=p.n_s, pivot_scalar=0.05)
    pars.WantCls = False
    pars.set_matter_power(redshifts=sorted(z, reverse=True), kmax=30.0, k_per_logint=30, nonlinear=True)
    pars.NonLinearModel.set_params(halofit_version="mead2020")
    data = camb.get_results(pars)
    names = dict(hubble_units=False, k_hunit=False, var1="delta_nonu", var2="delta_nonu")
    linear = data.get_linear_matter_power_spectrum(nonlinear=False, **names)
    bent = data.get_linear_matter_power_spectrum(nonlinear=True, **names)
    ratio = np.log(bent[2] / linear[2])
    return np.array([np.exp(np.interp(np.log(k), np.log(linear[0]), ratio[int(np.argmin(np.abs(np.array(linear[1]) - v)))]))
                     for v in z])
