"""
The ultraviolet background that galaxies and quasars fill space with, and
the photoionization and photoheating rates it gives the intergalactic gas.

ionizing_sources.py counts the ionizing photons of the measured galaxies
and quasars and follows the ionized volume they make. igm.py heats one
parcel of gas with photoionization rates taken from a published model
(Puchwein et al. 2019). This module computes those rates from the sources
instead, by following the radiation through a universe that contains
intergalactic absorbers and, before reionization ends, neutral gas.

RADIATIVE TRANSFER
------------------
The space- and angle-averaged intensity J_nu obeys (Haardt & Madau 1996;
Puchwein, Haardt, Haehnelt & Madau 2019, MNRAS 485, 47,
doi:10.1093/mnras/stz222, arXiv:1801.04931, Eqs. 1-2)

    (d/dt - nu H d/dnu) J_nu + 3 H J_nu = -c kappa_nu J_nu + c eps_nu / 4 pi.

With I = J / (1 + z)^3 and x = ln(1 + z) this becomes, along the path of a
photon whose frequency falls as 1 / (1 + z),

    dI / d(-x) = -a I + S,    a = (1 + z) dtau/dz,    S = c eps_c / (4 pi H),

where eps_c is the emissivity per comoving volume. Frequencies are put on
a grid uniform in ln(nu) with the same step as the grid in x, so a photon
moves down exactly one frequency node per redshift step. Over each step
the incoming intensity is attenuated by the trapezoidal integral of a, and
the emission is integrated exactly for an emissivity linear across the
step and an absorption coefficient frozen at the step's end, so the
solution is right both when a step is transparent (trapezoid rule) and
when it is opaque (I = S / a). The grid is chosen so that the H I and
He II thresholds (13.60 and 54.42 eV) fall on nodes; the default step is
ln(54.42 / 13.60) / 140 = 0.0099.

OPACITY
-------
Puchwein et al. 2019 (P19), Sect. 2.2, Eqs. 7-10: the effective optical depth
per unit redshift is the volume-weighted sum over three kinds of region,

    dtau/dz = Q_HeIII  [absorbers with H I, He I and He II]
            + (Q_HII - Q_HeIII) [n_He sigma_HeII dl/dz + absorbers with H I only]
            + (1 - Q_HII) [n_H sigma_HI + n_He sigma_HeI] dl/dz,

with Q_HII and Q_HeIII the ionized volume fractions (ionizing_sources.py
or any history passed in) and, for Poisson-distributed absorbers,

    dtau/dz|absorbers = int dN_HI f(N_HI, z) (1 - exp(-tau_c)),
    tau_c = N_HI sigma_HI + N_HeI sigma_HeI + N_HeII sigma_HeII.

f(N_HI, z) = A N_HI^-beta (1 + z)^gamma in pieces: P19 Table 1 (default)
or Haardt & Madau 2012, ApJ 746, 125, doi:10.1088/0004-637X/746/2/125
(arXiv:1105.2039), Sect. 3 and Table 1 (HM12). In the Lyman-limit range
(10^18-10^19.5 cm^-2 in P19, 10^17.5-10^19 in HM12) both use a power law
that joins its neighbours, so its slope changes with redshift (HM12,
Sect. 3). The He II and He I columns of each absorber follow HM12, Sect. 4:
the Fardal, Giroux & Shull (1998) equation

    (n_He / 4 n_H) tau_912 R_HI / (1 + A tau_912)
        = tau_228 + tau_228 R_HeII / (1 + B tau_228),

with A = 0.02, B = 0.25, R_i = (Gamma_i^thin + Gamma_i^abs) / (2 n_e
alpha_i), the electron density of a Jeans-length absorber n_e = 3.0e-3
cm^-3 (N_HI / 10^17.2)^(2/3) (Gamma_HI / 10^-12 s^-1)^(2/3), the gas
temperature T = 2e4 K (J_912 / 10^-22 cgs)^0.1, and zeta = N_HeI / N_HI =
eta / R_HeI up to 10^19 cm^-2, then log-linear to n_He / n_H at 10^22.
Because these depend on J_nu, each redshift step is iterated to a
self-consistent solution.

absorber_evolution = (dex, slope) multiplies f(N_HI, z) at every column by
10^dex ((1 + z) / 4.5)^slope, so that its total and its change with
redshift can be fitted to measured paths (validation/rate_shape_check.py).
Two more numbers, (dex, slope, dex_thick, slope_thick), let absorbers that are
opaque at 912 A change separately from thin ones: the factor's logarithm goes
over from the first pair to the second linearly in log N_HI between 10^17 and
10^18 cm^-2, optical depths of 0.6 and 6 (validation/gas_cloud_check.py). A
fifth and sixth number put the two ends of that range elsewhere. Triples
((log N, dex, slope), ...) give any number of such points, so that the shape
of the distribution can be fitted too (validation/small_cloud_check.py).
absorber_late = (z_from, slope) multiplies the result once more, at every
column, by ((1 + z) / (1 + z_from))^slope above z_from, for a number of
absorbers that rises faster near the end of reionization; points
((z, dex), ...) give any other change (validation/early_path_check.py).
path_at_depth_one() gives the distance at which a quasar's light at 912 A
has fallen by e, as stacked quasar spectra measure it, with or without the
neutral islands. continuum_depth() is the optical depth between two
redshifts with the islands counted in.

absorber_response = (z_from, Gamma_ref, xi) lets the absorbers above z_from
answer to the light: their number at every column goes as (Gamma_HI /
Gamma_ref)^-xi, solved together with J at each step. It never falls below the
number without the response nor rises above 100 times it. After the march
absorber_late holds the factors found (validation/photon_count_check.py).

COUNTING THE PHOTONS
--------------------
Q_HII normally comes from outside, from an equation that assigns the ionized
gas a clumping factor. count_photons = True solves it here instead: neutral
gas is ionized by the photons that it absorbs in this model, one for each
hydrogen and helium atom, and by no others. With x = 1 - Q_HII, A_n x the
photons that neutral gas absorbs per second and atom and A_o those that go
into everything else,

    dx/dt = -A_n x = -(A_o + A_n x) x / (x + A_o / A_n),

which each step integrates with the total A_o + A_n x and the ratio A_o / A_n
averaged over the step, two quantities that change slowly even when x drops
fast. Recombinations are not assumed: they are the photons that the absorbers
take. J is then the intensity inside the ionized gas: with sources and
absorbers there and light that does not get far, eps / Q_HII = J (kappa_abs +
kappa_islands / Q_HII), which is the solver's eps = J (Q_HII kappa_abs +
kappa_islands). The last 0.1% (NEUTRAL_END) counts as ionized. photon_budget()
lists where the photons go.

Islands of a fixed radius thin out ever more slowly at the end, since the last
ones catch little light. island_shrink = x_s keeps their number instead once x
falls below x_s, so that all shrink together, R = R_0 (x / x_s)^(1/3), and are
gone in a finite time.

island_history = ((x, r, m, w), ...) takes them from a calculation of the real
shapes (validation/island_box.py): when the neutral share of space is x, the
islands absorb as spheres of radius r island_radius_cmpc and hold the share m
of all atoms. The light that ionizes them then takes m, not x, to zero. The
share w of the ionized gas lies open to the light that crosses space, and
absorbers count there. The rest is in small bubbles, where the light of the
sources reaches neutral gas at once. Between the points ln r, ln m and ln w are
linear in ln x, and w is 1 once no neutral gas is left. Light on its way then
fills the open gas only, so that the march follows w Q_HII J with the opacity
kappa_abs + kappa_islands / (w Q_HII), which is also what light from a quasar
meets.

count_helium = True counts the photons of He II as well, in two bands. Light from
54.42 eV up to helium_split_ev meets He II within a few Mpc, so it stays in the He III
bubbles that quasars have made (V is the share of space outside them). The
absorbers there take it, or it gets to the edge of a bubble and ionizes one ion
per photon there. Harder light crosses the He II and ionizes all of it evenly, down to
a share h of the helium outside:

    dV/dt = -(photons at the edge) / h,    dh/dt = -Gamma_hard h.

helium_paths = ((v, l, g), ...) says how light meets the edge, from a box of quasars
(validation/helium_box.py): when V = v it goes l comoving Mpc on average before
it does. Light is strongest near quasars, where the absorbers hold less He II than
they would in even light, so that it meets g times their opacity. Between the
points ln l and ln g are linear in ln v. The absorbers and the edge share the light as
g kappa_abs to 1 / l, and a step integrates

    (1 + g kappa_abs l) dV = -(photons taken in the bubbles) dt / h,

whose right-hand side changes slowly even at the end. J between the two energies
is the intensity in the bubbles. The last 0.1% counts as done here too.

SOURCES AND RE-EMISSION
-----------------------
The emissivity is a sum of power laws eps_912 (nu / nu_912)^-alpha cut at
an upper energy. from_sources() builds it from IonizingSources: galaxies
with N_gal photons per second between 1 and 4 Ry and a spectral index
alpha_gal (default 2, the nominal value of Becker & Bolton 2013, MNRAS
436, 1023, arXiv:1307.2259, Sect. 6, who discuss 1 to 3), and quasars with
their 912 A emissivity and index (1.70), cut at 1 keV as P19 do in their
Appendix B, or with a second index above a break. On the grid each spectrum
is renormalized so that it emits exactly its photon number.

Absorbers re-emit part of what they absorb as recombination radiation.
HI Lyman-continuum and He II Lyman-continuum recombinations are included
as in HM12, Sect. 5 (Eqs. 31-35): eps_nu = (dz/dl) h nu phi_nu (alpha_1 /
alpha_A) int dN f(N) Gamma_i N_T (1 - exp(-N_i / N_T)), with N_T = 6.5e16
(nu / nu_912)^1.5 and 2.3e17 (nu / nu_228)^1.5 cm^-2, the free-bound
profile phi_nu of Faucher-Giguere et al. 2009, ApJ 703, 1416,
doi:10.1088/0004-637X/703/2/1416 (arXiv:0901.4554), Eq. 10, and the case A
and case B recombination coefficients of Hui & Gnedin 1997, MNRAS 292, 27
(arXiv:astro-ph/9612232), Appendix. He II Balmer-continuum, He II Lyman
alpha, two-photon and He I recombination radiation, and the Lyman-series
sawtooth, are left out (Faucher-Giguere et al. 2009 find each helium
process below 10^-3 of the external H I photoionization rate near an
absorber, against about 10% for H I Lyman continuum).

Photoionization cross sections: Verner, Ferland, Korista & Yakovlev 1996,
ApJ 465, 487 (arXiv:astro-ph/9601009), Eq. 1 and Table 1.

RATES
-----
    Gamma_i = int 4 pi J_nu sigma_i / (h nu) dnu
    H_i     = int 4 pi J_nu sigma_i (h nu - h nu_i) / (h nu) dnu

for H I, He I and He II, per ion. Before reionization ends these are the
"effective" rates of P19: the number of photoionizations divided among all
the ions of a species, not the rate inside an ionized bubble. uvb_table()
returns them in the row format of igm.IntergalacticGas.

VALIDITY
--------
The absorber distribution is an input fitted to observations at z < 6 and
extrapolated above. The opacity before overlap and the uniform background
are averages over a patchy process. The source spectra are power laws.
Validation: UV_BACKGROUND.md.

Pure standard library, like cosmology.py.
"""
from __future__ import annotations

import bisect
import math
from typing import Callable, Dict, List, Optional, Sequence, Tuple

from . import constants as K
from .cosmology import Background, _gauss_legendre
from .ionizing_sources import IonizingSources, SourceReionization, upper_gamma
from .recombination import M_H_MEAN_U, M_HE4_U, _C, _G, _H, _KB, _MPC, _U

__all__ = ["UVBackground", "from_sources", "cross_section", "recombination_coefficient",
           "absorber_distribution", "ABSORBERS", "VERNER1996", "SOLVER_VERSION"]

SOLVER_VERSION = "immortalis.uv_background/1.0.0"

_EV_J = K.value("eV")
_EV_ERG = _EV_J * 1e7
_H_ERG = _H * 1e7                       # erg s
_H_EV = _H / _EV_J                      # eV s
_C_CM = _C * 100.0
_MPC_CM = _MPC * 100.0
_KB_EV = _KB / _EV_J                    # eV / K
_FOUR_PI = 4.0 * math.pi

# Verner et al. 1996, Table 1: E_th [eV], E_0 [eV], sigma_0 [Mb], y_a, P, y_w, y_0, y_1.
VERNER1996 = {
    "HI": (13.60, 0.4298, 5.475e4, 32.88, 2.963, 0.0, 0.0, 0.0),
    "HeI": (24.59, 13.61, 9.492e2, 1.469, 3.188, 2.039, 0.4434, 2.136),
    "HeII": (54.42, 1.720, 1.369e4, 32.88, 2.963, 0.0, 0.0, 0.0),
}
E_HI, E_HEI, E_HEII = (VERNER1996[s][0] for s in ("HI", "HeI", "HeII"))

NEUTRAL_END = 1e-3                      # neutral fraction that counts as none (count_photons)
FIRST_BUBBLES = 1e-4                    # smaller shares of space in He III bubbles leave out the He II of
                                        # absorbers in them (count_helium)
_RESPONSE_MAX = 2.0                     # largest factor of absorber_response, dex


def cross_section(species: str, energy_ev: float) -> float:
    """Photoionization cross section in cm^2 (Verner et al. 1996, Eq. 1)."""
    e_th, e0, s0, ya, p, yw, y0, y1 = VERNER1996[species]
    # A grid node meant to sit on the edge can round to just below it.
    if energy_ev < e_th * (1.0 - 1e-12):
        return 0.0
    x = energy_ev / e0 - y0
    y = math.sqrt(x * x + y1 * y1)
    f = ((x - 1.0) ** 2 + yw * yw) * y ** (0.5 * p - 5.5) * (1.0 + math.sqrt(y / ya)) ** (-p)
    return s0 * 1e-18 * f


# Hui & Gnedin 1997, Appendix: threshold temperatures and recombination fits.
_T_TR = {"HI": 157807.0, "HeI": 285335.0, "HeII": 631515.0}


def recombination_coefficient(kind: str, T: float) -> float:
    """Radiative recombination coefficient in cm^3/s (Hui & Gnedin 1997).

    kind: 'HII_A', 'HII_B' (H II -> H I), 'HeIII_A', 'HeIII_B' (He III ->
    He II), 'HeII_A', 'HeII_B' (He II -> He I, Burgess & Seaton 1960)."""
    if kind in ("HII_A", "HeIII_A"):
        z = 1.0 if kind == "HII_A" else 2.0
        lam = 2.0 * _T_TR["HI" if z == 1.0 else "HeII"] / T
        return z * 1.269e-13 * lam ** 1.503 / (1.0 + (lam / 0.522) ** 0.470) ** 1.923
    if kind in ("HII_B", "HeIII_B"):
        z = 1.0 if kind == "HII_B" else 2.0
        lam = 2.0 * _T_TR["HI" if z == 1.0 else "HeII"] / T
        return z * 2.753e-14 * lam ** 1.500 / (1.0 + (lam / 2.740) ** 0.407) ** 2.242
    lam = 2.0 * _T_TR["HeI"] / T
    if kind == "HeII_A":
        return 3.0e-14 * lam ** 0.654
    if kind == "HeII_B":
        return 1.26e-14 * lam ** 0.750
    raise ValueError(f"unknown recombination {kind!r}")


# Column density distributions f = A N^-beta (1+z)^gamma [per unit z per cm^-2].
# Each piece: (log10 N_lo, log10 N_hi, beta, log10 A, gamma). "lls" is the
# column range filled by a power law joining the pieces on either side.
ABSORBERS = {
    # Puchwein et al. 2019, Table 1; the redshift split is HM12's z_low = 1.56.
    "puchwein2019": dict(
        z_split=(1.56,),
        pieces=(
            ((11.0, 16.0, 1.6, 9.595, 0.16), (16.0, 18.0, 1.95, 15.195, 0.16),
             (19.5, 20.3, 1.05, -0.003, 0.16), (20.3, 21.55, 2.0, 19.282, 0.16)),
            ((11.0, 16.0, 1.6, 8.497, 2.85), (16.0, 18.0, 1.95, 14.097, 2.85),
             (19.5, 20.3, 1.05, -0.456, 1.27), (20.3, 21.6, 2.0, 18.829, 1.27)),
        ),
        lls=(18.0, 19.5)),
    # Haardt & Madau 2012, Sect. 3 and Table 1 (z_low = 1.56, and above z = 5.5
    # the forest steepens to mimic the end of reionization).
    "haardt_madau2012": dict(
        z_split=(1.56, 5.5),
        pieces=(
            ((11.0, 15.0, 1.5, math.log10(1.73e8), 0.16),
             (15.0, 17.5, 2.0, math.log10(5.49e15), 0.16),
             (19.0, 20.3, 1.05, math.log10(1.28), 0.16),
             (20.3, 21.55, 2.0, math.log10(2.47e19), 0.16)),
            ((11.0, 15.0, 1.5, math.log10(1.2e7), 3.0),
             (15.0, 17.5, 2.0, math.log10(3.8e14), 3.0),
             (19.0, 20.3, 1.05, math.log10(0.45), 1.27),
             (20.3, 21.55, 2.0, math.log10(8.7e18), 1.27)),
            ((11.0, 15.0, 1.5, math.log10(29.5), 9.9),
             (15.0, 17.5, 2.0, math.log10(9.35e8), 9.9),
             (19.0, 20.3, 1.05, math.log10(0.45), 1.27),
             (20.3, 21.55, 2.0, math.log10(8.7e18), 1.27)),
        ),
        lls=(17.5, 19.0)),
}

# Redshift at which the `evolution` of absorber_distribution is 10^dex: the
# middle of the DESI measurements it is meant for (z = 3.2-4.6).
EVOLUTION_PIVOT = 3.5
# log10 N_HI between which an `evolution` of four numbers goes over from thin
# to thick absorbers; the optical depth at 912 A is 0.63 and 6.3 there.
THIN_THICK = (17.0, 18.0)

# HM12 Sect. 4 (Fardal et al. 1998 form) and Sect. 5 (recombination emission).
_FARDAL_A, _FARDAL_B = 0.02, 0.25
_NE_17_2, _T_ABS = 3.0e-3, 2e4
_NT_HI, _NT_HEII = 6.5e16, 2.3e17
# optical depths above this are treated as opaque (e^-50 = 2e-22)
_EXP_CUT = 50.0


def _evolution_points(evolution) -> Tuple[Tuple[float, float, float], ...]:
    """absorber_evolution in any of its forms as points (log10 N_HI, dex,
    slope). One point holds at every column density."""
    if len(evolution) and isinstance(evolution[0], (tuple, list)):
        points = tuple(tuple(map(float, p)) for p in evolution)
        if any(len(p) != 3 for p in points):
            raise ValueError("a point of the absorber evolution is (log N, dex, slope)")
        if any(a[0] >= b[0] for a, b in zip(points, points[1:])):
            raise ValueError("the points of the absorber evolution must rise in log N")
        return points
    e = tuple(map(float, evolution))
    if len(e) == 2:
        return ((THIN_THICK[0],) + e,)
    if len(e) not in (4, 6):
        raise ValueError("absorber evolution takes 2, 4 or 6 numbers, or points")
    lo, hi = e[4:] or THIN_THICK
    if not lo < hi:
        raise ValueError("the thin end of the range must lie below the thick end")
    return ((lo,) + e[:2], (hi,) + e[2:4])


def _late_points(late) -> Tuple[Tuple[float, float, float], ...]:
    """absorber_late in either form as (z, dex, slope above it)."""
    if not isinstance(late[0], (tuple, list)):
        z, slope = map(float, late)
        return ((z, 0.0, slope),)
    points = [tuple(map(float, p)) for p in late]
    if any(len(p) != 2 for p in points) or points[0][1] != 0.0:
        raise ValueError("absorber_late is (z_from, slope) or points (z, dex), the first with dex 0")
    if any(a[0] >= b[0] for a, b in zip(points, points[1:])):
        raise ValueError("the points of absorber_late must rise in z")
    slopes = [(b[1] - a[1]) / math.log10((1.0 + b[0]) / (1.0 + a[0]))
              for a, b in zip(points, points[1:])]
    return tuple(p + (s,) for p, s in zip(points, slopes + [0.0]))


class _Absorbers:
    """f(N_HI, z) on fixed Gauss-Legendre nodes in ln N_HI."""

    def __init__(self, spec, scale: float = 1.0, per_decade: int = 6,
                 evolution: Optional[Sequence] = None, late: Optional[Sequence] = None):
        self.spec = spec
        self.scale = float(scale)
        self.late = None if late is None else _late_points(late)
        if late is not None and self.late[0][0] < spec["z_split"][0]:
            raise ValueError("absorber_late must start above the distribution's lowest "
                             "redshift split")
        self.points = None if evolution is None else _evolution_points(evolution)
        bounds = set()
        if self.points is not None and len(self.points) > 1:
            bounds.update(p[0] for p in self.points)
        for regime in spec["pieces"]:
            for p in regime:
                bounds.update((p[0], p[1]))
        bounds.update(spec["lls"])
        edges = sorted(bounds)
        self.log_lo, self.log_hi = edges[0], edges[-1]
        logs, wts = [], []
        for lo, hi in zip(edges, edges[1:]):
            n = max(4, int(math.ceil((hi - lo) * per_decade)))
            xs, ws = _gauss_legendre(n)
            for x, w in zip(xs, ws):
                logs.append(0.5 * (lo + hi) + 0.5 * (hi - lo) * x)
                wts.append(0.5 * (hi - lo) * w * math.log(10.0))   # weight in ln N
        self.log_n = logs
        self.n = [10.0 ** l for l in logs]
        self.w_ln = wts

    def _regime(self, z: float):
        i = bisect.bisect_right(self.spec["z_split"], z)
        return self.spec["pieces"][i]

    def log_factor(self, z: float, log_n: Optional[float] = None) -> float:
        """log10 of the factor on the published distribution. log_n matters
        only where absorbers of different columns evolve separately."""
        out = math.log10(self.scale) if self.scale > 0.0 else -math.inf
        if self.points is not None:
            lo, dex, slope = self.points[0]
            if len(self.points) > 1:
                if log_n is None:
                    raise ValueError("absorbers of different columns have different factors")
                i = 1
                while i < len(self.points) - 1 and log_n > self.points[i][0]:
                    i += 1
                (lo, dex, slope), (hi, dex_hi, slope_hi) = self.points[i - 1:i + 1]
                t = min(1.0, max(0.0, (log_n - lo) / (hi - lo)))
                dex += t * (dex_hi - dex)
                slope += t * (slope_hi - slope)
            low = self.spec["z_split"][0]
            out += dex + slope * math.log10((1.0 + max(z, low)) / (1.0 + EVOLUTION_PIVOT))
        if self.late is not None and z > self.late[0][0]:
            i = bisect.bisect_left(self.late, (z,))
            (z0, dex, slope) = self.late[i - 1]
            out += dex + slope * math.log10((1.0 + z) / (1.0 + z0))
        return out

    def _log_f0(self, log_n: float, z: float, factor: float) -> Optional[float]:
        l1 = math.log10(1.0 + z)
        for lo, hi, beta, log_a, gamma in self._regime(z):
            if lo <= log_n <= hi:
                return log_a - beta * log_n + gamma * l1 + factor
        lo, hi = self.spec["lls"]
        if lo < log_n < hi:
            below = self._log_f0(lo, z, factor)
            above = self._log_f0(hi, z, factor)
            return below + (above - below) * (log_n - lo) / (hi - lo)
        return None

    def log_f(self, log_n: float, z: float) -> Optional[float]:
        """log10 f(N, z), or None outside the distribution."""
        return self._log_f0(log_n, z, self.log_factor(z, log_n))

    def nf_nodes(self, z: float) -> List[float]:
        """w_n N_n f(N_n, z): weights for int dN f(N) g(N) = sum w N f g."""
        if self.scale == 0.0:
            return [0.0] * len(self.n)
        out = []
        for l, n, w in zip(self.log_n, self.n, self.w_ln):
            lf = self.log_f(l, z)
            out.append(0.0 if lf is None else w * n * 10.0 ** lf)
        return out

    def lls_slope(self, z: float) -> float:
        lo, hi = self.spec["lls"]
        return -(self.log_f(hi, z) - self.log_f(lo, z)) / (hi - lo)

    def continuum_depth(self, z_emission: float, z_912: float, steps: int = 24) -> float:
        """Mean Lyman-continuum optical depth between z_emission and z_912 for
        light that reaches 912 A at z_912: the integral over z and N of
        f(N, z) (1 - exp(-N sigma)), with sigma at the energy the light has at
        z (Simpson's rule in z, steps rounded up to an even number)."""
        if not 0.0 <= z_912 <= z_emission:
            raise ValueError("needs 0 <= z_912 <= z_emission")
        if z_912 == z_emission:
            return 0.0
        m = 2 * max(1, int(math.ceil(steps / 2)))
        h = (z_emission - z_912) / m
        total = 0.0
        for i in range(m + 1):
            z = z_912 + i * h
            s = cross_section("HI", E_HI * max(1.0, (1.0 + z) / (1.0 + z_912)))
            w = 1.0 if i in (0, m) else (4.0 if i % 2 else 2.0)
            total += w * sum(-v * math.expm1(-n * s) for v, n in zip(self.nf_nodes(z), self.n))
        return total * h / 3.0

    def redshift_at_depth(self, z_emission: float, depth: float = 1.0, steps: int = 24) -> float:
        """The z_912 for which continuum_depth is `depth` (bisection), or 0 if
        the light gets through."""
        return _redshift_at_depth(self.continuum_depth, z_emission, depth, steps)


def _redshift_at_depth(continuum_depth, z_emission: float, depth: float = 1.0,
                       steps: int = 24) -> float:
    lo, hi = 0.0, z_emission
    if continuum_depth(z_emission, lo, steps) <= depth:
        return 0.0
    for _ in range(40):
        mid = 0.5 * (lo + hi)
        if continuum_depth(z_emission, mid, steps) > depth:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def absorber_distribution(name: str = "puchwein2019", scale: float = 1.0,
                          per_decade: int = 6,
                          evolution: Optional[Sequence] = None,
                          late: Optional[Sequence] = None) -> _Absorbers:
    """The column density distribution ABSORBERS[name] times scale, on
    Gauss-Legendre nodes with at least per_decade nodes per decade.

    evolution = (dex, slope) multiplies it by 10^dex ((1+z)/4.5)^slope above
    the distribution's lowest redshift split (1.56) and by the value at the
    split below it. (dex, slope, dex_thick, slope_thick) gives absorbers above
    10^18 cm^-2 their own pair, with a transition from 10^17; a fifth and
    sixth number replace the two ends of the transition. Any number of points
    ((log N, dex, slope), ...) can be given instead: the pair changes linearly
    in log N between them and stays constant outside. late = (z_from, slope)
    multiplies the result by ((1+z)/(1+z_from))^slope above z_from; points
    ((z, dex), ...) multiply it by 10^dex, linear in log(1+z) between them, 1
    below the first and constant above the last."""
    if name not in ABSORBERS:
        raise ValueError(f"unknown absorbers {name!r}")
    if per_decade < 1:
        raise ValueError("per_decade must be >= 1")
    return _Absorbers(ABSORBERS[name], scale, per_decade, evolution, late)


def _island_opacity(kappa: float, radius_cm: float) -> float:
    """Opacity per unit neutral volume fraction of neutral gas gathered into
    spheres of proper radius R: (3 / 4R) <1 - exp(-kappa l)> over the chord
    lengths l of a sphere, = (3 / 4R) [1 - 2 (1 - (1 + x) e^-x) / x^2] with
    x = 2 R kappa. It tends to kappa for small spheres (a uniform fog) and to
    the geometric 3 / 4R for opaque ones."""
    x = 2.0 * radius_cm * kappa
    if x < 0.01:
        # series: the closed form loses digits to cancellation here
        mean_abs = x * (2.0 / 3.0 - x * (0.25 - x * (1.0 / 15.0 - x / 72.0)))
    else:
        g = -math.expm1(-x) - x * math.exp(-x)          # 1 - (1 + x) e^-x
        mean_abs = 1.0 - 2.0 * g / (x * x)
    return 0.75 / radius_cm * mean_abs


# (eps_912 per comoving Mpc^3, alpha, E_cut [eV]) and, for each break of the
# spectrum, (E_break [eV], alpha above it) after them
Component = Tuple[float, ...]


class UVBackground:
    """The ultraviolet background from z_max to today.

    Parameters
    ----------
    emissivity : callable z -> sequence of (eps_912, alpha, e_cut_ev)
        Power-law components of the comoving emissivity: eps_912 in erg/s/Hz
        per comoving Mpc^3 at 13.6 eV, f_nu proportional to nu^-alpha up to
        e_cut_ev. Two more numbers, e_break_ev and alpha_high, change the
        index to alpha_high above e_break_ev, and any further pairs again.
    filling : callable z -> (Q_HII, Q_HeIII), optional
        Ionized volume fractions. None means fully ionized at all times
        (absorbers only, as in HM12 without its reionization).
    background : Background, optional
    helium_fraction : float
    absorbers : str
        Key of ABSORBERS.
    absorber_scale : float
        Multiplies f(N_HI, z), to test the opacity.
    resolution : int
        Steps between the H I and He II edges; the step in ln(nu) and
        ln(1+z) is ln(E_HeII / E_HI) / resolution.
    z_max : float
        No radiation above this redshift.
    z_min : float
        Stop the march at the first node at or below this redshift (default
        0). The nodes above it do not change; nothing is known below it, and
        uvb_table() needs the full march.
    e_max_ev : float
        Top of the frequency grid; components are cut here too.
    recombination_emission : bool
        Include H I and He II Lyman-continuum re-emission by absorbers.
    island_radius_cmpc : float, optional
        None (default) treats the neutral volume before overlap as a uniform
        fog, as P19 do. A radius gathers it into neutral spheres of that
        comoving radius, which photons can pass between.
    island_shrink : float, optional
        Neutral fraction below which the islands keep their number and shrink.
        None (default) keeps their radius, so that their number falls.
    island_history : ((x, r, m, w), ...), optional
        Radius of the islands in units of island_radius_cmpc, their share of
        the atoms and the open share of the ionized gas, for rising neutral
        shares of space x up to (1, r, 1, w).
    helium_island_radius_cmpc : float, optional
        The same for the volume where hydrogen is ionized and helium still
        He II, before He III overlap. None (default) is the uniform fog.
    absorber_helium : bool
        False leaves helium out of the absorbers (eta = zeta = 0).
    count_photons : bool
        True solves Q_HII from the photons that neutral gas absorbs. filling
        is still needed for Q_HeIII; its Q_HII is not used.
    absorber_response : (z_from, Gamma_ref in 1/s, xi), optional
        Absorbers above z_from whose number goes as (Gamma_HI / Gamma_ref)^-xi.
    count_helium : bool
        True solves Q_HeIII too, from the photons that He II absorbs. It needs
        count_photons and helium_paths, and no filling.
    helium_paths : ((v, l, g), ...), optional
        For rising shares v of space outside the He III bubbles, up to 1: the comoving Mpc
        that light goes before it meets He II, and the share of the absorbers'
        opacity that it meets.
    helium_split_ev : float
        Photons above this energy ionize the He II outside the bubbles evenly.
    """

    def __init__(self, emissivity: Callable[[float], Sequence[Component]],
                 filling: Optional[Callable[[float], Tuple[float, float]]] = None,
                 background: Optional[Background] = None, *,
                 helium_fraction: float = 0.2454, absorbers: str = "puchwein2019",
                 absorber_scale: float = 1.0, resolution: int = 140,
                 z_max: float = 20.0, e_max_ev: float = 1000.0,
                 recombination_emission: bool = True, absorber_helium: bool = True,
                 max_iter: int = 30, tol: float = 1e-6, per_decade: int = 6,
                 island_radius_cmpc: Optional[float] = None,
                 helium_island_radius_cmpc: Optional[float] = None,
                 z_min: float = 0.0,
                 absorber_evolution: Optional[Sequence] = None,
                 absorber_late: Optional[Sequence] = None,
                 count_photons: bool = False,
                 absorber_response: Optional[Sequence[float]] = None,
                 island_shrink: Optional[float] = None,
                 island_history: Optional[Sequence[Sequence[float]]] = None,
                 count_helium: bool = False,
                 helium_paths: Optional[Sequence[Sequence[float]]] = None,
                 helium_split_ev: float = 150.0):
        self.bg = background if background is not None else Background()
        if not 0.0 < helium_fraction < 0.5:
            raise ValueError("helium mass fraction outside (0, 0.5)")
        if resolution < 20:
            raise ValueError("resolution below 20 steps per factor of 4 in energy")
        if not 0.5 <= z_max <= 50.0:
            raise ValueError("z_max outside [0.5, 50]")
        if not 0.0 <= z_min < z_max:
            raise ValueError("z_min outside [0, z_max)")
        if e_max_ev <= 2.0 * E_HEII:
            raise ValueError("e_max_ev must be above 2 x 54.42 eV")
        if absorber_scale < 0.0:
            raise ValueError("absorber_scale must be >= 0")
        if count_photons and filling is None and not count_helium:
            raise ValueError("count_photons needs filling for the He III fraction")
        if absorber_response is not None:
            z0, g0, xi = map(float, absorber_response)
            if absorber_late is not None:
                raise ValueError("absorber_response and absorber_late exclude each other")
            if not (z0 >= ABSORBERS[absorbers]["z_split"][0] and g0 > 0.0 and 0.0 <= xi < 1.0):
                raise ValueError("absorber_response is (z_from above the distribution's lowest "
                                 "redshift split, Gamma_ref > 0, 0 <= xi < 1)")
            absorber_response = (z0, g0, xi)
        if island_shrink is not None and (island_radius_cmpc is None
                                          or not NEUTRAL_END < island_shrink <= 1.0):
            raise ValueError("island_shrink needs an island radius and a fraction in (0.001, 1]")
        self.island_shrink = None if island_shrink is None else float(island_shrink)
        if island_history is not None:
            island_history = tuple(tuple(map(float, p)) for p in island_history)
            if island_shrink is not None or island_radius_cmpc is None or not count_photons:
                raise ValueError("island_history needs count_photons and an island radius, "
                                 "and excludes island_shrink")
            self._history_table(island_history)
        self.island_history = island_history
        self.count_helium = bool(count_helium)
        if self.count_helium:
            if not count_photons or helium_paths is None or helium_island_radius_cmpc is not None:
                raise ValueError("count_helium needs count_photons and helium_paths, and "
                                 "excludes helium_island_radius_cmpc")
            if not E_HEII < helium_split_ev < e_max_ev:
                raise ValueError("helium_split_ev must lie between 54.42 eV and e_max_ev")
            helium_paths = tuple(tuple(map(float, p)) for p in helium_paths)
            self._helium_table(helium_paths)
        elif helium_paths is not None:
            raise ValueError("helium_paths needs count_helium")
        self.helium_paths = helium_paths
        self.helium_split = float(helium_split_ev)
        self.count_photons = bool(count_photons)
        self.absorber_response = absorber_response
        self.x_nodes: Optional[List[Optional[float]]] = None       # set by the march
        self.z_neutral_end: Optional[float] = None
        self.outside_nodes: Optional[List[Optional[float]]] = None
        self.he2_nodes: Optional[List[Optional[float]]] = None
        self.z_helium_end: Optional[float] = None
        self.emissivity = emissivity
        self.filling = filling
        self.Y = float(helium_fraction)
        self.absorbers_name = absorbers
        self.abs = absorber_distribution(absorbers, absorber_scale, per_decade,
                                         absorber_evolution, absorber_late)
        self.absorber_scale = float(absorber_scale)
        self.absorber_evolution, self.absorber_late = (None if e is None else tuple(
            tuple(map(float, v)) if isinstance(v, (tuple, list)) else float(v) for v in e)
            for e in (absorber_evolution, absorber_late))
        self.resolution = int(resolution)
        self.z_max = float(z_max)
        self.e_max = float(e_max_ev)
        self.recombination = bool(recombination_emission)
        self.absorber_helium = bool(absorber_helium)
        if island_radius_cmpc is not None and not island_radius_cmpc > 0.0:
            raise ValueError("island_radius_cmpc must be positive (or None for a uniform fog)")
        self.island_radius = None if island_radius_cmpc is None else float(island_radius_cmpc)
        if helium_island_radius_cmpc is not None and not helium_island_radius_cmpc > 0.0:
            raise ValueError("helium_island_radius_cmpc must be positive "
                             "(or None for a uniform fog)")
        self.helium_island_radius = (None if helium_island_radius_cmpc is None
                                     else float(helium_island_radius_cmpc))
        self.max_iter = int(max_iter)
        self.tol = float(tol)
        self._per_decade = int(per_decade)

        p = self.bg.params
        not4 = M_HE4_U / M_H_MEAN_U
        self.chi = self.Y / (not4 * (1.0 - self.Y))
        rho_b0 = 3.0 * (100e3 / _MPC) ** 2 * p.omega_b / (8.0 * math.pi * _G)
        self.n_H0 = rho_b0 * (1.0 - self.Y) / (M_H_MEAN_U * _U) * 1e-6   # cm^-3
        self.n_He0 = self.chi * self.n_H0

        # grids
        d = math.log(E_HEII / E_HI) / self.resolution
        self.dx = d
        self.K = int(math.ceil(math.log1p(self.z_max) / d))
        self.z = [math.expm1(k * d) for k in range(self.K + 1)]
        self.z_min = float(z_min)
        self.k_min = min(int(math.log1p(self.z_min) / d), self.K - 1)
        self.J_top = int(math.floor(math.log(self.e_max / E_HI) / d + 1e-9))
        self.E = [E_HI * math.exp(j * d) for j in range(self.J_top + 1)]
        self.j_he2 = self.resolution
        # nodes from j_he2 to here hold the light that stops at He II (count_helium)
        self.j_split = min(int(math.ceil(math.log(self.helium_split / E_HI) / d - 1e-9)), self.J_top)
        self.sig = {s: [cross_section(s, e) for e in self.E] for s in VERNER1996}
        # cross sections exactly at the thresholds (He II and H I are on nodes)
        self.sig912 = cross_section("HI", E_HI)
        self.sig228 = cross_section("HeII", E_HEII)
        self._rate_weights()
        self._shapes: Dict[Tuple[float, ...], List[float]] = {}
        self._tables()
        self._solve()

    # ------------------------------------------------------------------
    # set-up
    # ------------------------------------------------------------------
    def _tables(self) -> None:
        """Tables that depend on the grids only, not on z or J."""
        nj = self.J_top + 1
        s_h = self.sig["HI"]
        # exp(-N sigma_HI) on (absorber node, frequency). sigma_HI falls with
        # energy, so each row is negligible (< e^-_EXP_CUT) below an index
        # _hi_start[i]; sums over a row start there.
        self._exp_hi, self._hi_start = [], []
        for n in self.abs.n:
            row = [math.exp(-n * s) if n * s < _EXP_CUT else 0.0 for s in s_h]
            j = 0
            while j < nj and row[j] == 0.0:
                j += 1
            self._exp_hi.append(row)
            self._hi_start.append(j)
        # 1 - exp(-N sigma_HI): absorbers with hydrogen only
        self._abs_hi = [[1.0 - e for e in row] for row in self._exp_hi]
        # sigma_HeII and sigma_HeI fall with energy above their edges; their
        # negatives rise, for bisection
        jm = self.j_he2
        self._neg_he2 = [-v for v in self.sig["HeII"][jm:]]
        # H I Lyman-continuum re-emission: N_T (1 - exp(-N / N_T)) per node
        self._nt_hi = [_NT_HI * (e / E_HI) ** 1.5 for e in self.E]
        self._rec_hi = [[nt * -math.expm1(-n / nt) for n in self.abs.n] for nt in self._nt_hi]
        self._nt_he2 = [_NT_HEII * (e / E_HEII) ** 1.5 for e in self.E]

    def _first_thin(self, column: float) -> int:
        """First node j >= j_he2 with column * sigma_HeII[j] < _EXP_CUT."""
        jm = self.j_he2
        if column <= 0.0:
            return jm
        return jm + bisect.bisect_left(self._neg_he2, -_EXP_CUT / column)

    def _rate_weights(self) -> None:
        """Trapezoid weights in ln(nu) from each threshold to the top."""
        d, n = self.dx, self.J_top + 1
        self.w = {}
        for s, e_th in (("HI", E_HI), ("HeI", E_HEI), ("HeII", E_HEII)):
            w = [0.0] * n
            x_th = math.log(e_th / E_HI) / d
            j0 = int(math.ceil(x_th - 1e-9))
            frac = j0 - x_th                      # part-step below the first node
            for j in range(j0, n):
                w[j] = d
            w[j0] = 0.5 * d + frac * d            # node value held down to the edge
            w[-1] = 0.5 * d
            self.w[s] = w
        self.j_th = {s: int(math.ceil(math.log(e / E_HI) / d - 1e-9))
                     for s, e in (("HI", E_HI), ("HeI", E_HEI), ("HeII", E_HEII))}

    def _shape(self, alpha: float, e_cut: float, *breaks: float) -> List[float]:
        """(E/E_HI)^-alpha below e_cut on the grid, scaled so that the grid
        holds the photon number of the continuous power law. breaks are pairs of
        an energy and the index above it."""
        key = (alpha, e_cut) + breaks
        hit = self._shapes.get(key)
        if hit is not None:
            return hit
        cut = min(e_cut, self.e_max * (1.0 + 1e-12))
        vals = [(e / E_HI) ** (-alpha) if e < cut * (1.0 - 1e-12) else 0.0 for e in self.E]
        a, low = alpha, 1.0
        for e_break, alpha_high in zip(breaks[::2], breaks[1::2]):
            if not low < e_break / E_HI < cut / E_HI:
                raise ValueError("the break must lie between 13.6 eV and the upper energy")
            vals = [v * (e / e_break) ** (a - alpha_high) if e > e_break else v
                    for v, e in zip(vals, self.E)]
            a, low = alpha_high, e_break / E_HI
        w = self.w["HI"]
        grid_photons = sum(v * wj for v, wj in zip(vals, w))      # sum eps/(h) dln nu, per eps_912/h

        def photons(a, r):                                       # from 1 to r, in E / E_HI
            return math.log(r) if a == 0.0 else (1.0 - r ** (-a)) / a
        exact, level, low, a = 0.0, 1.0, 1.0, alpha              # f_nu at low, of index a above it
        for top, up in zip(tuple(breaks[::2]) + (cut,), tuple(breaks[1::2]) + (0.0,)):
            r = top / E_HI
            exact += level * photons(a, r / low)
            level, low, a = level * (r / low) ** (-a), r, up
        scale = exact / grid_photons
        out = [v * scale for v in vals]
        self._shapes[key] = out
        return out

    def _source(self, z: float, H: float) -> List[float]:
        """S = c eps_c / (4 pi H) on the frequency grid (I units per unit x)."""
        s = [0.0] * (self.J_top + 1)
        fac = _C_CM / (_FOUR_PI * H) / _MPC_CM ** 3
        for eps, *spectrum in self.emissivity(z):
            if eps <= 0.0:
                continue
            shape = self._shape(*map(float, spectrum))
            a = eps * fac
            for j, v in enumerate(shape):
                if v:
                    s[j] += a * v
        return s

    def _fill(self, z: float) -> Tuple[float, float]:
        if self.count_helium:
            return 1.0 - self.x_HI(z), 1.0 - self.outside(z)
        if self.filling is None:
            return 1.0, 1.0
        qh, qhe = self.filling(z)
        if self.count_photons:
            qh = 1.0 - self.x_HI(z)
        qh = min(max(qh, 0.0), 1.0)
        qhe = min(max(qhe, 0.0), qh)
        return qh, qhe

    # ------------------------------------------------------------------
    # rates from J
    # ------------------------------------------------------------------
    def _gamma(self, J: Sequence[float], species: str) -> float:
        sig, w = self.sig[species], self.w[species]
        j0 = self.j_th[species]
        return _FOUR_PI / _H_ERG * sum(J[j] * sig[j] * w[j] for j in range(j0, len(J)))

    def _heat(self, J: Sequence[float], species: str) -> float:
        """Photoheating rate per ion, eV/s."""
        sig, w = self.sig[species], self.w[species]
        j0 = self.j_th[species]
        e_th = VERNER1996[species][0]
        E = self.E
        return _FOUR_PI / _H_ERG * sum(J[j] * sig[j] * w[j] * (E[j] - e_th)
                                       for j in range(j0, len(J)))

    # ------------------------------------------------------------------
    # absorbers
    # ------------------------------------------------------------------
    def _absorber_state(self, J: Sequence[float], z: float):
        """eta_n, zeta_n, mean Gamma_HI and Gamma_HeII seen by each absorber
        node, and the absorber temperature, for the current J (HM12 Sect. 4)."""
        g_hi = self._gamma(J, "HI")
        g_he1 = self._gamma(J, "HeI")
        g_he2 = self._gamma(J, "HeII")
        n_nodes = len(self.abs.n)
        if g_hi <= 0.0:
            zero = [0.0] * n_nodes
            return dict(eta=zero, zeta=zero, g_hi=zero, g_he2=zero, T=_T_ABS,
                        thin=(0.0, 0.0, 0.0))
        j912 = J[0]
        T = min(max(_T_ABS * (j912 / 1e-22) ** 0.1, 3e3), 1e5)
        a_h = recombination_coefficient("HII_A", T)
        a_he3 = recombination_coefficient("HeIII_A", T)
        a_he2 = recombination_coefficient("HeII_A", T)
        chi = self.chi
        eta_thin = chi * g_hi * a_he3 / (g_he2 * a_h) if g_he2 > 0.0 else math.inf
        sig_h, sig_he2 = self.sig["HI"], self.sig["HeII"]
        w_h, w_he2 = self.w["HI"], self.w["HeII"]
        jm = self.j_he2
        nj = len(J)
        Jw_h = [a * b * c for a, b, c in zip(J, sig_h, w_h)]
        Jw_he2 = [a * b * c for a, b, c in zip(J, sig_he2, w_he2)]
        pref = _FOUR_PI / _H_ERG
        exp = math.exp

        def node(n: float, exp_hi: Sequence[float], j0: int):
            gabs_h = pref * sum(map(float.__mul__, Jw_h[j0:], exp_hi[j0:]))
            if math.isinf(eta_thin):
                gabs_he2 = 0.0
            else:
                t = eta_thin * n
                j1 = self._first_thin(t)
                gabs_he2 = pref * sum([Jw_he2[j] * exp(-t * sig_he2[j])
                                       for j in range(j1, nj)])
            ne = _NE_17_2 * (n / 10 ** 17.2) ** (2.0 / 3.0) * (g_hi / 1e-12) ** (2.0 / 3.0)
            gh = 0.5 * (g_hi + gabs_h)
            ghe = 0.5 * (g_he2 + gabs_he2)
            r_h = gh / (ne * a_h)
            r_he = ghe / (ne * a_he3)
            tau912 = n * self.sig912
            L = 0.25 * chi * tau912 * r_h / (1.0 + _FARDAL_A * tau912)
            b = 1.0 + r_he - L * _FARDAL_B
            t228 = 2.0 * L / (b + math.sqrt(b * b + 4.0 * _FARDAL_B * L))
            eta = t228 / (self.sig228 * n)
            zeta = eta * ne * a_he2 / g_he1 if g_he1 > 0.0 else chi
            return eta, min(zeta, chi), gh, ghe

        etas, zetas, ghs, ghes = [], [], [], []
        for n, ex, j0 in zip(self.abs.n, self._exp_hi, self._hi_start):
            e, zt, gh, ghe = node(n, ex, j0)
            etas.append(e)
            zetas.append(zt)
            ghs.append(gh)
            ghes.append(ghe)
        # zeta above 10^19: log-linear to n_He/n_H at 10^22 (HM12 Sect. 4)
        n19 = 1e19
        ex19 = [math.exp(-n19 * s) if n19 * s < _EXP_CUT else 0.0 for s in sig_h]
        z19 = node(n19, ex19, 0)[1]
        lz19, lchi = math.log10(max(z19, 1e-300)), math.log10(chi)
        for i, l in enumerate(self.abs.log_n):
            if l > 19.0:
                zetas[i] = 10.0 ** (lz19 + (lchi - lz19) * min(1.0, (l - 19.0) / 3.0))
        if not self.absorber_helium:
            etas = [0.0] * n_nodes
            zetas = [0.0] * n_nodes
        return dict(eta=etas, zeta=zetas, g_hi=ghs, g_he2=ghes, T=T,
                    thin=(g_hi, g_he1, g_he2))

    def _absorber_opacity(self, nf: Sequence[float], state, helium: bool,
                          base: Optional[Sequence[float]] = None) -> List[float]:
        """dtau/dz of the absorbers on the frequency grid. With helium, base
        may hold the hydrogen-only result for the same nf."""
        if not helium:
            out = [0.0] * (self.J_top + 1)
            for wnf, row in zip(nf, self._abs_hi):
                if wnf:
                    out = [o + wnf * v for o, v in zip(out, row)]
            return out
        out = list(base) if base is not None else self._absorber_opacity(nf, None, False)
        # 1 - e^-(tau_H + tau_He) = (1 - e^-tau_H) + e^-tau_H (1 - e^-tau_He)
        s_he1, s_he2 = self.sig["HeI"], self.sig["HeII"]   # zero below their edges
        j_he1 = self.j_th["HeI"]
        expm1 = math.expm1
        for i, wnf in enumerate(nf):
            if wnf == 0.0:
                continue
            n = self.abs.n[i]
            ne1 = n * state["zeta"][i]
            ne2 = n * state["eta"][i]
            if ne1 == 0.0 and ne2 == 0.0:
                continue
            j0 = max(j_he1, self._hi_start[i])
            ex = self._exp_hi[i]
            out[j0:] = [o - wnf * e * expm1(-(ne1 * a + ne2 * b))
                        for o, e, a, b in zip(out[j0:], ex[j0:], s_he1[j0:], s_he2[j0:])]
        return out

    def _profile(self, e_rec: float, T: float, j0: int) -> List[Tuple[int, float]]:
        """Free-bound profile phi_nu (FG09 Eq. 10) at the nodes from j0, as
        (j, nu phi_nu dln nu weight) normalized to one photon on the grid."""
        kt = _KB_EV * T
        xr = e_rec / kt
        norm = math.exp(xr) * upper_gamma(0.0, xr)      # e^x Gamma(0, x)
        out = []
        j = j0
        while j <= self.J_top:
            e = self.E[j]
            u = (e - e_rec) / kt
            if u > 40.0:
                break
            phi_nu = (e_rec / e) * math.exp(-u) / norm     # nu phi_nu
            out.append((j, phi_nu))
            j += 1
        w = self.w["HI"]
        tot = sum(v * (w[j] if j > j0 else 0.5 * self.dx) for j, v in out)
        return [(j, v / tot) for j, v in out]

    def _recombination_source(self, z: float, nf: Sequence[float], state,
                              q_hii: float, q_heiii: float) -> List[float]:
        """S of H I and He II Lyman-continuum re-emission (HM12 Sect. 5)."""
        s = [0.0] * (self.J_top + 1)
        if not self.recombination or state["thin"][0] <= 0.0:
            return s
        T = state["T"]
        # S = (1+z)^-2 X / (4 pi), X = h nu phi_nu (alpha_1/alpha_A) int dN f I(N)
        pre = 1.0 / (_FOUR_PI * (1.0 + z) ** 2)
        a_a = recombination_coefficient("HII_A", T)
        a_b = recombination_coefficient("HII_B", T)
        frac = (a_a - a_b) / a_a
        wg = [wnf * g for wnf, g in zip(nf, state["g_hi"])]
        for j, nuphi in self._profile(E_HI, T, 0):
            tot = sum(map(float.__mul__, wg, self._rec_hi[j]))
            # h nu phi_nu with phi per unit nu: nu phi_nu * h, per unit ln nu on the grid
            s[j] += pre * q_hii * frac * _H_ERG * nuphi * tot
        if q_heiii > 0.0 and self.absorber_helium:
            a_a = recombination_coefficient("HeIII_A", T)
            a_b = recombination_coefficient("HeIII_B", T)
            frac = (a_a - a_b) / a_a
            act = [(wnf * g, e * n) for wnf, g, n, e in
                   zip(nf, state["g_he2"], self.abs.n, state["eta"]) if wnf]
            for j, nuphi in self._profile(E_HEII, T, self.j_he2):
                nt = self._nt_he2[j]
                tot = nt * sum([wg2 * -math.expm1(-c / nt) for wg2, c in act])
                s[j] += pre * q_heiii * frac * _H_ERG * nuphi * tot
        return s

    # ------------------------------------------------------------------
    # the march from z_max to 0
    # ------------------------------------------------------------------
    def _island_cm(self, z: float, x: float) -> float:
        """Proper radius of the islands when the neutral fraction is x (at
        least NEUTRAL_END, so that they stay opaque to the end)."""
        R = self.island_radius * _MPC_CM / (1.0 + z)
        if self.island_history is not None:
            return R * self._history(max(x, NEUTRAL_END))[0]
        if self.island_shrink is None or x >= self.island_shrink:
            return R
        return R * (max(x, NEUTRAL_END) / self.island_shrink) ** (1.0 / 3.0)

    def _neutral_opacity(self, z: float, x: float) -> List[float]:
        """Opacity per proper cm and per unit of the neutral fraction x."""
        zp = 1.0 + z
        n_h, n_he = self.n_H0 * zp ** 3, self.n_He0 * zp ** 3
        k = [n_h * a + n_he * b for a, b in zip(self.sig["HI"], self.sig["HeI"])]
        if self.island_radius is None:
            return k
        R = self._island_cm(z, x)
        return [_island_opacity(v, R) for v in k]

    def _opacity(self, z: float, H: float, q, a_hi_abs, a_abs1,
                 unit: Optional[Sequence[float]] = None,
                 he2: Optional[Tuple[float, float]] = None) -> List[float]:
        """a = (1+z) dtau/dz on the frequency grid. unit may hold
        _neutral_opacity(z, x). With count_helium he2 = (V, h) is the space outside
        the He III bubbles and the share of its helium that is He II. Light
        between j_he2 and j_split then stays in the bubbles."""
        qh, qhe = q
        zp = 1.0 + z
        n_h = self.n_H0 * zp ** 3
        n_he = self.n_He0 * zp ** 3
        cH = _C_CM / H
        s_h, s_he1, s_he2 = self.sig["HI"], self.sig["HeI"], self.sig["HeII"]
        out = []
        w2, w3 = qh - qhe, 1.0 - qh
        seen = zp * self._open(w3)
        R = None if self.island_radius is None else self._island_cm(z, w3)
        R2 = (None if self.helium_island_radius is None
              else self.helium_island_radius * _MPC_CM / zp)
        for j in range(self.J_top + 1):
            v = qhe * a_abs1[j] + w2 * a_hi_abs[j]
            v *= seen
            if unit is not None:
                k_neutral = w3 * unit[j]
            else:
                k_fog = n_h * s_h[j] + n_he * s_he1[j]      # per proper cm, all neutral
                if R is None or w3 == 0.0:
                    k_neutral = w3 * k_fog
                else:
                    k_neutral = w3 * _island_opacity(k_fog, R)
            if R2 is None or w2 == 0.0 or s_he2[j] == 0.0:
                k_he2 = w2 * n_he * s_he2[j]
            else:
                k_he2 = w2 * _island_opacity(n_he * s_he2[j], R2)
            if he2 is not None:
                k_he2 *= he2[1]
            v += cH * (k_he2 + k_neutral)
            out.append(v)
        if he2 is not None:
            jm, js = self.j_he2, self.j_split
            out[jm:js] = [qhe * v for v in self._bubble_opacity(z, H, he2[0], a_abs1)]
        return out

    def _bubble_opacity(self, z: float, H: float, v: float, a_abs1) -> List[float]:
        """(1+z) dtau/dz inside the He III bubbles for light that stops at He II:
        the absorbers there and the edge of the bubbles."""
        path, share = self._helium_path(v)
        edge = 0.0 if v <= 0.0 else _C_CM / H * (1.0 + z) / (path * _MPC_CM)
        share *= 1.0 + z
        return [share * u + edge for u in a_abs1[self.j_he2:self.j_split]]

    def _solve(self) -> None:
        d = self.dx
        nj = self.J_top + 1
        K = self.K
        zp3 = [(1.0 + z) ** 3 for z in self.z]
        self.J: List[Optional[List[float]]] = [None] * (K + 1)
        self.rates_nodes: List[Optional[Tuple[float, ...]]] = [None] * (K + 1)
        self.mfp_nodes: List[Optional[Tuple[float, float]]] = [None] * (K + 1)
        self.iterations: List[int] = [0] * (K + 1)
        self.state_nodes: List[Optional[dict]] = [None] * (K + 1)
        count, respond = self.count_photons, self.absorber_response
        changing = self.island_shrink is not None or self.island_history is not None
        photons = _FOUR_PI / _H_ERG
        w_h = self.w["HI"]
        self._late_dex: List[Tuple[float, float]] = []             # of absorber_response
        dex = 0.0
        helium = self.count_helium
        he2, first = None, FIRST_BUBBLES if helium else 0.0
        if helium:
            jm, js = self.j_he2, self.j_split
            self.outside_nodes, self.he2_nodes = [None] * (K + 1), [None] * (K + 1)
            self.light_nodes: List[Optional[dict]] = [None] * (K + 1)
            self.outside_nodes[K] = self.he2_nodes[K] = v_prev = h_prev = 1.0
            he2, he_prev = (1.0, 1.0), None

        # top of the grid: no radiation yet
        zK = self.z[K]
        H = self.bg.H(1.0 / (1.0 + zK))
        if count:
            self.x_nodes = [None] * (K + 1)
            self.x_nodes[K] = x_prev = 1.0
            used_prev = (0.0, 0.0, H)                              # total, A_o / A_n, H
        q = self._fill(zK)
        nf = self.abs.nf_nodes(zK)
        a_hi = self._absorber_opacity(nf, None, helium=False)
        I_prev = [0.0] * nj
        a_prev = self._opacity(zK, H, q, a_hi, a_hi, he2=he2)
        S_prev = self._source(zK, H)
        self.J[K] = [0.0] * nj
        self.rates_nodes[K] = (0.0,) * 6
        self.mfp_nodes[K] = self._mfp(H, a_prev)
        J_guess = [0.0] * nj
        J_older: Optional[List[float]] = None

        for k in range(K - 1, self.k_min - 1, -1):
            z = self.z[k]
            H = self.bg.H(1.0 / (1.0 + z))
            if count:
                x_new = x_prev                                     # first guess
                if helium:
                    he2 = v_prev, h_prev
                q_he = 1.0 - v_prev if helium else self.filling(z)[1]
                q = (1.0 - x_new, min(max(q_he, 0.0), 1.0 - x_new))
            else:
                unit = None
                q = self._fill(z)
            nf = self.abs.nf_nodes(z)
            S_src = self._source(z, H)
            a_hi = self._absorber_opacity(nf, None, helium=False)
            nf_one, a_hi_one = nf, a_hi                            # without absorber_response
            answers = respond is not None and z > respond[0]
            tried, rise = None, 0.0
            gam_old = None
            it = 0
            state = None
            while True:
                it += 1
                if answers:
                    f = 10.0 ** dex
                    nf, a_hi = [f * v for v in nf_one], [f * v for v in a_hi_one]
                state = self._absorber_state(J_guess, z)
                if q[1] > first and self.absorber_helium:
                    a1 = self._absorber_opacity(nf, state, helium=True, base=a_hi)
                else:
                    a1 = a_hi
                if count and (it == 1 or changing):
                    unit = self._neutral_opacity(z, x_new)
                a = self._opacity(z, H, q, a_hi, a1, unit, he2)
                seen = self._open(1.0 - q[0])
                lit = 1.0 if self.island_history is None else max(seen * q[0], 1e-6)
                if lit != 1.0:
                    a = [v / lit for v in a]                       # of lit J from here on
                if helium:                                         # and in the bubbles
                    a[jm:js] = self._bubble_opacity(z, H, he2[0], a1)
                S_rec = self._recombination_source(z, nf, state, seen * q[0], seen * q[1])
                S = [x + y for x, y in zip(S_src, S_rec)]
                I = [0.0] * nj
                for j in range(nj):
                    if j + 1 < nj:
                        i_in, s_in, a_in = I_prev[j + 1], S_prev[j + 1], a_prev[j + 1]
                    else:
                        i_in, s_in, a_in = 0.0, 0.0, a[j]
                    T = a[j] * d
                    if T < 1e-4:
                        w0 = 1.0 - 0.5 * T + T * T / 6.0
                        w1 = 0.5 - T / 3.0 + T * T / 8.0
                    else:
                        e = math.exp(-T)
                        w0 = (1.0 - e) / T
                        w1 = (1.0 - (1.0 + T) * e) / (T * T)
                    I[j] = (i_in * math.exp(-0.5 * d * (a[j] + a_in))
                            + d * (S[j] * (w0 - w1) + s_in * w1))
                J_new = [v * zp3[k] for v in I] if lit == 1.0 else [v * zp3[k] / lit for v in I]
                if helium:
                    J_new[jm:js] = [v * zp3[k] / max(q[1], 1e-6) for v in I[jm:js]]
                gam = (self._gamma(J_new, "HI"), self._gamma(J_new, "HeII"))
                if count:
                    # photons taken per second and atom, by neutral gas and in all
                    atoms = (self.n_H0 + self.n_He0) * (1.0 + z) ** 3
                    Jw = [photons / atoms * v * w for v, w in zip(J_new, w_h)]
                    if helium:                                     # He II stops these before
                        Jw[jm:js] = [0.0] * (js - jm)
                    A_n = sum(map(float.__mul__, Jw, unit))
                    A = H / _C_CM * lit * sum(map(float.__mul__, Jw, a))
                    ratio = max(A / A_n - x_new, 0.0) if A_n > 0.0 else 0.0
                    if changing:                                   # as for the full radius
                        ratio *= self._island_cm(z, 1.0) / self._island_cm(z, x_new)
                    dt = 0.5 * d * (1.0 / H + 1.0 / used_prev[2])
                    used, held = 0.5 * (used_prev[0] + A) * dt, 0.5 * (used_prev[1] + ratio)
                    x_new = self._neutral_step(x_prev, used, held)
                    if helium:
                        now = self._helium_rates(z, H, I, J_new, a1, he2)
                        was = he_prev or now
                        he_used = 0.5 * (was["taken"] / h_prev + now["taken"] / he2[1]) * dt
                        he_held = 0.5 * (was["clouds"] + now["clouds"])
                        he2 = (max(self._helium_step(v_prev, he_used, he_held), x_new if v_prev > 0.0 else 0.0),
                               h_prev * math.exp(-0.5 * (was["Gamma"] + now["Gamma"]) * dt))
                        q_he = 1.0 - he2[0]
                        gam += (1.0 + he2[0], 1.0 + he2[1])
                    q = (1.0 - x_new, min(max(q_he, 0.0), 1.0 - x_new))
                    gam += (1.0 + x_new,)
                if answers and gam[0] > 0.0:
                    # more absorbers, less light, more absorbers: secant steps
                    # to the number that the light it leaves calls for
                    want = -respond[2] * math.log10(gam[0] / respond[1])
                    want = min(max(want, 0.0), _RESPONSE_MAX)
                    if tried is not None and abs(dex - tried[0]) > 1e-9:
                        rise = min(max((want - tried[1]) / (dex - tried[0]), -0.5), 0.9)
                    tried = (dex, want)
                    dex += (want - dex) / (1.0 - rise)
                    gam += (10.0 ** dex,)
                converged = (gam_old is not None and all(
                    abs(g - go) <= self.tol * max(abs(g), 1e-300) for g, go in zip(gam, gam_old)))
                J_guess = J_new
                if converged or it >= self.max_iter or (q[0] == 0.0 and it >= 1 and not count):
                    break
                gam_old = gam
            if count:
                used_prev = (A, ratio, H)
                self.x_nodes[k] = x_new
                if self.z_neutral_end is None and x_new < NEUTRAL_END:
                    t = (self._neutral_use(x_prev, held)
                         - self._neutral_use(NEUTRAL_END, held)) / used
                    self.z_neutral_end = self.z[k + 1] + min(t, 1.0) * (z - self.z[k + 1])
                x_prev = x_new if x_new >= NEUTRAL_END else 0.0
            if helium:
                self.outside_nodes[k], self.he2_nodes[k] = v_new, h_new = he2
                self.light_nodes[k] = he_prev = now
                if self.z_helium_end is None and v_new < NEUTRAL_END:
                    t = (self._helium_use(v_prev, he_held)
                         - self._helium_use(NEUTRAL_END, he_held)) / he_used
                    self.z_helium_end = self.z[k + 1] + min(t, 1.0) * (z - self.z[k + 1])
                v_prev, h_prev = v_new if v_new >= NEUTRAL_END else 0.0, h_new
            if answers:
                self._late_dex.append((z, dex))
            self.iterations[k] = it
            self.J[k] = J_new
            self.rates_nodes[k] = (self._gamma(J_new, "HI"), self._heat(J_new, "HI"),
                                   self._gamma(J_new, "HeI"), self._heat(J_new, "HeI"),
                                   self._gamma(J_new, "HeII"), self._heat(J_new, "HeII"))
            self.mfp_nodes[k] = self._mfp(H, a)
            self.state_nodes[k] = dict(T=state["T"], q=q,
                                       eta_thin=self._eta_thin(state))
            I_prev, a_prev, S_prev = I, a, S
            # first guess for the next step: J extrapolated in log along the
            # grid (the converged result does not depend on it)
            if J_older is None:
                J_guess = J_new
            else:
                J_guess = [b * min(max(b / c, 0.5), 2.0) if b > 0.0 and c > 0.0 else b
                           for b, c in zip(J_new, J_older)]
            J_older = J_new
        if respond is not None:
            late = ((respond[0], 0.0),) + tuple(reversed(self._late_dex))
            self.absorber_late = late if len(late) > 1 else None
            self.abs = absorber_distribution(self.absorbers_name, self.absorber_scale,
                                             self._per_decade, self.absorber_evolution,
                                             self.absorber_late)

    def _history_table(self, points) -> None:
        """island_history as power laws r = r_i (x / x_i)^p, m = m_i (x / x_i)^s
        between its points, and the integral of (r / r(1)) dm / x up to each."""
        if len(points) < 2 or any(len(p) != 4 for p in points):
            raise ValueError("island_history is ((x, r, m, w), ...) with two points or more")
        if points[-1][0] != 1.0 or points[-1][2] != 1.0 or not points[0][0] > 0.0:
            raise ValueError("island_history runs from x > 0 to x = 1, where m = 1")
        if any(not (a[0] < b[0] and 0.0 < a[2] < b[2]) for a, b in zip(points, points[1:])) or any(
                not (p[1] > 0.0 and 0.0 < p[3] <= 1.0) for p in points):
            raise ValueError("x and m of island_history must rise, r be positive and "
                             "w lie in (0, 1]")
        r1, total, table = points[-1][1], 0.0, []
        for (xa, ra, ma, _), (xb, rb, mb, _) in zip(points, points[1:]):
            ln = math.log(xb / xa)
            p, s = math.log(rb / ra) / ln, math.log(mb / ma) / ln
            table.append((xa, ra, ma, p, s, total))
            total += self._history_integral(xb / xa, ra, ma / xa, p, s) / r1
        self._history_points = table

    @staticmethod
    def _history_integral(t: float, r: float, density: float, p: float, s: float) -> float:
        """Integral of r (x) dm / x over a power-law piece, from its lower end
        to t times that."""
        e = s + p - 1.0
        return s * density * r * (math.log(t) if abs(e) < 1e-9 else math.expm1(e * math.log(t)) / e)

    def _history(self, x: float) -> Tuple[float, float, float, float]:
        """(r, m, d ln m / d ln x, integral of (r / r(1)) dm / x) at x."""
        table = self._history_points
        i = 0
        while i + 1 < len(table) and x >= table[i + 1][0]:
            i += 1
        xa, ra, ma, p, s, total = table[i]
        t = x / xa
        return (ra * t ** p, ma * t ** s, s, total + self._history_integral(
            t, ra, ma / xa, p, s) / self.island_history[-1][1])

    def _helium_table(self, points) -> None:
        """helium_paths as power laws of v between its points, l = l_i (v / v_i)^p and
        g = g_i (v / v_i)^s, and the integral of g l dv up to each."""
        if len(points) < 2 or any(len(p) != 3 for p in points):
            raise ValueError("helium_paths is ((v, l, g), ...) with two points or more")
        if points[-1][0] != 1.0 or not points[0][0] > 0.0:
            raise ValueError("helium_paths runs from v > 0 to v = 1")
        if (any(not a[0] < b[0] for a, b in zip(points, points[1:]))
                or any(not (p[1] > 0.0 and p[2] > 0.0) for p in points)):
            raise ValueError("v of helium_paths must rise, l and g be positive")
        total, table = 0.0, []
        for (va, la, ga), (vb, lb, gb) in zip(points, points[1:]):
            t = math.log(vb / va)
            p, s = math.log(lb / la) / t, math.log(gb / ga) / t
            table.append((va, la, p, ga, s, total))
            total += self._helium_integral(vb / va, va * la * ga, p + s)
        self._helium_points = table

    @staticmethod
    def _helium_integral(t: float, scale: float, p: float) -> float:
        """Integral of scale t^p dt / t over a power-law piece, from its lower end to t
        times that."""
        e = p + 1.0
        return scale * (math.log(t) if abs(e) < 1e-9 else math.expm1(e * math.log(t)) / e)

    def _helium_piece(self, v: float):
        table, i = self._helium_points, 0
        while i + 1 < len(table) and v >= table[i + 1][0]:
            i += 1
        return table[i]

    def _helium_path(self, v: float) -> Tuple[float, float]:
        """(l, g) of helium_paths when v of space lies outside the bubbles, and those of
        NEUTRAL_END below it."""
        v = max(v, NEUTRAL_END)
        va, la, p, ga, s, _ = self._helium_piece(v)
        return la * (v / va) ** p, ga * (v / va) ** s

    def _helium_use(self, v: float, clouds: float) -> float:
        """Photons per atom that bring the space outside the bubbles down to v, up to a
        constant: one for each atom, and those that absorbers of the opacity clouds
        [1 / comoving Mpc] take on the way."""
        va, la, p, ga, s, total = self._helium_piece(v)
        return v + clouds * (total + self._helium_integral(v / va, va * la * ga, p + s))

    def _helium_step(self, v: float, used: float, clouds: float) -> float:
        """The space outside the bubbles after `used` photons per atom were absorbed."""
        if v <= 0.0 or used <= 0.0:
            return max(v, 0.0)
        c = self._helium_use(v, clouds) - used
        lo, hi = -50.0, math.log(v)
        if self._helium_use(math.exp(lo), clouds) >= c:
            return 0.0
        w = hi
        for _ in range(100):
            y = math.exp(w)
            f = self._helium_use(y, clouds) - c
            if f > 0.0:
                hi = w
            else:
                lo = w
            path, share = self._helium_path(y)
            new = w - f / (y * (1.0 + clouds * share * path))
            if not lo <= new <= hi:
                new = 0.5 * (lo + hi)
            if abs(new - w) < 1e-13 * max(1.0, abs(w)):
                w = new
                break
            w = new
        return math.exp(w)

    def _helium_rates(self, z: float, H: float, I, J, a1, he2) -> Dict[str, float]:
        """What the light above 54.42 eV does: photons below helium_split_ev taken in
        the bubbles and at their edge, per second and helium atom; the opacity of
        the absorbers in the mean light for them [1 / comoving Mpc]; their energy
        above 54.42 eV at the edge [eV]; and the rate and heating [1/s, eV/s] of the
        He II outside by the photons above helium_split_ev."""
        jm, js = self.j_he2, self.j_split
        zp, w, sig = 1.0 + z, self.w["HI"], self.sig["HeII"]
        soft = [_FOUR_PI / _H_ERG / self.n_He0 * v * f for v, f in zip(I[jm:js], w[jm:js])]
        flux = sum(soft)
        if flux <= 0.0:
            return dict(taken=0.0, edge=0.0, clouds=0.0, excess=0.0, Gamma=0.0, heat=0.0)
        k_abs = [zp * u * H / _C_CM * _MPC_CM / zp for u in a1[jm:js]]
        clouds = sum(map(float.__mul__, soft, k_abs)) / flux
        path, share = self._helium_path(he2[0])
        edge = 0.0 if he2[0] <= 0.0 else 1.0 / path
        hard = [_FOUR_PI / _H_ERG * J[j] * sig[j] * w[j] for j in range(js, len(J))]
        return dict(taken=flux * (share * clouds + edge) * zp / _MPC_CM, edge=flux * edge * zp / _MPC_CM, clouds=clouds,
                    excess=sum(v * (e - E_HEII) for v, e in zip(soft, self.E[jm:js])) / flux,
                    Gamma=sum(hard), heat=sum(v * (e - E_HEII) for v, e in zip(hard, self.E[js:])))

    def _open(self, x: float) -> float:
        """Share of the ionized gas that lies open to the light."""
        pts = self.island_history
        if pts is None or x <= 0.0:
            return 1.0
        if x <= pts[0][0]:
            return pts[0][3]
        i = 1
        while i + 1 < len(pts) and x > pts[i][0]:
            i += 1
        (xa, _, _, wa), (xb, _, _, wb) = pts[i - 1], pts[i]
        t = math.log(x / xa) / math.log(xb / xa)
        return wa * (wb / wa) ** min(t, 1.0)

    def _neutral_use(self, x: float, ratio: float) -> float:
        """x + ratio ln x, the photons per atom that take the neutral fraction
        down to x, up to a constant. Below island_shrink the ratio falls with
        the radius of the islands, as x^(1/3)."""
        if self.island_history is not None:
            _, m, _, integral = self._history(x)
            return m + ratio * integral
        xs = self.island_shrink
        if xs is None:
            return x + ratio * math.log(x)
        return x + ratio * (math.log(x / xs) if x >= xs else 3.0 * ((x / xs) ** (1.0 / 3.0) - 1.0))

    def _neutral_step(self, x: float, used: float, ratio: float) -> float:
        """The neutral fraction after `used` photons per atom were absorbed,
        shared between neutral gas and the rest as x to ratio."""
        if x <= 0.0 or used <= 0.0:
            return max(x, 0.0)
        if ratio < 1e-12 and self.island_history is None:
            return max(x - used, 0.0)
        c = self._neutral_use(x, ratio) - used
        lo, hi = -50.0, math.log(x)                                # ln of the result
        if self._neutral_use(math.exp(lo), ratio) >= c:
            return 0.0
        v = hi
        for _ in range(100):
            y = math.exp(v)
            f = self._neutral_use(y, ratio) - c
            if f > 0.0:
                hi = v
            else:
                lo = v
            if self.island_history is not None:
                r, m, s, _ = self._history(y)
                slope = s * m * (1.0 + ratio * r / self.island_history[-1][1] / y)
            else:
                r = ratio
                if self.island_shrink is not None and y < self.island_shrink:
                    r *= (y / self.island_shrink) ** (1.0 / 3.0)
                slope = y + r
            new = v - f / slope
            if not lo <= new <= hi:
                new = 0.5 * (lo + hi)
            if abs(new - v) < 1e-13 * max(1.0, abs(v)):
                v = new
                break
            v = new
        return math.exp(v)

    def _eta_thin(self, state) -> float:
        g_hi, _, g_he2 = state["thin"]
        if g_hi <= 0.0 or g_he2 <= 0.0:
            return math.inf
        T = state["T"]
        return (self.chi * g_hi * recombination_coefficient("HeIII_A", T)
                / (g_he2 * recombination_coefficient("HII_A", T)))

    def _mfp(self, H: float, a: Sequence[float]) -> Tuple[float, float]:
        """Proper mean free path at 912 and 228 A, Mpc: c / (H a)."""
        out = []
        for j in (0, self.j_he2):
            out.append(math.inf if a[j] <= 0.0 else _C_CM / (H * a[j]) / _MPC_CM)
        return out[0], out[1]

    # ------------------------------------------------------------------
    # results
    # ------------------------------------------------------------------
    def _bracket(self, z: float) -> Tuple[int, float]:
        if not self.z_min <= z <= self.z[-1]:
            raise ValueError(f"z = {z} outside [{self.z_min:g}, {self.z[-1]:.3f}]")
        x = math.log1p(z) / self.dx
        k = min(int(x), self.K - 1)
        return k, x - k

    def x_HI(self, z: float) -> float:
        """Neutral volume fraction at z: that of the march with count_photons
        (ln x linear in z between nodes, 0 after z_neutral_end), else that of
        filling."""
        if not self.count_photons:
            return 1.0 - self._fill(z)[0]
        if z >= self.z[-1]:
            return 1.0
        if self.z_neutral_end is not None and z <= self.z_neutral_end:
            return 0.0
        k = max(min(int(math.log1p(z) / self.dx), self.K - 1), self.k_min)
        z0, x0, x1 = self.z[k], self.x_nodes[k], self.x_nodes[k + 1]
        if self.z_neutral_end is not None and z0 <= self.z_neutral_end:
            z0, x0 = self.z_neutral_end, NEUTRAL_END
        t = max(z - z0, 0.0) / (self.z[k + 1] - z0)
        return math.exp(math.log(x0) * (1.0 - t) + math.log(x1) * t)

    def outside(self, z: float) -> float:
        """Share of space outside the He III bubbles (count_helium): ln of it linear in
        z between nodes, 0 after z_helium_end."""
        if not self.count_helium:
            return 1.0 - self._fill(z)[1]
        if z >= self.z[-1]:
            return 1.0
        if self.z_helium_end is not None and z <= self.z_helium_end:
            return 0.0
        k = max(min(int(math.log1p(z) / self.dx), self.K - 1), self.k_min)
        z0, v0, v1 = self.z[k], self.outside_nodes[k], self.outside_nodes[k + 1]
        if self.z_helium_end is not None and z0 <= self.z_helium_end:
            z0, v0 = self.z_helium_end, NEUTRAL_END
        t = max(z - z0, 0.0) / (self.z[k + 1] - z0)
        return math.exp(math.log(v0) * (1.0 - t) + math.log(v1) * t)

    def he2_outside(self, z: float) -> float:
        """Share of the helium outside the bubbles that is not fully ionized."""
        if not self.count_helium or z >= self.z[-1]:
            return 1.0
        k = max(min(int(math.log1p(z) / self.dx), self.K - 1), self.k_min)
        t = max(z - self.z[k], 0.0) / (self.z[k + 1] - self.z[k])
        return self.he2_nodes[k] * (1.0 - t) + self.he2_nodes[k + 1] * t

    def Q_HeIII(self, z: float) -> float:
        """Share of all helium that is fully ionized, in the bubbles and outside."""
        q, qhe = self._fill(z)
        return qhe + max(q - qhe, 0.0) * (1.0 - self.he2_outside(z))

    def photon_budget(self, z: float) -> Dict[str, float]:
        """Where the ionizing photons go at the grid node nearest z, each per
        second and hydrogen atom: emitted by the sources, taken by the
        absorbers' hydrogen and by their helium, given back by recombinations
        in them, taken by neutral gas (and by He II between the absorbers),
        and lost below 13.6 eV to redshifting."""
        k = min(max(int(round(math.log1p(z) / self.dx)), self.k_min), self.K - 1)
        z = self.z[k]
        zp, H, J, w = 1.0 + z, self.bg.H(1.0 / (1.0 + z)), self.J[k], self.w["HI"]
        q = self._fill(z)
        nf = self.abs.nf_nodes(z)
        state = self._absorber_state(J, z)
        a_hi = self._absorber_opacity(nf, None, helium=False)
        a1 = (self._absorber_opacity(nf, state, helium=True, base=a_hi)
              if q[1] > 0.0 and self.absorber_helium else a_hi)
        n = self.n_H0 * zp ** 3
        taken = _FOUR_PI / _H_ERG * H / _C_CM / n                  # times J a dln(nu)
        made = _FOUR_PI / _H_ERG * H / _C_CM / self.n_H0           # times S dln(nu)

        def absorbed(a):
            return taken * sum(j * v * f for j, v, f in zip(J, a, w))
        seen = self._open(1.0 - q[0])
        by_hydrogen = [seen * q[0] * zp * v for v in a_hi]
        by_clouds = [seen * zp * (q[1] * v + (q[0] - q[1]) * u) for v, u in zip(a1, a_hi)]
        he2 = None
        if self.count_helium:                                      # J of these is that in the bubbles
            jm, js, he2 = self.j_he2, self.j_split, (self.outside_nodes[k], self.he2_nodes[k])
            share = self._helium_path(he2[0])[1]
            for part, v in ((by_hydrogen, a_hi), (by_clouds, a1)):
                part[jm:js] = [share * q[1] * zp * u for u in v[jm:js]]
        hydrogen, clouds = absorbed(by_hydrogen), absorbed(by_clouds)
        return dict(
            z=z, Q_HII=q[0],
            emitted=made * sum(s * f for s, f in zip(self._source(z, H), w)),
            clouds_hydrogen=hydrogen, clouds_helium=clouds - hydrogen,
            returned=made * sum(s * f for s, f in zip(
                self._recombination_source(z, nf, state, seen * q[0], seen * q[1]), w)),
            neutral=absorbed(self._opacity(z, H, q, a_hi, a1, he2=he2)) - clouds,
            redshifted=_FOUR_PI / (_H_ERG * _C_CM) * H * J[0] / n
            * (1.0 if self.island_history is None else seen * q[0]))

    def rates(self, z: float) -> Dict[str, float]:
        """Gamma (1/s) and heating (eV/s) per ion at z, interpolated in
        ln(rate) against ln(1+z) between nodes."""
        k, t = self._bracket(z)
        r0, r1 = self.rates_nodes[k], self.rates_nodes[k + 1]
        vals = []
        for a, b in zip(r0, r1):
            if a > 0.0 and b > 0.0:
                vals.append(math.exp(math.log(a) + t * (math.log(b) - math.log(a))))
            else:
                vals.append(a + t * (b - a))
        keys = ("Gamma_HI", "heat_HI", "Gamma_HeI", "heat_HeI", "Gamma_HeII", "heat_HeII")
        return dict(zip(keys, vals))

    def mean_free_path(self, z: float) -> Dict[str, float]:
        """Proper mean free path at 912 A and 228 A, Mpc."""
        k, t = self._bracket(z)
        out = {}
        for i, name in enumerate(("912", "228")):
            a, b = self.mfp_nodes[k][i], self.mfp_nodes[k + 1][i]
            if math.isinf(a) or math.isinf(b):
                out[name] = a if t < 0.5 else b
            else:
                out[name] = math.exp(math.log(a) + t * (math.log(b) - math.log(a)))
        return out

    def path_at_depth_one(self, z: float, neutral: bool = False) -> float:
        """Proper Mpc that ionizing light emitted at z travels before the
        absorbers' optical depth at the Lyman continuum reaches one, for light
        that is at 912 A when it gets there. This is what stacked quasar
        spectra measure (Worseck et al. 2014; Gao et al. 2025, Eq. 10).
        mean_free_path gives the local c / (H a) at 912 A instead, which is
        shorter because the light starts above 912 A and the absorbers thin
        out along the way. Neutral gas between the absorbers is left out,
        unless neutral is true: then the depth is that of continuum_depth."""
        z9 = _redshift_at_depth(self.continuum_depth if neutral else self.abs.continuum_depth, z)
        m, h = 32, (z - z9) / 32
        total = 0.0
        for i in range(m + 1):
            t = z9 + i * h
            w = 1.0 if i in (0, m) else (4.0 if i % 2 else 2.0)
            total += w / (self.bg.H(1.0 / (1.0 + t)) * (1.0 + t))
        return _C_CM * total * h / 3.0 / _MPC_CM

    def continuum_depth(self, z_emission: float, z_912: float, steps: int = 24) -> float:
        """Mean Lyman-continuum optical depth between z_emission and z_912 for
        light that reaches 912 A at z_912: that of the absorbers, and of the
        gas that is still neutral as the solver counts it, in islands or as a
        uniform fog. Absorbers sit in the ionized part of the volume. With
        island_history the light starts in open gas and counts until it meets
        an island, so all of its way leads through open gas."""
        if not 0.0 <= z_912 <= z_emission:
            raise ValueError("needs 0 <= z_912 <= z_emission")
        if z_912 == z_emission:
            return 0.0
        m = 2 * max(1, int(math.ceil(steps / 2)))
        h = (z_emission - z_912) / m
        total = 0.0
        for i in range(m + 1):
            z = z_912 + i * h
            zp, e = 1.0 + z, E_HI * max(1.0, (1.0 + z) / (1.0 + z_912))
            s = cross_section("HI", e)
            q = self._fill(z)[0]
            v = v_abs = q * sum(-f * math.expm1(-n * s)
                                for f, n in zip(self.abs.nf_nodes(z), self.abs.n))
            if q < 1.0:
                k = zp ** 3 * (self.n_H0 * s + self.n_He0 * cross_section("HeI", e))
                if self.island_radius is not None:
                    k = _island_opacity(k, self._island_cm(z, 1.0 - q))
                v += (1.0 - q) * k * _C_CM / (self.bg.H(1.0 / zp) * zp)
                if self.island_history is not None:
                    seen = self._open(1.0 - q)
                    v = (v + (seen - 1.0) * v_abs) / max(seen * q, 1e-6)
            total += v * (1.0 if i in (0, m) else (4.0 if i % 2 else 2.0))
        return total * h / 3.0

    def spectrum(self, z: float) -> List[Tuple[float, float]]:
        """(E in eV, J_nu in erg/s/cm^2/Hz/sr) at the grid node nearest z."""
        k = int(round(math.log1p(z) / self.dx))
        k = min(max(k, self.k_min), self.K)
        return list(zip(self.E, self.J[k]))

    def excess_energy(self, z: float) -> Dict[str, float]:
        """Mean energy above threshold per photoionization, H_i / Gamma_i, eV."""
        r = self.rates(z)
        return {s: (r["heat_" + s] / r["Gamma_" + s] if r["Gamma_" + s] > 0 else math.nan)
                for s in ("HI", "HeI", "HeII")}

    def uvb_table(self, floor: float = 1e-300) -> List[Tuple[float, ...]]:
        """Rows (z, Gamma_HI, H_HI, Gamma_HeI, H_HeI, Gamma_HeII, H_HeII), rates
        in 1/s and eV/s, from z = 0 up to the last node where H I is
        photoionized: the input igm.IntergalacticGas takes."""
        if self.k_min > 0:
            raise ValueError("uvb_table needs the march down to z = 0 (z_min = 0)")
        rows = []
        for k in range(self.K):
            r = self.rates_nodes[k]
            if r[0] <= 0.0:
                break
            rows.append((self.z[k],) + tuple(max(v, floor) for v in r))
        return rows

    def summary(self) -> dict:
        out = dict(solver=SOLVER_VERSION, absorbers=self.absorbers_name,
                   absorber_scale=self.absorber_scale, resolution=self.resolution,
                   step_ln=self.dx, z_max=self.z_max, e_max_ev=self.e_max,
                   recombination_emission=self.recombination,
                   absorber_helium=self.absorber_helium, helium_fraction=self.Y,
                   n_H0_cm3=self.n_H0, nodes_z=self.K + 1, nodes_energy=self.J_top + 1,
                   max_iterations=max(self.iterations))
        if self.island_radius is not None:
            out["island_radius_cmpc"] = self.island_radius
        if self.island_shrink is not None:
            out["island_shrink"] = self.island_shrink
        if self.island_history is not None:
            out["island_history"] = [list(p) for p in self.island_history]
        if self.helium_island_radius is not None:
            out["helium_island_radius_cmpc"] = self.helium_island_radius
        if self.absorber_evolution is not None:
            out["absorber_evolution"] = list(self.absorber_evolution)
        if self.absorber_late is not None:
            out["absorber_late"] = list(self.absorber_late)
        if self.absorber_response is not None:
            out["absorber_response"] = list(self.absorber_response)
        if self.count_photons:
            out["count_photons"], out["z_neutral_end"] = True, self.z_neutral_end
        if self.count_helium:
            out["count_helium"], out["z_helium_end"] = True, self.z_helium_end
            out["helium_split_ev"] = self.helium_split
            out["helium_paths"] = [list(p) for p in self.helium_paths]
        if self.z_min > 0.0:
            out["z_min"] = self.z_min
        return out


def from_sources(sources: Optional[IonizingSources] = None, *,
                 reionization: Optional[SourceReionization] = None,
                 galaxy_alpha: float = 2.0, quasar_cut_ev: float = 1000.0,
                 helium_fraction: float = 0.2454, **kwargs) -> UVBackground:
    """The background of IonizingSources, with the ionized fractions of
    SourceReionization (built with its defaults if not given).

    Galaxies emit N_gal photons per second between 13.6 and 54.42 eV with
    f_nu proportional to nu^-galaxy_alpha; quasars their eps_912 with
    nu^-alpha_euv up to quasar_cut_ev, or with quasar_alpha_high above
    quasar_break_ev where the sources have a break. With count_photons the
    hydrogen of the reionization given is replaced by the solver's own in the
    result's .reionization."""
    src = sources if sources is not None else IonizingSources()
    rei = reionization if reionization is not None else SourceReionization(
        src, helium_fraction=helium_fraction)
    if rei.src is not src:
        raise ValueError("reionization was solved for other sources")
    ag = float(galaxy_alpha)
    r_cut = E_HEII / E_HI
    gal_norm = _H_ERG * ag / (1.0 - r_cut ** (-ag)) if ag != 0.0 else _H_ERG / math.log(r_cut)
    qa = src.quasar_alpha
    qcut = float(quasar_cut_ev)
    eb, qh = src.quasar_break_ev, src.quasar_alpha_high
    breaks = () if eb is None else ((eb, qh) if not isinstance(eb, tuple)
                                    else tuple(v for pair in zip(eb, qh) for v in pair))
    if breaks and not breaks[-2] < qcut:
        raise ValueError("quasar_break_ev must be below quasar_cut_ev")

    def emissivity(z: float) -> List[Component]:
        comps = []
        ng = src.n_dot_galaxies(z)
        if ng > 0.0:
            comps.append((ng * gal_norm, ag, E_HEII))
        eq = src.epsilon_912(z)
        if eq > 0.0:
            comps.append((eq, qa, qcut) + breaks)
        return comps

    def filling(z: float) -> Tuple[float, float]:
        return rei.Q_HII(z), rei.Q_HeIII(z)

    kwargs.setdefault("e_max_ev", max(qcut, 2.5 * E_HEII))
    bg = src.bg
    uvb = UVBackground(emissivity, filling, bg, helium_fraction=helium_fraction, **kwargs)
    uvb.sources = src
    uvb.reionization = rei if not uvb.count_photons else rei.with_neutral(
        uvb.x_HI, uvb.z_neutral_end, z_min=uvb.z[uvb.k_min])
    if uvb.count_helium:
        uvb.reionization = uvb.reionization.with_helium(uvb.Q_HeIII, uvb.z_helium_end,
                                                        z_min=uvb.z[uvb.k_min])
    uvb.galaxy_alpha = ag
    return uvb
