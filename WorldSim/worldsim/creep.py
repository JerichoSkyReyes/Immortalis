"""Creep laws for tides: complex shear moduli at a tidal frequency (task T15d, standard library only).

Over seconds lunar rock is elastic; over a month it also creeps a little. A creep law turns the
unrelaxed (seismic) shear modulus mu_U into a complex shear modulus at the forcing frequency chi
(rad/s). Its real part is the stiffness, its imaginary part the friction that delays the tide.
Written as complex compliances J = 1/mu (Walterova et al. 2023, Eqs. 7 and 11, sign convention
exp(i chi t)):

    Maxwell   J(chi) = J_U - i / (eta chi)
    Andrade   J(chi) = J_U [1 + (i chi tau_A)^(-alpha) Gamma(1 + alpha) - i / (chi tau_M)]

with tau_M = eta / mu_U (Maxwell time) and tau_A = zeta tau_M (Andrade time). Maxwell is elastic
fast and a viscous fluid slow. Andrade adds transient creep, whose share of friction is fixed by
alpha: the Andrade term has a phase of alpha pi / 2.

worldsim/love.py applies a law pointwise to a segment's unrelaxed modulus (correspondence
principle) and returns complex Love numbers k = |k| exp(-i eps). The tidal quality factor is
Q = 1 / |sin eps| and the quality function k/Q = -Im k (Walterova et al. 2023, Eqs. 27-30).
"""

import math

from .constants import G

DAY = 86400.0
# Forcing periods of the lunar laser ranging tidal fits (Williams and Boggs 2015): the anomalistic
# month and the anomalistic year.
MONTH_DAYS = 27.554550
YEAR_DAYS = 365.259636


def frequency(period_days):
    """Forcing frequency chi (rad/s) of a tide with this period."""
    return 2.0 * math.pi / (period_days * DAY)


def maxwell(eta, chi):
    """Maxwell law at frequency chi for viscosity eta (Pa s): a function mu_U -> complex mu."""
    if eta <= 0.0 or chi <= 0.0:
        raise ValueError("viscosity and frequency must be positive")

    def law(mu_u):
        return 1.0 / (1.0 / mu_u - 1j / (eta * chi))
    return law


def andrade(eta, alpha, zeta, chi):
    """Andrade law at frequency chi: viscosity eta (Pa s), exponent alpha (0..1), Andrade time as a
    multiple zeta of the Maxwell time. A function mu_U -> complex mu."""
    if eta <= 0.0 or chi <= 0.0 or zeta <= 0.0 or not 0.0 < alpha < 1.0:
        raise ValueError("need eta, chi, zeta > 0 and 0 < alpha < 1")
    gam = math.gamma(1.0 + alpha)

    def law(mu_u):
        tau_m = eta / mu_u
        j = (1.0 + (1j * chi * zeta * tau_m) ** (-alpha) * gam - 1j / (chi * tau_m)) / mu_u
        return 1.0 / j
    return law


def quality(k):
    """Tidal quality factor Q and quality function k/Q = -Im k of a complex Love number."""
    lag = -k.imag
    return (abs(k) / abs(lag) if lag else math.inf), lag


def homogeneous_k(n, rho, radius, compliance):
    """Complex k_n of a homogeneous incompressible sphere with complex compliance J (Walterova et al.
    2023, Eqs. 32-33); with a real J it is Kelvin's elastic result."""
    b = (2 * n * n + 4 * n + 3) * 3.0 / (4.0 * n * math.pi * G * rho * rho * radius * radius)
    return 3.0 / (2.0 * (n - 1)) / (1.0 + b / compliance)
