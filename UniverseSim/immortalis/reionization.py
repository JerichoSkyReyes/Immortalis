"""
Reionization of hydrogen and helium by the first stars and galaxies, and the
Thomson optical depth it gives the CMB.

Until this module the engine carried Planck's optical depth tau_reio as a
number in the parameter set and used it nowhere. Here the ionization history
x_e(z) = n_e / n_H after recombination is built from it, and the mapping
between tau_reio and the mid-point redshift z_re is computed on the engine's
own expansion history.

MODEL
-----
The tanh parameterization that Planck 2018 used to quote z_re (Planck 2018
VI, arXiv:1807.06209, footnote in Sect. 3.3) and that CAMB uses by default
(Lewis 2008, Phys. Rev. D 78, 023002, arXiv:0804.3865, App. B):

    x_e(z) = (f - x_s) [1 + tanh((y_re - y) / dy)] / 2 + x_s + x_HeII(z)
    y = (1 + z)^(3/2),  y_re = y(z_re),  dy = (3/2) (1 + z_re)^(1/2) dz

  * f = 1 + n_He/n_H: hydrogen and the first electron of helium are ionized
    together. dz = 0.5 is the width Planck fixed.
  * x_HeII adds the second electron of helium, f_He [1 + tanh((3.5 - z) /
    0.4)] / 2 below z = 5.5, as in CAMB 2.0.5 (fortran/reionization.f90,
    read 17 December 2026). The code here was written from those equations;
    no CAMB code is copied.
  * x_s is the residual ionization left by recombination where the tanh
    starts, z_start = z_re + 8 dz. It is zero in the optical depth.

The optical depth is CAMB's and Planck's definition: the integral of
n_e sigma_T c dt from today to z_start with x_s = 0, so the residual
electrons from recombination are left out. Inverting it for z_re uses
bisection on z_re in [0, 50].

VALIDITY
--------
The tanh is a convenient one-parameter shape, not a model of how
reionization happened. Its width is fixed, so it can match the measured
optical depth while getting the neutral fraction at a given redshift wrong.
The validation report (REIONIZATION.md) compares it with CAMB, CLASS,
Planck 2018 and measured neutral fractions from quasar spectra and
Lyman-alpha emitting galaxies. The gas temperature after reionization is
not modelled, and the volume runs do not use this history.

Pure standard library, like cosmology.py.
"""
from __future__ import annotations

import math
from typing import Dict, List, Optional, Sequence

from .cosmology import Background, _gauss_legendre
from .recombination import (M_H_MEAN_U, M_HE4_U, Recombination, _C, _G, _MPC,
                            _SIGMA_T, _U)

__all__ = ["Reionization", "SOLVER_VERSION", "TANH_DEFAULTS"]

SOLVER_VERSION = "immortalis.reionization/1.0.0"

# CAMB 2.0.5 defaults for the tanh model (TTanhReionization).
TANH_DEFAULTS = dict(delta_z=0.5, exponent=1.5, start_widths=8.0,
                     helium_redshift=3.5, helium_delta_z=0.4,
                     helium_z_start=5.5, z_re_max=50.0)

_GL_X, _GL_W = _gauss_legendre(8)


class Reionization:
    """Tanh ionization history after recombination, and its optical depth.

    Parameters
    ----------
    background : Background, optional
        Expansion history. Defaults to the engine's default parameter set.
    helium_fraction : float
        Primordial helium mass fraction Y_He (CAMB's YHe convention).
    z_re, tau : float, optional
        Give one: the mid-point redshift, or the optical depth from which it
        is solved. With neither, the parameter set's tau_reio is used.
    delta_z : float
        Width of the hydrogen transition in redshift (Planck: 0.5).
    helium_redshift, helium_delta_z, helium_z_start : float
        Second ionization of helium: mid-point, width and the redshift above
        which it is switched off. helium_redshift=None leaves it out.
    recombination : Recombination, optional
        Supplies x_e before reionization for the full history x_e(z). Not
        needed for the optical depth.
    """

    def __init__(self, background: Optional[Background] = None, *,
                 helium_fraction: float = 0.2454, z_re: Optional[float] = None,
                 tau: Optional[float] = None, delta_z: float = 0.5,
                 helium_redshift: Optional[float] = 3.5,
                 helium_delta_z: float = 0.4, helium_z_start: float = 5.5,
                 recombination: Optional[Recombination] = None):
        self.bg = background if background is not None else Background()
        p = self.bg.params
        if not 0.0 < helium_fraction < 0.5:
            raise ValueError("helium mass fraction outside (0, 0.5)")
        if not 0.05 <= delta_z <= 5.0:
            raise ValueError("delta_z outside [0.05, 5]")
        self.Y = float(helium_fraction)
        self.delta_z = float(delta_z)
        self.he_z = None if helium_redshift is None else float(helium_redshift)
        self.he_dz = float(helium_delta_z)
        self.he_start = float(helium_z_start)
        self.rec = recombination

        # same hydrogen mass and helium-to-hydrogen ratio as recombination.py
        not4 = M_HE4_U / M_H_MEAN_U
        self.fHe = self.Y / (not4 * (1.0 - self.Y))
        self.fraction = 1.0 + self.fHe
        rho_b0 = 3.0 * (100e3 / _MPC) ** 2 * p.omega_b / (8.0 * math.pi * _G)
        self.n_H0 = rho_b0 * (1.0 - self.Y) / (M_H_MEAN_U * _U)
        self._kappa = self.n_H0 * _SIGMA_T * _C

        if z_re is not None and tau is not None:
            raise ValueError("give z_re or tau, not both")
        if z_re is None:
            if tau is None:
                tau = p.tau_reio
            if tau is None:
                raise ValueError("no z_re or tau given and the parameter set has no tau_reio")
            self.tau_input: Optional[float] = float(tau)
            z_re = self.z_re_from_tau(self.tau_input)
        else:
            self.tau_input = None
        self._set_z_re(float(z_re))

    # ------------------------------------------------------------------
    def _set_z_re(self, z_re: float) -> None:
        if not 0.0 <= z_re <= TANH_DEFAULTS["z_re_max"]:
            raise ValueError("z_re outside [0, 50]")
        self.z_re = z_re
        self._y_re = (1.0 + z_re) ** 1.5
        self._dy = 1.5 * math.sqrt(1.0 + z_re) * self.delta_z
        self.z_start = z_re + TANH_DEFAULTS["start_widths"] * self.delta_z
        self._x_s: Optional[float] = None

    def _window(self, z: float) -> float:
        """(1 + tanh) / 2: the ionized fraction of hydrogen in the tanh model."""
        arg = (self._y_re - (1.0 + z) ** 1.5) / self._dy
        if arg > 100.0:
            return 1.0
        if arg < -100.0:
            return 0.0
        return 0.5 * (1.0 + math.tanh(arg))

    def x_HeII(self, z: float) -> float:
        """Electrons per hydrogen nucleus from the second ionization of helium."""
        if self.he_z is None or z >= self.he_start:
            return 0.0
        arg = (self.he_z - z) / self.he_dz
        return self.fHe * (1.0 if arg > 100.0 else 0.5 * (1.0 + math.tanh(arg)))

    def x_HII(self, z: float) -> float:
        """Ionized fraction of hydrogen (by volume) in the tanh model."""
        return self._window(z)

    def x_HI(self, z: float) -> float:
        """Neutral fraction of hydrogen, 1 - x_HII, ignoring the recombination residual."""
        return 1.0 - self._window(z)

    def x_e_reion(self, z: float) -> float:
        """x_e from reionization alone (residual from recombination left out)."""
        if z > self.z_start:
            return 0.0
        return self.fraction * self._window(z) + self.x_HeII(z)

    def x_e(self, z: float) -> float:
        """Full ionization history n_e / n_H, with recombination before z_start.

        Needs a Recombination object; above z_start it returns its x_e.
        """
        if self.rec is None:
            raise ValueError("x_e(z) needs a Recombination object; use x_e_reion")
        if z > self.z_start:
            return self.rec.x_e(z)
        if self._x_s is None:
            self._x_s = self.rec.x_e(self.z_start)
        xs = self._x_s
        return (self.fraction - xs) * self._window(z) + xs + self.x_HeII(z)

    # ------------------------------------------------------------------
    def dtau_dz(self, z: float, residual: bool = False) -> float:
        """Reionization optical depth per unit redshift.

        residual=True uses the full x_e(z), with the electrons left over from
        recombination, as CLASS does for its tau_reio.
        """
        x = self.x_e(z) if residual else self.x_e_reion(z)
        return x * self._kappa * (1.0 + z) ** 2 / self.bg.H(1.0 / (1.0 + z))

    def _breaks(self, z_hi: float) -> List[float]:
        """Panel edges that resolve the two tanh steps."""
        pts = {0.0, z_hi}
        for centre, width in ((self.z_re, self.delta_z), (self.he_z, self.he_dz)):
            if centre is None:
                continue
            for k in range(-12, 13):
                zz = centre + 0.5 * k * width
                if 0.0 < zz < z_hi:
                    pts.add(zz)
        edges = sorted(pts)
        out = [edges[0]]
        for b in edges[1:]:
            n = max(1, int(math.ceil((b - out[-1]) / 0.5)))
            a0 = out[-1]
            out.extend(a0 + (b - a0) * (i + 1) / n for i in range(n))
        return out

    def optical_depth(self, z: Optional[float] = None, residual: bool = False) -> float:
        """Thomson optical depth from today to z (default: z_start, which gives tau_reio).

        residual=True counts the electrons left from recombination too (CLASS's
        definition); it needs a Recombination object.
        """
        z_hi = self.z_start if z is None else min(float(z), self.z_start)
        if z_hi <= 0.0:
            return 0.0
        edges = self._breaks(z_hi)
        s = 0.0
        for a, b in zip(edges[:-1], edges[1:]):
            half, mid = 0.5 * (b - a), 0.5 * (a + b)
            s += half * sum(w * self.dtau_dz(mid + half * x, residual)
                            for x, w in zip(_GL_X, _GL_W))
        return s

    @property
    def tau(self) -> float:
        return self.optical_depth()

    def tau_of_z_re(self, z_re: float) -> float:
        """tau_reio for another mid-point redshift (the object is restored)."""
        old = self.z_re
        try:
            self._set_z_re(z_re)
            return self.optical_depth()
        finally:
            self._set_z_re(old)

    def z_re_from_tau(self, tau: float, tol: float = 1e-10) -> float:
        """Mid-point redshift that gives optical depth tau (bisection on [0, 50])."""
        if not hasattr(self, "z_re"):
            self._set_z_re(0.0)
        lo, hi = 0.0, TANH_DEFAULTS["z_re_max"]
        f_lo = self.tau_of_z_re(lo) - tau
        f_hi = self.tau_of_z_re(hi) - tau
        if f_lo > 0 or f_hi < 0:
            raise ValueError(f"tau = {tau} is outside the range reached for 0 <= z_re <= 50")
        while hi - lo > tol:
            mid = 0.5 * (lo + hi)
            if self.tau_of_z_re(mid) > tau:
                hi = mid
            else:
                lo = mid
        return 0.5 * (lo + hi)

    def redshift_at(self, x_HII: float) -> float:
        """Redshift at which the tanh model reaches a given ionized fraction of hydrogen."""
        if not 0.0 < x_HII < 1.0:
            raise ValueError("x_HII must be strictly between 0 and 1")
        y = self._y_re - self._dy * math.atanh(2.0 * x_HII - 1.0)
        return y ** (2.0 / 3.0) - 1.0

    # ------------------------------------------------------------------
    def table(self, redshifts: Sequence[float]) -> List[Dict[str, float]]:
        rows = []
        for z in redshifts:
            row = dict(z=float(z), x_HII=self.x_HII(z), x_HeII=self.x_HeII(z),
                       x_e_reion=self.x_e_reion(z))
            if self.rec is not None:
                row["x_e"] = self.x_e(z)
            rows.append(row)
        return rows

    def summary(self) -> dict:
        p = self.bg.params
        return {
            "solver_version": SOLVER_VERSION,
            "parameter_set": p.name,
            "parameter_hash": p.parameter_hash(),
            "helium_mass_fraction": self.Y,
            "f_He": self.fHe,
            "delta_z": self.delta_z,
            "helium_second": None if self.he_z is None else
            dict(redshift=self.he_z, delta_z=self.he_dz, z_start=self.he_start),
            "tau_input": self.tau_input,
            "z_re": self.z_re,
            "z_start": self.z_start,
            "tau": self.tau,
            "z_10_percent_ionized": self.redshift_at(0.1),
            "z_90_percent_ionized": self.redshift_at(0.9),
        }


if __name__ == "__main__":
    import json
    import time
    t = time.time()
    r = Reionization()
    print(json.dumps(r.summary(), indent=2))
    print(f"{time.time() - t:.2f} s")
