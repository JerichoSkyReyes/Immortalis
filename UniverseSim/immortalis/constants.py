"""
Layered physical-constants registry for Project Immortalis.

Every entry carries: value, unit, standard uncertainty, provenance status and a
citable source. Nothing in this module is invented; where a value is a
convention or a model assumption it is tagged as such.

Layers (ROADMAP item 1):
    L0  EXACT      - fixed by the 2019 SI redefinition, uncertainty is exactly 0
    L0d EXACT_DERIVED - algebraic combinations of L0 only, still exact
    L1  MEASURED   - CODATA 2022 recommended values, with uncertainty
    L1d DERIVED    - computed from other registry entries
    L2  PDG        - Particle Data Group 2024/2025 particle properties
    L3  CONVENTION - defined/adopted values (IAU nominal, pivot scales)
    L4  MODEL      - value only meaningful inside a stated model

Primary sources
---------------
CODATA22  Mohr, Newell, Taylor & Tiesinga, "CODATA Recommended Values of the
          Fundamental Physical Constants: 2022", Rev. Mod. Phys. 97, 025002
          (2025); arXiv:2409.03787; https://physics.nist.gov/constants
PDG24     S. Navas et al. (Particle Data Group), Phys. Rev. D 110, 030001
          (2024), and the 2025 update; https://pdg.lbl.gov
FIXSEN09  D. J. Fixsen, "The Temperature of the Cosmic Microwave Background",
          ApJ 707, 916 (2009); arXiv:0911.1955

IMPORTANT CAVEAT ON PROVENANCE
------------------------------
See validation/check_nist.py for the subset checked against NIST.
See validation/check_pdg.py for the selected PDG display values.

Units are SI unless the name says otherwise.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, field
from typing import Dict, Optional

__all__ = [
    "Constant",
    "REGISTRY",
    "get",
    "value",
    "uncertainty",
    "relative_uncertainty",
    "by_status",
    "describe",
    "CODATA_2022_VERSION",
]

CODATA_2022_VERSION = "CODATA 2022 (Rev. Mod. Phys. 97, 025002)"

# Provenance tags. Used by the engine to label every downstream output.
EXACT = "EXACT"                    # defined by SI, uncertainty identically zero
EXACT_DERIVED = "EXACT_DERIVED"    # exact algebraic combination of EXACT values
MEASURED = "MEASURED"              # experimental, with a standard uncertainty
DERIVED = "DERIVED"                # computed from other registry entries
CONVENTION = "CONVENTION"          # adopted/defined, not measured
MODEL = "MODEL"                    # only meaningful inside a stated model
DISPUTED = "DISPUTED"              # competing experimental values exist


@dataclass(frozen=True)
class Constant:
    """One physical constant with full provenance."""

    name: str
    value: float
    unit: str
    status: str
    source: str
    std_uncertainty: float = 0.0
    note: str = ""
    alternatives: Dict[str, float] = field(default_factory=dict)

    @property
    def relative_uncertainty(self) -> float:
        if self.value == 0.0:
            return 0.0
        return abs(self.std_uncertainty / self.value)

    @property
    def is_exact(self) -> bool:
        return self.status in (EXACT, EXACT_DERIVED)

    def __str__(self) -> str:
        if self.is_exact:
            unc = "exact"
        elif self.std_uncertainty:
            unc = f"+/- {self.std_uncertainty:.6g} (rel {self.relative_uncertainty:.2e})"
        else:
            unc = "uncertainty not recorded"
        return f"{self.name} = {self.value:.12g} {self.unit}  [{self.status}] {unc}"


_R: Dict[str, Constant] = {}


def _add(c: Constant) -> Constant:
    if c.name in _R:
        raise KeyError(f"duplicate constant {c.name!r}")
    _R[c.name] = c
    return c


# ---------------------------------------------------------------------------
# L0: EXACT by the 2019 SI redefinition
# ---------------------------------------------------------------------------

_add(Constant("c", 299_792_458.0, "m s^-1", EXACT, "SI definition (CODATA22)",
              note="speed of light in vacuum; defines the metre"))
_add(Constant("h", 6.626_070_15e-34, "J Hz^-1", EXACT, "SI definition (CODATA22)",
              note="Planck constant; defines the kilogram"))
_add(Constant("e", 1.602_176_634e-19, "C", EXACT, "SI definition (CODATA22)",
              note="elementary charge; defines the ampere"))
_add(Constant("k_B", 1.380_649e-23, "J K^-1", EXACT, "SI definition (CODATA22)",
              note="Boltzmann constant; defines the kelvin"))
_add(Constant("N_A", 6.022_140_76e23, "mol^-1", EXACT, "SI definition (CODATA22)",
              note="Avogadro constant; defines the mole"))

# ---------------------------------------------------------------------------
# L0d: EXACT_DERIVED - algebraic combinations of exact values only
# ---------------------------------------------------------------------------

_hbar = _R["h"].value / (2.0 * math.pi)
_add(Constant("hbar", _hbar, "J s", EXACT_DERIVED, "h/(2*pi), CODATA22"))

_sigma_SB = (2.0 * math.pi ** 5 * _R["k_B"].value ** 4
             / (15.0 * _R["h"].value ** 3 * _R["c"].value ** 2))
_add(Constant("sigma_SB", _sigma_SB, "W m^-2 K^-4", EXACT_DERIVED,
              "2 pi^5 k_B^4 / (15 h^3 c^2), CODATA22",
              note="Stefan-Boltzmann constant"))

_a_rad = 4.0 * _sigma_SB / _R["c"].value
_add(Constant("a_rad", _a_rad, "J m^-3 K^-4", EXACT_DERIVED, "4 sigma_SB / c",
              note="radiation constant; u_gamma = a_rad T^4"))

_add(Constant("R_gas", _R["N_A"].value * _R["k_B"].value, "J mol^-1 K^-1",
              EXACT_DERIVED, "N_A k_B, CODATA22", note="molar gas constant"))
_add(Constant("Faraday", _R["N_A"].value * _R["e"].value, "C mol^-1",
              EXACT_DERIVED, "N_A e, CODATA22"))
_add(Constant("eV", _R["e"].value, "J", EXACT_DERIVED, "numerically equal to e",
              note="1 electronvolt in joules"))

# ---------------------------------------------------------------------------
# L1: MEASURED - CODATA 2022
# ---------------------------------------------------------------------------

_add(Constant("G", 6.674_30e-11, "m^3 kg^-1 s^-2", MEASURED, "CODATA22",
              std_uncertainty=0.000_15e-11,
              note="Newtonian constant of gravitation; worst-known fundamental "
                   "constant (rel. unc. 2.2e-5). Individual torsion-balance "
                   "experiments disagree by many of their own error bars, so "
                   "CODATA inflates the uncertainty. For orbital dynamics use "
                   "GM products instead, which are known far better."))

_add(Constant("alpha", 7.297_352_5643e-3, "dimensionless", MEASURED, "CODATA22",
              std_uncertainty=0.000_000_0011e-3, note="fine-structure constant"))
_add(Constant("alpha_inverse", 137.035_999_177, "dimensionless", MEASURED,
              "CODATA22", std_uncertainty=0.000_000_021))

_add(Constant("m_e", 9.109_383_7139e-31, "kg", MEASURED, "CODATA22",
              std_uncertainty=0.000_000_0028e-31, note="electron mass"))
_add(Constant("m_e_MeV", 0.510_998_950_69, "MeV/c^2", MEASURED, "CODATA22",
              std_uncertainty=0.000_000_000_16))
_add(Constant("m_p", 1.672_621_925_95e-27, "kg", MEASURED, "CODATA22",
              std_uncertainty=0.000_000_000_52e-27, note="proton mass"))
_add(Constant("m_p_MeV", 938.272_089_43, "MeV/c^2", MEASURED, "CODATA22",
              std_uncertainty=0.000_000_29))
_add(Constant("m_n", 1.674_927_500_56e-27, "kg", MEASURED, "CODATA22",
              std_uncertainty=0.000_000_000_85e-27, note="neutron mass"))
_add(Constant("m_n_MeV", 939.565_421_94, "MeV/c^2", MEASURED, "CODATA22",
              std_uncertainty=0.000_000_48))
_add(Constant("m_p_over_m_e", 1836.152_673_426, "dimensionless", MEASURED,
              "CODATA22", std_uncertainty=0.000_000_032))
_add(Constant("u", 1.660_539_068_92e-27, "kg", MEASURED, "CODATA22",
              std_uncertainty=0.000_000_000_52e-27,
              note="unified atomic mass constant"))

_add(Constant("R_inf", 10_973_731.568_157, "m^-1", MEASURED, "CODATA22",
              std_uncertainty=0.000_012, note="Rydberg constant"))
_add(Constant("Ry_eV", 13.605_693_122_990, "eV", MEASURED, "CODATA22",
              std_uncertainty=0.000_000_000_015,
              note="Rydberg energy h c R_inf"))
_add(Constant("a_0", 5.291_772_105_44e-11, "m", MEASURED, "CODATA22",
              std_uncertainty=0.000_000_000_82e-11, note="Bohr radius"))

_add(Constant("G_F_over_hbarc3", 1.166_3787e-5, "GeV^-2", MEASURED,
              "CODATA22 / PDG24 (muon lifetime)",
              std_uncertainty=0.000_0006e-5, note="Fermi coupling constant"))

_eps0 = (
    _R["e"].value ** 2 / (2.0 * _R["alpha"].value * _R["h"].value * _R["c"].value))
_add(Constant("epsilon_0", _eps0, "F m^-1", DERIVED,
              "e^2 / (2 alpha h c), from CODATA22 alpha",
              std_uncertainty=_eps0 * _R["alpha"].relative_uncertainty,
              note="vacuum electric permittivity; no longer exact after the "
                   "2019 redefinition, its uncertainty is that of alpha"))

# ---------------------------------------------------------------------------
# L1d: Planck units - DERIVED, uncertainty dominated by G
# ---------------------------------------------------------------------------

_G = _R["G"].value
_c = _R["c"].value
_relG = _R["G"].relative_uncertainty

_l_P = math.sqrt(_hbar * _G / _c ** 3)
_t_P = _l_P / _c
_m_P = math.sqrt(_hbar * _c / _G)
_E_P = _m_P * _c ** 2
_T_P = _E_P / _R["k_B"].value

_add(Constant("l_Planck", _l_P, "m", DERIVED, "sqrt(hbar G / c^3)",
              std_uncertainty=_l_P * 0.5 * _relG))
_add(Constant("t_Planck", _t_P, "s", DERIVED, "sqrt(hbar G / c^5)",
              std_uncertainty=_t_P * 0.5 * _relG))
_add(Constant("m_Planck", _m_P, "kg", DERIVED, "sqrt(hbar c / G)",
              std_uncertainty=_m_P * 0.5 * _relG))
_add(Constant("E_Planck_GeV", _E_P / (1e9 * _R["e"].value), "GeV", DERIVED,
              "m_Planck c^2",
              std_uncertainty=_E_P / (1e9 * _R["e"].value) * 0.5 * _relG))
_add(Constant("T_Planck", _T_P, "K", DERIVED, "E_Planck / k_B",
              std_uncertainty=_T_P * 0.5 * _relG))
_add(Constant("M_Planck_reduced_GeV", _E_P / (1e9 * _R["e"].value) / math.sqrt(8 * math.pi),
              "GeV", DERIVED, "m_Planck / sqrt(8 pi)",
              std_uncertainty=_E_P / (1e9 * _R["e"].value * math.sqrt(8 * math.pi)) * 0.5 * _relG,
              note="reduced Planck mass; the one used in slow-roll inflation "
                   "formulas"))

# ---------------------------------------------------------------------------
# L2: PDG 2024/2025 particle properties
# ---------------------------------------------------------------------------

_add(Constant("m_H_GeV", 125.20, "GeV/c^2", MEASURED, "PDG24/25",
              std_uncertainty=0.11, note="Higgs boson"))
_add(Constant("m_W_GeV", 80.3692, "GeV/c^2", MEASURED, "PDG24/25",
              std_uncertainty=0.0133,
              note="W boson. PDG S043M displayed value. Numeric database fields "
                   "differ. See validation/pdg_summary.json."))
_add(Constant("m_Z_GeV", 91.1880, "GeV/c^2", MEASURED, "PDG24/25",
              std_uncertainty=0.0020))
_add(Constant("m_top_GeV", 172.57, "GeV/c^2", MEASURED, "PDG24 (direct)",
              std_uncertainty=0.29,
              note="carries an intrinsic ~Lambda_QCD (0.3-0.5 GeV) ambiguity "
                   "between pole and Monte-Carlo mass definitions"))
_add(Constant("m_mu_MeV", 105.658_3755, "MeV/c^2", MEASURED, "PDG24",
              std_uncertainty=0.000_0023))
_add(Constant("m_tau_MeV", 1776.93, "MeV/c^2", MEASURED, "PDG24",
              std_uncertainty=0.09))
_add(Constant("alpha_s_MZ", 0.1180, "dimensionless", MEASURED, "PDG24/25",
              std_uncertainty=0.0009, note="strong coupling at the Z pole"))
_add(Constant("sin2_theta_W_MZ", 0.2313, "dimensionless", MEASURED,
              "PDG24 (MS-bar at M_Z)", std_uncertainty=0.0002,
              note="uncertainty is approximate; scheme-dependent"))
_add(Constant("higgs_vev_GeV", 246.22, "GeV", DERIVED,
              "(sqrt(2) G_F)^(-1/2), PDG24", std_uncertainty=0.01))

_add(Constant("tau_n", 878.4, "s", DISPUTED, "PDG (UCN storage average)",
              std_uncertainty=0.5,
              note="NEUTRON LIFETIME PUZZLE. Bottle (UCNtau 2021): 877.75 +/- "
                   "0.28(stat). Beam (NIST BL1 2013): 887.7 +/- 1.2(stat) +/- "
                   "1.9(sys). The two averages differ by 9.8 +/- 2.1 s (>4 "
                   "sigma). J-PARC 2024 (877.2) agrees with the bottle value. "
                   "A 10 s shift moves Y_p by about 0.002.",
              alternatives={"bottle_UCNtau_2021": 877.75,
                            "beam_NIST_BL1_2013": 887.7,
                            "beam_JPARC_2024": 877.2}))

_dmnp = _R["m_n_MeV"].value - _R["m_p_MeV"].value
_add(Constant("Q_np_MeV", _dmnp, "MeV", DERIVED, "m_n - m_p, CODATA22",
              std_uncertainty=math.hypot(_R["m_n_MeV"].std_uncertainty,
                                         _R["m_p_MeV"].std_uncertainty),
              note="neutron-proton mass difference; sets the n/p ratio at "
                   "weak freeze-out and therefore Y_p"))

_add(Constant("B_deuteron_MeV", 2.224_566, "MeV", MEASURED,
              "AME2020 / standard nuclear data", std_uncertainty=0.000_004,
              note="deuteron binding energy; sets the BBN deuterium bottleneck"))

# ---------------------------------------------------------------------------
# L3: CONVENTION - adopted values
# ---------------------------------------------------------------------------

_add(Constant("GM_sun", 1.327_124_4e20, "m^3 s^-2", CONVENTION,
              "IAU 2015 Resolution B3 nominal value",
              note="nominal conversion factor, not a best estimate"))
_add(Constant("Mpc", 3.085_677_581_491_367e22, "m", CONVENTION,
              "IAU: 1 pc = 648000/pi au, au = 149597870700 m exactly"))
_add(Constant("au", 149_597_870_700.0, "m", CONVENTION, "IAU 2012 Resolution B2"))
_add(Constant("julian_year", 365.25 * 86400.0, "s", CONVENTION,
              "IAU Julian year, exactly 365.25 days of 86400 s"))
_add(Constant("Gyr", 1e9 * 365.25 * 86400.0, "s", CONVENTION,
              "10^9 Julian years"))

# ---------------------------------------------------------------------------
# L1: cosmological measurements that are NOT part of a fitted parameter set
# ---------------------------------------------------------------------------

_add(Constant("T_cmb_0", 2.725_48, "K", MEASURED, "Fixsen 2009, ApJ 707, 916",
              std_uncertainty=0.000_57,
              note="COBE/FIRAS recalibrated CMB monopole temperature. NOTE: "
                   "Planck 2018 and CAMB both ADOPT 2.7255 K as a fixed input "
                   "rather than using this measurement; the two differ by "
                   "0.00002 K, far inside the error bar, but a parameter set "
                   "must state which it used. See parameters.py.",
              alternatives={"planck_camb_adopted": 2.7255}))

_add(Constant("N_eff_SM", 3.044, "dimensionless", DERIVED,
              "Bennett et al. 2021, JCAP 04, 073; Froustey et al. 2020",
              std_uncertainty=0.0002,
              note="Standard-Model effective number of neutrino species. "
                   "Exceeds 3 because neutrinos decouple incompletely before "
                   "e+e- annihilation. Planck 2018 assumed the older 3.046; "
                   "the difference is well below current sensitivity but is a "
                   "real inconsistency when mixing the two.",
              alternatives={"planck_2018_assumed": 3.046, "instantaneous": 3.0}))

_add(Constant("N_eff_measured", 2.99, "dimensionless", MEASURED,
              "Planck 2018 VI, TT,TE,EE+lowE+lensing", std_uncertainty=0.17,
              note="the measured value, as distinct from the SM prediction"))


# ---------------------------------------------------------------------------
# Access helpers
# ---------------------------------------------------------------------------

REGISTRY: Dict[str, Constant] = dict(_R)


def get(name: str) -> Constant:
    """Return the full Constant record."""
    try:
        return REGISTRY[name]
    except KeyError:
        raise KeyError(
            f"unknown constant {name!r}; known: {sorted(REGISTRY)}") from None


def value(name: str) -> float:
    """Return the numerical value only."""
    return get(name).value


def uncertainty(name: str) -> float:
    return get(name).std_uncertainty


def relative_uncertainty(name: str) -> float:
    return get(name).relative_uncertainty


def by_status(status: str):
    return {k: v for k, v in REGISTRY.items() if v.status == status}


def describe(stream=None) -> Optional[str]:
    """Human-readable dump of the whole registry, grouped by provenance."""
    order = [EXACT, EXACT_DERIVED, MEASURED, DERIVED, CONVENTION, DISPUTED, MODEL]
    lines = []
    for st in order:
        group = by_status(st)
        if not group:
            continue
        lines.append(f"\n--- {st} ({len(group)}) ---")
        for k in sorted(group):
            lines.append("  " + str(group[k]))
    text = "\n".join(lines)
    if stream is not None:
        stream.write(text + "\n")
        return None
    return text


if __name__ == "__main__":
    import sys
    describe(sys.stdout)
    print(f"\ntotal entries: {len(REGISTRY)}")
