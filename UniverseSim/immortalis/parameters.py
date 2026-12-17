"""
Cosmological parameter sets.

A parameter set is a *correlated fit*. Mixing H0 from one analysis with
omega_cdm from another produces a cosmology that no data supports, so sets are
frozen objects and the engine refuses to silently blend them (ROADMAP item 1:
"Do not mix independently fitted parameters").

Every set records which CMB temperature and which N_eff the original analysis
assumed, because those are inputs to the fit, not outputs, and reusing a fit
with a different T_cmb or N_eff is an inconsistency.

Sources
-------
PLANCK18   Planck Collaboration VI, A&A 641, A6 (2020); arXiv:1807.06209,
           Table 2. Baseline assumes a single massive neutrino of 0.06 eV and
           N_eff = 3.046.
DESI_DR2   DESI Collaboration, Abdul Karim et al., arXiv:2503.14738;
           Phys. Rev. D 112, 083515 (2025).
SH0ES22    Riess et al., ApJL 934, L7 (2022).
CCHP25     Freedman et al., ApJ 985, 203 (2025).

Provenance of these numbers: transcribed from the project research document,
not fetched programmatically. See OPEN_QUESTIONS.md Q1. The two Planck 2018
columns (primary parameters, their sigmas and every derived reference value,
including 100 theta_star) were compared with Table 2 of the arXiv source of
1807.06209 on 17 December 2026 and agree digit for digit.
"""

from __future__ import annotations

import hashlib
import json
from dataclasses import dataclass, asdict, field, replace
from typing import Dict, Optional, Tuple

__all__ = ["CosmologyParameters", "PARAMETER_SETS", "get_parameters",
           "list_parameter_sets"]


@dataclass(frozen=True)
class CosmologyParameters:
    """A single self-consistent cosmological parameter set.

    The *primary* parameters are the ones a Boltzmann code is given:
    physical densities omega_x = Omega_x h^2, H0, the neutrino sector, and the
    dark-energy equation of state. Derived quantities (Omega_m, age, z_eq) are
    stored only as published REFERENCE values to validate the solver against;
    the solver never reads them as input.
    """

    name: str
    source: str

    # --- primary background parameters -----------------------------------
    H0: float                      # km s^-1 Mpc^-1
    omega_b: float                 # Omega_b h^2
    omega_cdm: float               # Omega_cdm h^2
    Omega_k: float = 0.0           # curvature density parameter today

    # --- neutrino sector (inputs to the fit, not outputs) ----------------
    N_eff: float = 3.046
    m_nu_eV: Tuple[float, ...] = (0.06,)   # masses of the MASSIVE species
    n_nu_total: int = 3                    # total species (massive + massless)

    # --- dark energy ------------------------------------------------------
    w0: float = -1.0
    wa: float = 0.0

    # --- radiation input --------------------------------------------------
    T_cmb_K: float = 2.7255        # ADOPTED by the analysis, not measured here

    # --- primordial spectrum (not used by the background solver) ---------
    n_s: Optional[float] = None
    ln10As: Optional[float] = None
    tau_reio: Optional[float] = None

    # --- 1-sigma uncertainties on the primary parameters -----------------
    sigma: Dict[str, float] = field(default_factory=dict)

    # --- published derived values, for VALIDATION ONLY -------------------
    reference: Dict[str, float] = field(default_factory=dict)
    reference_sigma: Dict[str, float] = field(default_factory=dict)

    status: str = "MODEL_DEPENDENT"
    note: str = ""

    # ------------------------------------------------------------------
    @property
    def h(self) -> float:
        return self.H0 / 100.0

    @property
    def n_massive(self) -> int:
        return len(self.m_nu_eV)

    @property
    def n_massless(self) -> int:
        return self.n_nu_total - self.n_massive

    @property
    def sum_m_nu_eV(self) -> float:
        return sum(self.m_nu_eV)

    def canonical_dict(self) -> dict:
        """Deterministic, JSON-safe dict of the *primary* parameters only.

        Derived reference values and prose are excluded so that two sets with
        the same inputs, name and status hash identically.
        """
        d = asdict(self)
        for drop in ("reference", "reference_sigma", "note", "sigma", "source"):
            d.pop(drop, None)
        d["m_nu_eV"] = list(self.m_nu_eV)
        return d

    def parameter_hash(self) -> str:
        """SHA-256 of the canonical primary parameters (ROADMAP item 9)."""
        blob = json.dumps(self.canonical_dict(), sort_keys=True,
                          separators=(",", ":")).encode("utf-8")
        return hashlib.sha256(blob).hexdigest()

    def variant(self, **changes) -> "CosmologyParameters":
        """Return a modified copy.

        Any change to a primary parameter breaks consistency with the original
        fit, so the copy is renamed and flagged.
        """
        primary = {"H0", "omega_b", "omega_cdm", "Omega_k", "N_eff",
                   "m_nu_eV", "n_nu_total", "w0", "wa", "T_cmb_K",
                   "n_s", "ln10As", "tau_reio"}
        touched = sorted(primary.intersection(changes))
        new_name = changes.pop("name", None) or (
            f"{self.name}+mod({','.join(touched)})" if touched else self.name)
        note = changes.pop("note", self.note)
        if touched:
            note = (f"MODIFIED from {self.name}: changed {', '.join(touched)}. "
                    f"No longer a published fit; derived reference values are "
                    f"cleared. " + note)
            changes.setdefault('sigma', {})
            changes.update(reference={}, reference_sigma={},
                           status="USER_MODIFIED")
        return replace(self, name=new_name, note=note, **changes)


# ---------------------------------------------------------------------------
# Published sets
# ---------------------------------------------------------------------------

_PLANCK18_BAO = CosmologyParameters(
    name="planck18_TTTEEE_lowE_lensing_BAO",
    source="Planck 2018 VI (arXiv:1807.06209) Table 2, col. "
           "TT,TE,EE+lowE+lensing+BAO",
    H0=67.66, omega_b=0.02242, omega_cdm=0.11933, Omega_k=0.0,
    N_eff=3.046, m_nu_eV=(0.06,), n_nu_total=3,
    T_cmb_K=2.7255,
    n_s=0.9665, ln10As=3.047, tau_reio=0.0561,
    sigma={"H0": 0.42, "omega_b": 0.00014, "omega_cdm": 0.00091,
           "n_s": 0.0038, "ln10As": 0.014, "tau_reio": 0.0071},
    reference={"Omega_m": 0.3111, "Omega_Lambda": 0.6889, "sigma8": 0.8102,
               "age_Gyr": 13.787, "z_eq": 3387.0, "z_star": 1089.80,
               "r_star_Mpc": 144.57, "z_drag": 1060.01, "r_drag_Mpc": 147.21,
               "theta_star_100": 1.04119, "z_re": 7.82},
    reference_sigma={"Omega_m": 0.0056, "Omega_Lambda": 0.0056,
                     "sigma8": 0.0060, "age_Gyr": 0.020, "z_eq": 21.0,
                     "z_star": 0.21, "r_star_Mpc": 0.22, "z_drag": 0.29,
                     "r_drag_Mpc": 0.23, "theta_star_100": 0.00029,
                     "z_re": 0.71},
    note="Engine default. Flat LCDM. Omega_m here INCLUDES the massive "
         "neutrino contribution today (omega_b + omega_cdm + omega_nu)/h^2.",
)

_PLANCK18_NOBAO = CosmologyParameters(
    name="planck18_TTTEEE_lowE_lensing",
    source="Planck 2018 VI (arXiv:1807.06209) Table 2, col. "
           "TT,TE,EE+lowE+lensing",
    H0=67.36, omega_b=0.02237, omega_cdm=0.1200, Omega_k=0.0,
    N_eff=3.046, m_nu_eV=(0.06,), n_nu_total=3, T_cmb_K=2.7255,
    n_s=0.9649, ln10As=3.044, tau_reio=0.0544,
    sigma={"H0": 0.54, "omega_b": 0.00015, "omega_cdm": 0.0012,
           "n_s": 0.0042, "ln10As": 0.014, "tau_reio": 0.0073},
    reference={"Omega_m": 0.3153, "Omega_Lambda": 0.6847, "sigma8": 0.8111,
               "age_Gyr": 13.797, "z_eq": 3402.0, "z_star": 1089.92,
               "r_star_Mpc": 144.43, "z_drag": 1059.94, "r_drag_Mpc": 147.09,
               "theta_star_100": 1.04110, "z_re": 7.67},
    reference_sigma={"Omega_m": 0.0073, "age_Gyr": 0.023, "z_eq": 26.0,
                     "z_star": 0.25, "r_star_Mpc": 0.26, "z_drag": 0.30,
                     "r_drag_Mpc": 0.26, "theta_star_100": 0.00031,
                     "z_re": 0.73},
    note="CMB-only. Use when a BAO-independent result is wanted.",
)

_DESI_DR2_LCDM = CosmologyParameters(
    name="desi_dr2_cmb_LCDM",
    source="DESI DR2 BAO + CMB, arXiv:2503.14738 / PRD 112, 083515 (2025)",
    H0=68.17, omega_b=0.02242, omega_cdm=0.11933, Omega_k=0.0,
    N_eff=3.044, m_nu_eV=(0.06,), n_nu_total=3, T_cmb_K=2.7255,
    sigma={"H0": 0.28},
    reference={"Omega_m": 0.3027},
    reference_sigma={"Omega_m": 0.0036},
    note="INCOMPLETE SET. DESI DR2 publishes H0 and Omega_m; the omega_b and "
         "omega_cdm here are carried over from Planck 2018+BAO and are "
         "therefore NOT the DESI posterior. Using this set mixes fits, which "
         "the engine otherwise forbids. Treat H0 and Omega_m as indicative "
         "only; do not quote derived quantities from it. See OPEN_QUESTIONS Q2.",
    status="INCOMPLETE",
)

_DESI_DR2_W0WA = CosmologyParameters(
    name="desi_dr2_des_dovekie_w0waCDM",
    source="Popovic et al., arXiv:2511.07517 (DES-Dovekie recalibration) with "
           "CMB + DESI DR2",
    H0=67.51, omega_b=0.02242, omega_cdm=0.11933, Omega_k=0.0,
    N_eff=3.044, m_nu_eV=(0.06,), n_nu_total=3, T_cmb_K=2.7255,
    w0=-0.803, wa=-0.72,
    sigma={"w0": 0.054, "wa": 0.21},
    note="DISPUTED / INCOMPLETE. The w0, wa values and their errors are from "
         "the cited recalibration (3.2 sigma preference, Bayesian odds only "
         "about 5:1). H0, omega_b, omega_cdm are NOT from that posterior and "
         "are placeholders carried from Planck+BAO; the w0waCDM H0 posterior "
         "differs. Provided so the CPL code path can be exercised, not as a "
         "cosmology to quote. See OPEN_QUESTIONS Q2.",
    status="INCOMPLETE",
)

_SH0ES_H0 = _PLANCK18_BAO.variant(
    name="planck18_BAO_with_SH0ES_H0",
    H0=73.04,
    sigma={**_PLANCK18_BAO.sigma, "H0": 1.04},
    note="H0 replaced by the SH0ES Cepheid-SN Ia ladder value (Riess et al. "
         "2022, ApJL 934, L7). This is deliberately INCONSISTENT: it grafts a "
         "local-ladder H0 onto a CMB fit whose omega_b, omega_cdm were "
         "inferred with H0 = 67.66. It exists to let the engine show what the "
         "Hubble tension does to the background, NOT as a viable cosmology. "
         "Compare CCHP/TRGB: 70.39 +/- 1.22(stat) +/- 1.33(sys) (Freedman et "
         "al. 2025), which puts the tension at about 3 sigma rather than 5.",
)

_EDS = CosmologyParameters(
    name="einstein_de_sitter",
    source="analytic test case, not an observational fit",
    H0=67.66, omega_b=0.0, omega_cdm=0.6766 ** 2, Omega_k=0.0,
    N_eff=0.0, m_nu_eV=(), n_nu_total=0, T_cmb_K=0.0,
    note="HYPOTHETICAL. Pure matter (Omega_m = 1 exactly, so omega_cdm = h^2), "
         "no radiation, no Lambda. Because dark energy is fixed by closure, "
         "Omega_de comes out 0 only if omega_cdm = h^2; setting Omega_m = "
         "0.3111 here would silently produce an LCDM model, not EdS. Used "
         "only to check the solver against the exact a(t) = (3 H0 t/2)^(2/3).",
    status="HYPOTHETICAL",
)


PARAMETER_SETS: Dict[str, CosmologyParameters] = {
    p.name: p for p in (
        _PLANCK18_BAO, _PLANCK18_NOBAO, _DESI_DR2_LCDM, _DESI_DR2_W0WA,
        _SH0ES_H0, _EDS,
    )
}

DEFAULT_PARAMETER_SET = "planck18_TTTEEE_lowE_lensing_BAO"


def get_parameters(name: str = DEFAULT_PARAMETER_SET) -> CosmologyParameters:
    try:
        return PARAMETER_SETS[name]
    except KeyError:
        raise KeyError(f"unknown parameter set {name!r}; available: "
                       f"{sorted(PARAMETER_SETS)}") from None


def list_parameter_sets() -> Dict[str, str]:
    return {k: v.status for k, v in PARAMETER_SETS.items()}


if __name__ == "__main__":
    for nm, p in PARAMETER_SETS.items():
        print(f"\n{nm}  [{p.status}]")
        print(f"  source: {p.source}")
        print(f"  H0={p.H0}  omega_b={p.omega_b}  omega_cdm={p.omega_cdm}  "
              f"Omega_k={p.Omega_k}  N_eff={p.N_eff}  "
              f"m_nu={p.m_nu_eV}  w0={p.w0} wa={p.wa}")
        print(f"  hash: {p.parameter_hash()[:16]}")
        if p.note:
            print(f"  note: {p.note}")
