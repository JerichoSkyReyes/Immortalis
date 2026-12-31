"""Build the early-universe data files and the EarlyUniverse.html viewer.

The six early-universe checks and the fits to the Lyman-alpha forests store
their evidence at 17 to 58 redshifts each. This script runs the same solvers on
fine grids and writes

  runs/early_universe/data.json   every curve, measurement and comparison
  runs/early_universe/*.csv       the same tables, one per file
  runs/early_universe/README.md   what each file and column holds
  runs/EarlyUniverse.html         the viewer, with data.json embedded

Curves come from the solvers. Measurements, pulls and chi-squared values are
copied from the stored *_check.json records, so the viewer, the files and the
reports quote the same numbers. Values are rounded to six significant digits.

    python -m validation.early_view            # rebuild everything, about a minute
    python -m validation.early_view --check    # recompute and compare, write nothing
    python -m validation.early_view --page     # rebuild files and page from data.json

Rerun it after any of the six solvers or the check records changes. Needs numpy
(imported by the check modules); the solvers use the standard library only.
"""
import argparse
import csv
from functools import lru_cache
from html import escape
import io
import json
import math
from pathlib import Path
import re
import time

from immortalis import igm
from immortalis.bbn import BBN
from immortalis.cosmology import Background
from immortalis.igm import thermal_state
from immortalis.ionizing_sources import IonizingSources, SourceReionization
from immortalis.parameters import get_parameters
from immortalis.recombination import Recombination
from immortalis.reionization import Reionization
from immortalis.uv_background import E_HI, cross_section, from_sources

FORMAT = "immortalis.early_universe/1"
TEMPLATE = Path(__file__).with_name("early_view.html.in")
SHARED = (("__STYLE__\n", "view_style.css"), ("__CHARTS__\n", "view_charts.js"))      # what the pages have in common
PAGE = "EarlyUniverse.html"
FOLDER = "early_universe"
REPORTS = "https://github.com/JerichoSkyReyes/Immortalis/blob/main/UniverseSim/"
RECORDS = ("recombination", "bbn", "reionization", "igm", "ionizing_sources", "uv_background",
           "source_fit", "helium_fit", "quasar_light", "rate_shape", "gas_cloud", "small_cloud", "early_cloud",
           "early_path", "photon_count", "island_size", "rate_gap", "rate_temperature", "gas_mix",
           "helium_end", "helium_spectra", "front_heat")
FITTED = "front_heat"                                 # the record of the fit drawn,
BEST = "calculated"                                   # its full solution there
REPORT = "FRONT_HEAT.md"                              # and its report
SPECTRA, SPECTRA_REPORT = "helium_spectra", "HELIUM_SPECTRA.md"     # the fit before, which reads the spectra of helium
END, END_REPORT = "helium_end", "HELIUM_END.md"       # the one before it, which counts the photons of helium
MIX, MIX_BEST = "gas_mix", "own mix"                  # the fit before it, whose box holds the dates of the
MIX_REPORT = "GAS_MIX.md"                             # gas, its solution and its report
ONE_GAS = "rate_temperature"                          # the fit before it, with one gas behind all rates
LAST = "rate_gap", "newer absorption"                 # the one before that, and its solution
ISLANDS = "island_size"                               # the fit that took the sizes of the last neutral
PATCHES = "ISLAND_SIZES.md"                           # patches from a box, and its report
BEFORE = "photon_count", "photons counted"            # an earlier fit, with one size of patch, and its solution
SIZES = "SMALL_CLOUDS.md"                             # the clouds by size
EARLY = "EARLY_CLOUDS.md"                             # the middle-sized clouds through time
PATHS = "EARLY_PATHS.md"                              # the paths of early light
X_REFERENCE = 0.1                                     # neutral share at which the size of the patches is quoted
ESTIMATE = "Estimate from light paths"                # their name in the chart
SIZE_Z = 2.4                                          # where the clouds are drawn by size
WIDTH = "24"                                          # their line width in the mean absorption, km/s
PATH_Z = 6.0                                          # the last measured paths are at 5.93

KELVIN_PER_MEV = 1.602176634e-13 / 1.380649e-23       # exact, SI 2019
YEAR_S = 365.25 * 86400.0
# Two-sided Gaussian probabilities of 2 and 3 sigma.
P2, P3 = math.erfc(2 / math.sqrt(2)), math.erfc(3 / math.sqrt(2))


# ---------------------------------------------------------------------------
# small helpers
# ---------------------------------------------------------------------------
def rnd(v, digits=6):
    if v is None or isinstance(v, (bool, str, int)):
        return v
    v = float(v)
    if not math.isfinite(v):
        return None
    return float(f"{v:.{digits}g}")


def steps(*parts):
    """Grid from (start, stop, step) pieces without float drift, ends included."""
    out = []
    for a, b, h in parts:
        n = round((b - a) / h)
        out += [round(a + h * i, 6) for i in range(n + 1)]
    return sorted(set(out))


def chi2_tail(chi2, n):
    """Probability that n independent Gaussian errors give at least chi2."""
    x = 0.5 * chi2
    if n % 2 == 0:
        term, total = 1.0, 1.0
        for i in range(1, n // 2):
            term *= x / i
            total += term
        return math.exp(-x) * total
    total = math.erfc(math.sqrt(x))
    term = math.exp(-x) * math.sqrt(x) / math.gamma(1.5)
    for i in range(n // 2):
        total += term
        term *= x / (i + 1.5)
    return total


def sigma_of(p):
    """Two-sided Gaussian sigma with tail probability p."""
    lo, hi = 0.0, 40.0
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if math.erfc(mid / math.sqrt(2)) > p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def verdict(p):
    return "agrees" if p >= P2 else "strained" if p >= P3 else "disagrees"


def table(title, about, columns, rows, report):
    """columns: (key, unit, description); rows: sequences in column order."""
    keys = [c[0] for c in columns]
    cols = {k: [] for k in keys}
    for row in rows:
        if len(row) != len(keys):
            raise ValueError(f"Row length in {title}")
        for k, v in zip(keys, row):
            cols[k].append(rnd(v))
    return dict(title=title, about=about, report=report,
                columns=[dict(key=k, unit=u, about=d) for k, u, d in columns], values=cols)


def read_records(out):
    return {n: json.loads((out / f"{n}_check.json").read_text(encoding="utf8")) for n in RECORDS}


# ---------------------------------------------------------------------------
# curves
# ---------------------------------------------------------------------------
class Models:
    """The solutions behind the stored checks, rebuilt from their settings."""

    def __init__(self, rec):
        from .ionizing_sources_check import FIDUCIAL
        r = rec["igm"]
        p = get_parameters(r["parameter_set"])
        if any(rec[n]["parameter_set"] != p.name for n in RECORDS):
            raise ValueError("The check records use different parameter sets")
        self.p, self.Y = p, r["helium_mass_fraction"]
        self.bg = Background(p)
        kw = dict(helium_fraction=self.Y)
        self.rec = Recombination(self.bg, **kw)
        self.bbn = BBN(omega_b=p.omega_b, tau_n=rec["bbn"]["tau_n_s"])
        s = p.sigma["tau_reio"]
        self.tanh, self.tanh_lo, self.tanh_hi = (
            Reionization(self.bg, tau=p.tau_reio + d, recombination=self.rec, **kw) for d in (0.0, -s, s))
        base = IonizingSources(self.bg, **FIDUCIAL)
        fit = rec["ionizing_sources"]["fit_evolving_joint"]["fit"]
        joint = base.replace(escape_fraction=fit["f6"], escape_slope=fit["kappa"])
        self.sources, self.joint = (SourceReionization(x, **kw) for x in (base, joint))
        self.uv, self.uv_joint = (from_sources(r.src, reionization=r, **kw)
                                  for r in (self.sources, self.joint))
        # both forests fitted, with the measured properties of quasars. before is
        # the fit in which all neutral patches had one size.
        from .early_path_check import NAMES
        from .helium_end_check import helium_options
        from .rate_shape_check import sources
        from .small_cloud_check import clouds

        def fitted(name, best):
            """(background, its options) of a fit, solved again. The options leave out
            those that need the photons of hydrogen or helium counted."""
            fit = rec[name]["fit"]
            x = [fit["x"][k] for k in NAMES]
            helium = helium_options(rec[name]) if name == FITTED else dict(
                helium_island_radius_cmpc=fit["helium_island_radius_cmpc"])
            src = sources(base, x, fit["settings"]["quasars"]).replace(**helium.pop("spectrum", {}))
            assumed = SourceReionization(src, **kw)
            # the clouds that answer to the light, as solved for the record
            late = rec[name]["models"][best]["uv_background"]["summary"]["absorber_late"]
            more = dict(kw, absorber_evolution=clouds(x[:-1]), absorber_late=tuple(map(tuple, late)))
            history = fit["settings"].get("history")
            if history:
                history = tuple(map(tuple, rec[name]["histories"][history]["history"]))
            uv = from_sources(assumed.src, reionization=assumed, island_radius_cmpc=fit["island_radius_cmpc"],
                              count_photons=True, island_history=history, **helium, **more)
            return uv, more
        self.before = fitted(*BEFORE)[0].reionization  # hydrogen from the photons it absorbed
        self.helium_before = fitted(MIX, MIX_BEST)[0].reionization
        self.light = {q["z"]: (q["mean"] * (1.0 - q["outside"]), seen(q)) for q in rec[FITTED]["light"]}
        self.points = rec[FITTED]["fit"]["n_data"]
        self.uv_forest, kw = fitted(FITTED, BEST)
        self.forest = self.uv_forest.reionization
        # For the gas temperature, as in the check: rates averaged over all space,
        # so that the parcel is ionized when most of the volume is.
        self.uv_forest_fog = from_sources(self.forest.src, reionization=self.forest, **kw)

    @lru_cache(maxsize=None)
    def age(self, z):
        # the default 1e-12 is fifty times slower and changes nothing here
        return self.bg.age(1.0 / (1.0 + z), rtol=1e-9)

    def gas(self, zs, uvb=None):
        kw = dict(uvb=uvb) if uvb is not None else {}
        return thermal_state(self.bg, redshifts=zs, helium_fraction=self.Y,
                             recombination=self.rec, **kw)


def nucleosynthesis(m):
    b = m.bbn
    n, fine = 180, 8
    grid = [b.T_START * (b.T_END / b.T_START) ** (i / (n * fine)) for i in range(n * fine + 1)]
    # every step of n, and all of the finer ones while helium forms
    grid = [T for i, T in enumerate(grid) if i % fine == 0 or 0.03 < T < 0.12]
    rows = []
    for T in grid:
        T = min(max(T, b.T_END), b.T_START)
        Y = b.abundances(T)
        rows.append([b.time(T), T, T * KELVIN_PER_MEV, b.T_nu(T)]
                    + [Y[s] for s in ("n", "p", "d", "t", "He3", "He4", "Li7", "Be7")])
    nuclei = (("n", "neutrons"), ("p", "protons"), ("d", "deuterium"), ("t", "tritium"),
              ("he3", "helium-3"), ("he4", "helium-4"), ("li7", "lithium-7"), ("be7", "beryllium-7"))
    return table(
        "Nuclei in the first two weeks",
        "Number of each nucleus per baryon (proton or neutron, free or bound) as the universe cools from "
        "10 MeV to 1 keV. Multiply by the mass number for the share of the mass. Tritium decays to helium-3 "
        "and beryllium-7 turns into lithium-7 later, so the quoted abundances add each pair.",
        [("time_s", "s", "Time since the start of the expansion"),
         ("photon_temperature_MeV", "MeV", "Temperature of the light and the plasma"),
         ("photon_temperature_K", "K", "The same temperature in kelvin"),
         ("neutrino_temperature_MeV", "MeV", "Effective neutrino temperature")]
        + [(k, "per baryon", f"Number of {name}") for k, name in nuclei], rows, "BBN.md")


def recombination(m):
    r = m.rec
    zs = steps((0, 20, 2), (20, 100, 5), (100, 600, 20), (600, 1800, 5), (1800, 3000, 20), (3000, 10000, 200))
    rows = []
    for z in zs:
        s = r.state(z)
        tau = r.optical_depth(z) if z <= 3000 else None
        vis = r.dtau_dz(z) * math.exp(-tau) if z <= 3000 else None
        rows.append([z, m.age(z) / YEAR_S, s["x_H"], s["x_He"], s["x_e"], s["T_m"], s["T_cmb"], tau, vis])
    return table(
        "Recombination",
        "Hydrogen and helium capturing their electrons, for a universe that never forms stars. Below "
        "redshift 20 use gas_temperature.csv and reionization.csv instead.",
        [("z", "", "Redshift"), ("age_yr", "yr", "Age of the universe"),
         ("ionized_hydrogen", "fraction", "Share of hydrogen that is ionized"),
         ("ionized_helium", "fraction", "Share of helium that has lost at least one electron"),
         ("electrons_per_hydrogen", "", "Free electrons per hydrogen nucleus, helium's included"),
         ("gas_temperature_K", "K", "Temperature of the gas"),
         ("light_temperature_K", "K", "Temperature of the cosmic microwave background"),
         ("optical_depth", "", "Thomson optical depth from today to z, without reionization; blank above z = 3000"),
         ("last_scattering_per_z", "per unit redshift",
          "Chance that a photon seen today last scattered at z; blank above z = 3000")], rows, "RECOMBINATION.md")


def reionization(m, zs, gas, gas_src):
    rows = []
    for z in zs:
        g, gs = gas.state(z), gas_src.state(z)
        rows.append([z, m.age(z) / (1e9 * YEAR_S), m.tanh.x_HI(z), m.tanh_lo.x_HI(z), m.tanh_hi.x_HI(z),
                     g["x_HI"], m.sources.x_HI(z), m.joint.x_HI(z), gs["x_HI"],
                     g["x_HeIII"], m.sources.Q_HeIII(z), gs["x_HeIII"]])
    return table(
        "Neutral hydrogen and ionized helium",
        "Share of hydrogen still neutral, and share of helium that has lost both electrons, in each model. "
        "The tanh and gas-parcel columns are fractions of the gas; the sources columns are fractions of the "
        "volume.",
        [("z", "", "Redshift"), ("age_gyr", "Gyr", "Age of the universe in billions of years"),
         ("neutral_tanh", "fraction", "Planck's tanh shape at Planck's optical depth 0.0561"),
         ("neutral_tanh_tau_low", "fraction", "The same at 0.0561 - 0.0071"),
         ("neutral_tanh_tau_high", "fraction", "The same at 0.0561 + 0.0071"),
         ("neutral_published_uv", "fraction", "Gas parcel in the published Puchwein et al. 2019 ultraviolet background"),
         ("neutral_sources", "fraction", "Volume not yet ionized by the measured galaxies and quasars, escape fraction 0.2"),
         ("neutral_sources_fit", "fraction", "The same with an escape fraction fitted to Planck, two emissivity sets and neutral fractions"),
         ("neutral_sources_uv", "fraction", "Gas parcel in the ultraviolet background computed from those sources (0.2)"),
         ("helium_published_uv", "fraction", "Doubly ionized helium, gas parcel, published background"),
         ("helium_sources", "fraction", "Doubly ionized helium by volume, measured sources (0.2)"),
         ("helium_sources_uv", "fraction", "Doubly ionized helium, gas parcel, computed background (0.2)")],
        rows, "REIONIZATION.md")


def photons(m, zs):
    rows = []
    for z in zs:
        a, b = m.sources.src, m.joint.src
        rows.append([z, m.age(z) / (1e9 * YEAR_S), a.n_dot_galaxies(z) / 1e51, a.n_dot_quasars(z) / 1e51,
                     a.n_dot(z) / 1e51, b.n_dot(z) / 1e51, b.escape(z)])
    unit = "1e51 photons/s/Mpc^3"
    return table(
        "Ionizing photons from galaxies and quasars",
        "Photons above 13.6 eV that reach intergalactic space each second, per comoving cubic megaparsec.",
        [("z", "", "Redshift"), ("age_gyr", "Gyr", "Age of the universe in billions of years"),
         ("galaxies", unit, "Galaxies, escape fraction 0.2"), ("quasars", unit, "Quasars"),
         ("total", unit, "Both"), ("total_fit", unit, "Both, with the fitted escape fraction"),
         ("escape_fraction_fit", "fraction", "The fitted escape fraction")], rows, "IONIZING_SOURCES.md")


def ultraviolet(m, zs):
    published = {r[0]: r for r in igm.UVB_PUCHWEIN2019}
    top = max(published)
    pz = sorted(published)

    def p19(z, k):
        if z > top:
            return None
        i = max(1, next((j for j, v in enumerate(pz) if v >= z), len(pz) - 1))
        a, b = published[pz[i - 1]], published[pz[i]]
        w = math.log((1 + z) / (1 + a[0])) / math.log((1 + b[0]) / (1 + a[0]))
        return math.exp((1 - w) * math.log(a[k]) + w * math.log(b[k]))
    rows = []
    for z in zs:
        a, b = m.uv.rates(z), m.uv_joint.rates(z)
        la, lb = m.uv.mean_free_path(z), m.uv_joint.mean_free_path(z)
        rows.append([z, m.age(z) / (1e9 * YEAR_S)]
                    + [a[k] for k in ("Gamma_HI", "heat_HI", "Gamma_HeI", "heat_HeI", "Gamma_HeII", "heat_HeII")]
                    + [la["912"], la["228"], b["Gamma_HI"], b["Gamma_HeII"], lb["912"], p19(z, 1), p19(z, 5)])
    return table(
        "Ultraviolet background",
        "How fast the light between galaxies ionizes and heats an atom, and how far that light travels. "
        "Computed from the measured galaxies and quasars (escape fraction 0.2) unless the name says otherwise.",
        [("z", "", "Redshift"), ("age_gyr", "Gyr", "Age of the universe in billions of years"),
         ("gamma_hi", "1/s", "Photoionizations per second per neutral hydrogen atom"),
         ("heat_hi", "eV/s", "Heating per neutral hydrogen atom"),
         ("gamma_hei", "1/s", "Photoionizations per second per neutral helium atom"),
         ("heat_hei", "eV/s", "Heating per neutral helium atom"),
         ("gamma_heii", "1/s", "Photoionizations per second per singly ionized helium ion"),
         ("heat_heii", "eV/s", "Heating per singly ionized helium ion"),
         ("free_path_912_mpc", "proper Mpc", "Mean free path of photons that just ionize hydrogen (912 A)"),
         ("free_path_228_mpc", "proper Mpc", "Mean free path of photons that just ionize He II (228 A)"),
         ("gamma_hi_fit", "1/s", "gamma_hi with the fitted escape fraction"),
         ("gamma_heii_fit", "1/s", "gamma_heii with the fitted escape fraction"),
         ("free_path_912_fit_mpc", "proper Mpc", "free_path_912_mpc with the fitted escape fraction"),
         ("gamma_hi_published", "1/s", "Puchwein et al. 2019, Table D1; blank above z = 15.1"),
         ("gamma_heii_published", "1/s", "Puchwein et al. 2019, Table D1; blank above z = 15.1")],
        rows, "UV_BACKGROUND.md")


def forest_fit(m, zs):
    from .rate_shape_check import lyman_limit_systems
    src = m.forest.src

    def half(z):
        return (lyman_limit_systems(m.uv_forest.abs, z, 0.5) - lyman_limit_systems(m.uv_forest.abs, z, 2.0)
                if 2.0 <= z <= 6.0 else None)
    rows = []
    for z in zs:
        r, path = m.uv_forest.rates(z), m.uv_forest.mean_free_path(z)
        rows.append([z, m.age(z) / (1e9 * YEAR_S), r["Gamma_HI"], r["Gamma_HeII"], *m.light.get(z, (None, None)),
                     path["912"], path["228"],
                     m.uv_forest.path_at_depth_one(z, neutral=True) if 2.0 <= z <= PATH_Z else None,
                     m.uv.path_at_depth_one(z) if 2.0 <= z <= PATH_Z else None,
                     *(lyman_limit_systems(u.abs, z) if 2.0 <= z <= 6.0 else None for u in (m.uv_forest, m.uv)),
                     half(z), src.n_dot_galaxies(z) / 1e51, src.n_dot_quasars(z) / 1e51, src.escape(z),
                     m.forest.x_HI(z), m.before.x_HI(z), m.forest.Q_HeIII(z), m.helium_before.Q_HeIII(z)])
    unit = "1e51 photons/s/Mpc^3"
    return table(
        "Galaxies and quasars fitted to both forests",
        f"The measured galaxies and quasars with less of their light escaping, fitted to {m.points} measurements of "
        "hydrogen, helium, the optical depth, quasars, the gas temperature and the clouds that absorb their light. Hydrogen "
        "and helium are ionized by the light that they absorb, in patches and bubbles with the sizes of simulated boxes.",
        [("z", "", "Redshift"), ("age_gyr", "Gyr", "Age of the universe in billions of years"),
         ("gamma_hi", "1/s", "Photoionizations per second per neutral hydrogen atom"),
         ("gamma_heii", "1/s", "Photoionizations per second per singly ionized helium ion, on average in the bubbles "
          "that quasars have made"),
         ("gamma_heii_average", "1/s", "The same averaged over all space, with none where no quasar's light has "
          "reached; z = 2.2 to 4"),
         ("gamma_heii_typical", "1/s", "The same for the light that a typical line of sight sees, from z = 2.2 on; "
          "blank where it meets none"),
         ("free_path_912_mpc", "proper Mpc", "Mean free path of photons that just ionize hydrogen (912 A)"),
         ("free_path_228_mpc", "proper Mpc", "Mean free path of photons that just ionize He II (228 A), in the bubbles"),
         ("light_path_mpc", "proper Mpc", "How far light from a quasar gets before 1/e of it is left, at 912 A by then, "
          "with the last neutral gas in its way; z = 2 to 6"),
         ("light_path_published_absorbers_mpc", "proper Mpc", "The same with the absorbers of Puchwein et al. 2019, "
          "and without neutral gas"),
         ("clouds", "per unit redshift", "Gas clouds on a line of sight that let less than 1/e^2 of the light at 912 A "
          "through; z = 2 to 6"),
         ("clouds_published_absorbers", "per unit redshift", "The same with the absorbers of Puchwein et al. 2019"),
         ("half_opaque_clouds", "per unit redshift", "Gas clouds that let between 1/e^2 and 1/e^0.5 of it through; z = 2 to 6"),
         ("galaxies", unit, "Ionizing photons that leave galaxies"), ("quasars", unit, "Ionizing photons that leave quasars"),
         ("escape_fraction_galaxies", "fraction", "Fitted share of galaxies' ionizing light that escapes"),
         ("neutral", "fraction", "Volume not yet ionized"),
         ("neutral_before", "fraction", "The same in the fit of PHOTON_COUNT.md, where all patches of neutral "
          "gas have one size"),
         ("helium_doubly_ionized", "fraction", "Share of helium that has lost both electrons"),
         ("helium_before", "fraction", "The same in the fit of GAS_MIX.md, which gave helium the light that gas "
          "clouds take")],
        rows, REPORT)


def cloud_sizes(m):
    from .gas_cloud_check import _dx_dz
    path = _dx_dz(SIZE_Z)                              # absorption distance per unit redshift
    rows = []
    for log_n in steps((12, 21, 0.1)):
        p, q = (10 ** a.log_f(log_n, SIZE_Z) / path for a in (m.uv.abs, m.uv_forest.abs))
        rows.append([log_n, blocked(log_n), p, q, q / p])
    unit = "cm2"
    return table(
        f"Gas clouds by size at redshift {SIZE_Z:g}",
        "Clouds on a line of sight per hydrogen column density and per absorption distance: the published "
        "distribution and the one of the fit.",
        [("log_atoms", "log10 of 1/cm2", "Neutral hydrogen atoms along the line of sight through a cloud"),
         ("light_blocked", "", "Share of the light at 912 A that one such cloud stops"),
         ("frequency_published", unit, "Puchwein et al. 2019"), ("frequency", unit, "The fit"),
         ("times_published", "", "The fit over the published distribution")], rows, REPORT)


def temperature(m, zs, a, b, c):
    rows = []
    for z, ra, rb, rc in zip(zs, a["rows"], b["rows"], c["rows"]):
        rows.append([z, m.age(z) / (1e9 * YEAR_S), ra["T0"], ra["gamma"], rb["T0"], rb["gamma"],
                     rc["T0"], rc["gamma"], m.p.T_cmb_K * (1.0 + z)])
    return table(
        "Gas temperature after reionization",
        "Temperature of gas at the average density, and the slope gamma of temperature against density "
        "(T = T0 times density to the power gamma - 1).",
        [("z", "", "Redshift"), ("age_gyr", "Gyr", "Age of the universe in billions of years"),
         ("t0_published_uv_K", "K", "Temperature with the published Puchwein et al. 2019 background"),
         ("gamma_published_uv", "", "Slope with that background"),
         ("t0_sources_uv_K", "K", "Temperature with the background computed from measured sources"),
         ("gamma_sources_uv", "", "Slope with that background"),
         ("t0_forest_fit_uv_K", "K", "Temperature with the background of the sources fitted to both forests"),
         ("gamma_forest_fit_uv", "", "Slope with that background"),
         ("light_temperature_K", "K", "Temperature of the cosmic microwave background")], rows, "IGM.md")


def thermal_history(m, gas):
    """Light and gas temperature from one second to today, joined from three solvers."""
    b, r = m.bbn, m.rec
    full = 1.0 + 2.0 * r.fHe
    rows = []
    T0 = m.p.T_cmb_K
    z_end = b.T_END * KELVIN_PER_MEV / T0 - 1.0
    T1 = 1.0                                             # MeV, just before one second
    n = 60
    for i in range(n + 1):
        T = min(max(T1 * (b.T_END / T1) ** (i / n), b.T_END), T1)
        K = T * KELVIN_PER_MEV
        rows.append([b.time(T), None, K, K, None, "nucleosynthesis"])
    n = 40
    for i in range(1, n):
        z = math.exp(math.log1p(z_end) + (math.log1p(1e4) - math.log1p(z_end)) * i / n) - 1.0
        rows.append([m.age(z), z, T0 * (1 + z), T0 * (1 + z), full, "expansion"])
    grid = steps((20, 100, 4), (100, 600, 20), (600, 1600, 20), (1600, 3000, 100), (3000, 10000, 500))
    for z in reversed(grid):
        s = r.state(z)
        rows.append([m.age(z), z, s["T_cmb"], s["T_m"], s["x_e"], "recombination"])
    for z in reversed(steps((0, 16, 0.1), (16, 19.5, 0.5))):
        s = gas.state(z)
        rows.append([m.age(z), z, T0 * (1 + z), s["T"], s["x_e"], "gas parcel"])
    return table(
        "Temperature of the light and the gas, one second to today",
        "Joined from the nucleosynthesis solver (to 1 keV), the expansion alone (to z = 10,000), the "
        "recombination solver (to z = 20) and the gas parcel in the published ultraviolet background.",
        [("time_s", "s", "Age of the universe"),
         ("z", "", "Redshift; blank while electrons and positrons still annihilate"),
         ("light_temperature_K", "K", "Temperature of the light"),
         ("gas_temperature_K", "K", "Temperature of the ordinary matter, at average density"),
         ("electrons_per_hydrogen", "", "Free electrons per hydrogen nucleus; blank during nucleosynthesis"),
         ("from", "", "Solver that gave the row")], rows, "README.md")


# ---------------------------------------------------------------------------
# measurements and comparisons, copied from the stored records
# ---------------------------------------------------------------------------
def short(source):
    """'Hiss, Walther, Hennawi et al. 2018, doi:...' -> 'Hiss et al. 2018'."""
    m = re.match(r"\s*([^,&]+?)(,| &| et al\.).*?(\d{4})", source)
    if not m:
        raise ValueError(f"Unreadable source {source}")
    names = source[:source.index(m[3])]
    two = re.match(r"\s*([^,&]+?) & ([^,&]+?) $", names)
    return f"{two[1]} & {two[2]} {m[3]}" if two else f"{m[1]} et al. {m[3]}"


def seen(q):
    """The rate of He II in the light of a typical line of sight, None where it meets none. The
    fit gives it 3% of the mean light then."""
    return q["typical"] if q["typical"] > 0.0301 * q["mean"] else None


def slices(drawn, share):
    """Rows (percent, z, row, first cell, end) of the marked cells in the planes of a box."""
    out = []
    for q in drawn["planes"]:
        for i, row in enumerate(q["rows"]):
            cells = format(int(row, 16), f"0{drawn['cells']}b")
            out += [[round(100 * q[share], 1), round(q["z"], 1), i, r.start(), r.end()] for r in re.finditer("1+", cells)]
    return out


def measurements(rec):
    light = []
    d = rec["bbn"]["data"]
    ten = {"Y_p_bbn": ("helium-4", "share of mass"), "D_H": ("deuterium", "per hydrogen"),
           "He3_H": ("helium-3", "per hydrogen"), "Li7_H": ("lithium-7", "per hydrogen")}
    for k, (name, unit) in ten.items():
        r, o = d[k], d[k]["observed"]
        s = math.sqrt(sum(r[e] ** 2 for e in ("sigma_tau_n", "sigma_d_rates", "sigma_omega_b")))
        light.append([name, unit, r["ours"], s, o["value"], o.get("sigma", o.get("sigma_high")),
                      o.get("sigma", o.get("sigma_low")), bool(o.get("upper_bound")), o["source"]])
    light = table("Light elements: computed and measured", "Primordial abundances at Planck's baryon density.",
                  [("element", "", "Nucleus"), ("unit", "", "What the numbers count"),
                   ("computed", "", "This project's value"), ("computed_error", "", "One sigma from the inputs varied"),
                   ("measured", "", "Measured value"), ("error_up", "", "One sigma upward"),
                   ("error_down", "", "One sigma downward"), ("upper_limit", "", "True where only an upper limit is measured"),
                   ("source", "", "Paper")], light, "BBN.md")
    scales = []
    for k, v in rec["recombination"]["planck2018"][rec["recombination"]["parameter_set"]]["values"].items():
        unit = "Mpc" if k.endswith("Mpc") else "100 x radians" if k == "theta_star_100" else ""
        scales.append([SCALES[k], unit, v["ours"], v["planck"], v["sigma"], v["pull"], PLANCK])
    scales = table("Scales of the released light: computed and measured",
                   "At Planck 2018's mean parameters (TT,TE,EE+lowE+lensing+BAO).",
                   [("quantity", "", "Scale"), ("unit", "", "Unit of the numbers"), ("computed", "", "This project's value"),
                    ("measured", "", "Planck 2018's value"), ("error", "", "One sigma"),
                    ("pull", "sigma", "Computed minus measured, in errors"), ("source", "", "Reference")],
                   scales, "RECOMBINATION.md")
    neutral = []
    for r in rec["reionization"]["neutral_fraction"]["rows"]:
        neutral.append([r["z"], r["value"], r["plus"], r["minus"], bool(r.get("upper_limit")),
                        r["fit"].replace(" ", "+"), short(r["source"]), r["method"], r["source"]])
    neutral = table("Measured neutral hydrogen",
                    "Sets A and B analyse the same two quasars differently. They are alternatives and are never combined.",
                    [("z", "", "Redshift"), ("neutral", "fraction", "Neutral share of hydrogen"),
                     ("error_up", "fraction", "One sigma upward"), ("error_down", "fraction", "One sigma downward; blank for limits"),
                     ("upper_limit", "", "True for an upper limit"), ("set", "", "Set A, B or both"),
                     ("paper", "", "Short name"), ("method", "", "How it was measured"), ("source", "", "Reference")],
                    neutral, "REIONIZATION.md")
    ph = []
    for s in rec["ionizing_sources"]["fiducial"]["emissivity"].values():
        for r in s["rows"]:
            v = 10 ** r["log"]
            ph.append([r["z"], v, 10 ** (r["log"] + r["plus"]) - v, v - 10 ** (r["log"] - r["minus"]),
                       short(s["source"]), s["source"]])
    err = [("error_up", "same", "One sigma upward"), ("error_down", "same", "One sigma downward"),
           ("paper", "", "Short name"), ("source", "", "Reference")]
    ph = table("Measured ionizing photons", "Inferred from the Lyman-alpha forest and the mean free path.",
               [("z", "", "Redshift"), ("photons", "1e51 photons/s/Mpc^3", "Ionizing photons per comoving volume")] + err,
               ph, "IONIZING_SOURCES.md")
    uv = rec["uv_background"]["fiducial"]["data"]
    ga, fp = [], []
    for s in uv["Gamma_HI"].values():
        for r in s["rows"]:
            if "log_gamma12" in r:
                v = 10 ** r["log_gamma12"]
                up, down = 10 ** (r["log_gamma12"] + r["plus"]) - v, v - 10 ** (r["log_gamma12"] - r["minus"])
            else:
                v, up, down = r["gamma12"], r["plus"], r["minus"]
            ga.append([r["z"], v * 1e-12, up * 1e-12, down * 1e-12, short(s["source"]), s["source"]])
    ga += rederived_rates(rec)
    for s in uv["mean_free_path"].values():
        for r in s["rows"]:
            fp.append([r["z"], r["mfp_pmpc"], r.get("plus", r.get("sigma")), r.get("minus", r.get("sigma")),
                       short(s["source"]), s["source"]])
    ga = table("Measured photoionization rates",
               "From the Lyman-alpha forest. The seven rates of Becker & Bolton 2013 are given twice: as published, "
               "and worked out again here with newer absorption measurements. Those of Davies et al. 2024 and the "
               "last two of the seven are for the gas temperature of the fit, which the published ones are not.",
               [("z", "", "Redshift"), ("gamma_hi", "1/s", "Photoionizations per second per hydrogen atom")] + err,
               ga, "UV_BACKGROUND.md")
    he = []
    for name, (d, source) in helium_rates(rec).items():
        for z0, z1, v, up, down in d["rates"]:
            he.append([0.5 * (z0 + z1), z0, z1, v * 1e-15, up * 1e-15, down * 1e-15, False, short(source), source])
        for z0, z1, v in d["limits"]:
            he.append([0.5 * (z0 + z1), z0, z1, v * 1e-15, None, None, True, short(source), source])
        moved = rec[FITTED]["final"]["forest"][name]["rows"]
        for r, (z0, z1, *_) in zip(moved, [*d["rates"], *d["limits"]], strict=True):
            f, limit = 1e-15 * 10 ** r["move"], r["kind"] == "limits"
            up, down = (None, None) if limit else (e * f for e in r["errors"])
            he.append([0.5 * (z0 + z1), z0, z1, r["published"] * f, up, down, limit, short(source) + FOR_GAS,
                       source + FOR_GAS + ", as in " + END_REPORT])
    he = table("Measured helium photoionization rates",
               "From the helium Lyman-alpha forest. The errors are statistical. Worseck et al. 2019 put the error "
               "from the unknown gas temperature at +0.1 and -0.2 in the logarithm. Each study is given twice: as "
               "published, and for the gas temperature of the fit.",
               [("z", "", "Redshift, middle of the bin"), ("z_low", "", "Start of the bin"), ("z_high", "", "End of the bin"),
                ("gamma_heii", "1/s", "Photoionizations per second per singly ionized helium ion"),
                ("error_up", "1/s", "One sigma upward; blank for limits"),
                ("error_down", "1/s", "One sigma downward; blank for limits"),
                ("upper_limit", "", "True for an upper limit"), ("paper", "", "Short name"), ("source", "", "Reference")],
               he, "HELIUM_FIT.md")
    left, source = [], helium_rates(rec)["gaikwad2025"][1]
    for r in rec[FITTED]["final"]["left"]:
        limit = "above" in r
        left.append([r["z"], r["above" if limit else "value"], r.get("plus"), r.get("minus"), limit, short(source), source])
    for r in rec[SPECTRA]["scan"]["allowed"]["past"]:
        r = dict(r["as_given"], z=r["z"])
        lo, hi, beyond = r["1"][:3]                      # beyond: with less light than in any box, even more may be left
        left.append([r["z"], *((lo, None, None) if beyond else (r["best"], hi - r["best"], r["best"] - lo)), beyond, READ_AGAIN,
                     READ_AGAIN + ", validation/helium_spectra_check.py"])
    left = table("Measured share of helium that quasars have not finished",
                 "Share of helium that still has one electron, from the helium Lyman-alpha forest. The same spectra are read "
                 "twice: by a published study, whose light comes from many steady sources, and by this project, whose light comes from "
                 "few bright quasars in bubbles and is as strong as these give it. The study gives a share of space and this project a "
                 "share of the atoms.",
                 [("z", "", "Redshift"), ("left", "fraction", "Helium with one electron left"),
                  ("error_up", "fraction", "One sigma upward; blank for limits"),
                  ("error_down", "fraction", "One sigma downward; blank for limits"),
                  ("lower_limit", "", "True for a lower limit")] + err[2:], left, SPECTRA_REPORT)
    fp = table("Measured mean free paths", "Scaled to this project's expansion rate.",
               [("z", "", "Redshift"), ("free_path_912_mpc", "proper Mpc", "Mean free path at 912 A")] + err,
               fp, "UV_BACKGROUND.md")
    lp = [[z, v, e, e, True, "Gao et al. 2025", GAO] for z, _, v, e, _, _ in rec["rate_shape"]["data"]["gao2025"]]
    lp += [[z, v, up, down, False, who, f"{who}, as listed in {GAO}, Table 3" if z < 5.0 or "Zhu" not in who else ZHU]
           for z, v, up, down, who in rec["rate_shape"]["data"]["other_paths"]]
    lp += [[z, v, up, down, True, short(GAIKWAD2026), GAIKWAD2026] for z, v, up, down in rec["early_path"]["data"]["paths"]]
    lp = table("Measured paths of ionizing light",
               "How far light from quasars gets before 1/e of it is left, from the average of many quasar "
               "spectra. In the authors' cosmology: h = 0.7, matter 0.3, or for Gaikwad et al. 2026 h = 0.678, matter "
               "0.308. They and Zhu et al. 2023 measured the same quasars, so only the newer values are in the fit.",
               [("z", "", "Redshift of the quasars"), ("light_path_mpc", "proper Mpc", "Path at 912 A")] + err[:2]
               + [("fitted", "", "True for the points the fit was tuned to")] + err[2:], lp, PATHS)
    last = [[z, v, s, None, True, False, True, short(DAVIES2025), DAVIES2025]
            for z, v, s in rec["early_path"]["data"]["neutral"]]
    spina = rec[FITTED]["models"][BEST]["early"]["neutral"]["spina2024"]
    last += [[spina["z"], spina["value"], spina["sigma"], spina["sigma"], False, False, False, short(SPINA), SPINA],
             [spina["z_limit"], spina["below"], None, None, True, False, False, short(SPINA), SPINA]]
    for r in rec[FITTED]["limits"]:
        if r["kind"] != "value":
            most, source = r["kind"] == "at most", ZHU_GAPS[r["source"]]
            last.append([r["z"], r["value"], *((r["sigma"], None) if most else (None, r["sigma"])), most, not most,
                         False, short(source), source])
    last = table("The last neutral gas",
                 "Share of space that is still neutral near the end of hydrogen reionization, from dark stretches in "
                 "the spectra of quasars and from the light missing next to them. The studies share many quasars.",
                 [("z", "", "Redshift"), ("neutral", "fraction", "Share of space that is neutral"),
                  ("error_up", "fraction", "One sigma upward; blank for a limit that has none"),
                  ("error_down", "fraction", "One sigma downward; blank for upper limits"),
                  ("upper_limit", "", "True for an upper limit"), ("lower_limit", "", "True for a lower limit"),
                  ("fitted", "", "True for the points the fit was tuned to")] + err[2:], last, PATCHES)
    drawn = rec[FITTED]["box"]["planes"]
    width = drawn["size"] / drawn["cells"]
    spans = table("Where the last neutral gas is",
                  f"One plane through a simulated box of {drawn['size']:g} Mpc at four times. It is one cell thick, "
                  f"and a cell is {width:g} Mpc wide. Each row is a run of neutral cells in it. An example with the "
                  "fitted sources, not a map of the real sky.",
                  [("neutral_percent", "%", "Neutral share of space in the box"), ("z", "", "Redshift"),
                   ("row", "cells", "Row of the plane"), ("from_cell", "cells", "Where the neutral gas starts"),
                   ("to_cell", "cells", "Where it ends")], slices(drawn, "neutral"), PATCHES)
    drawn = rec[SPECTRA]["planes"]
    width = drawn["size"] / drawn["cells"]
    bubbles = table("Where helium still waits for a quasar",
                    f"One plane through a simulated box of {drawn['size']:g} Mpc at four times. It is one cell thick, "
                    f"and a cell is {width:.3g} Mpc wide. Each row is a run of cells in it that no quasar's light "
                    "between 54.4 and 150 eV has reached. An example with the quasars of the fit before, not a map of "
                    "the real sky.",
                    [("waiting_percent", "%", "Share of space in the box that this light has not reached"),
                     ("z", "", "Redshift"), ("row", "cells", "Row of the plane"), ("from_cell", "cells", "Where the run starts"),
                     ("to_cell", "cells", "Where it ends")], slices(drawn, "outside"), SPECTRA_REPORT)
    cl = [[z, v, up, down, True, short(CLOUD_SOURCES[who]), CLOUD_SOURCES[who]]
          for z, v, up, down, who in rec["gas_cloud"]["data"]["counts"]]
    cl += [[z, v, up, down, False, short(source), source] for z, v, up, down in rec["gas_cloud"]["data"]["low_counts"]
           for source in [CLOUD_SOURCES["HST" if z > 1.6 else "HST low"]]]
    cl = table("Counted gas clouds",
               "Lyman-limit systems: clouds that let less than 1/e^2 of the light at 912 A through, counted in the "
               "spectra of quasars. The six points of 2010 share a further error of about 15%.",
               [("z", "", "Redshift of the clouds"), ("clouds", "per unit redshift", "Number on a line of sight")] + err[:2]
               + [("fitted", "", "True for the points the fit was tuned to")] + err[2:], sorted(cl), "GAS_CLOUDS.md")
    sizes = []
    for name, source in (("rudie2013", RUDIE), ("kim2013", KIM2013)):
        d, p = (rec["small_cloud"][k]["lines"][name] for k in ("previous_absorbers", "published_absorbers"))
        for r, q in zip(d["rows"], p["rows"], strict=True):
            lo, hi = r["log_n"]
            v = 10 ** (r["value"] - q["model"])
            sizes.append([0.5 * (lo + hi), lo, hi, blocked(0.5 * (lo + hi)), d["z"], 10 ** r["value"], v,
                          v * (10 ** r["plus"] - 1), v * (1 - 10 ** -r["minus"]), short(source), source])
    sizes = table("Clouds counted by size",
                  "Lines counted one by one in the spectra of quasars at redshift 2.3 to 2.4, by their number of "
                  "hydrogen atoms. The fit was tuned to these points.",
                  [("log_atoms", "log10 of 1/cm2", "Middle of the bin"), ("log_atoms_low", "log10 of 1/cm2", "Start of the bin"),
                   ("log_atoms_high", "log10 of 1/cm2", "End of the bin"),
                   ("light_blocked", "", "Share of the light at 912 A that one such cloud stops"),
                   ("z", "", "Mean redshift"), ("frequency", "cm2", "Clouds per column density and absorption distance"),
                   ("times_published", "", "Number of clouds over that of the published distribution"),
                   ("error_up", "", "One sigma upward, for times_published"),
                   ("error_down", "", "One sigma downward, for times_published"),
                   ("paper", "", "Short name"), ("source", "", "Reference")], sorted(sizes), SIZES)
    every = [rec["small_cloud"][k]["mean_absorption"] for k in ("published_absorbers", "previous_absorbers")]
    every.append(rec[FITTED]["models"][BEST]["sizes"]["mean_absorption"])
    share = lambda tau: -math.expm1(-tau)
    lost = [[z, share(t), share(t + e) - share(t), share(t) - share(t - e), *map(share, m), "Turner et al. 2024", TURNER]
            for z, t, e, *m in zip(every[0]["z"], every[0]["measured"], every[0]["sigma"],
                                   *(a["models"][WIDTH]["tau"] for a in every), strict=True)]
    lost = table("Light absorbed in the forest",
                 "Mean share of a quasar's light that hydrogen absorbs at its Lyman-alpha color. The number of clouds "
                 f"was not tuned to it. The computed values put clouds with a line width of {WIDTH} km/s at random places.",
                 [("z", "", "Redshift of the hydrogen"), ("absorbed", "fraction", "Measured share"),
                  ("error_up", "fraction", "One sigma upward"), ("error_down", "fraction", "One sigma downward"),
                  ("published_absorbers", "fraction", "Computed with the absorbers of Puchwein et al. 2019"),
                  ("two_groups", "fraction", "Computed with the clouds of the earlier fit in GAS_CLOUDS.md"),
                  ("fitted", "fraction", "Computed with the clouds of the fit"),
                  ("paper", "", "Short name"), ("source", "", "Reference")], lost, SIZES)
    early, half = rec["early_cloud"], rec[FITTED]["models"][BEST]["sizes"]["half_opaque"]
    drawn = early["drawn"]["half_opaque"]
    about = "Clouds with an optical depth between 0.5 and 2 at 912 A, which stop 39 to 86% of that light. "
    middle = table("Half-opaque clouds through time, three laws",
                   about + "Each law was fitted to the paths of light, the counts of thick clouds and the clouds "
                   "counted by size at redshift 2 to 3.4.",
                   [("z", "", "Redshift of the clouds"),
                    ("growing", "per unit redshift", "Growing in number like the published distribution"),
                    ("steady", "per unit redshift", "A steady number for each step of 1 in redshift"),
                    ("free", "per unit redshift", "A free power of 1 + z")],
                   [list(r) for r in zip(early["drawn"]["z"], *(drawn[n] for n in (
                       "published evolution", "steady per unit redshift", "free power law")), strict=True)], EARLY)
    mid = [[half["z"], half["value"], half["plus"], half["minus"], False, short(CLOUD_SOURCES["HST"]), CLOUD_SOURCES["HST"]]]
    for s in early["steps"]:
        lo, hi = (s["half_opaque_68"][k] for k in ("lower", "upper"))
        if not s["interval_68"]["lower"]["closed"]:
            lo = 0.0                                   # none at all is allowed too
        mid.append([s["z"], s["half_opaque"], hi - s["half_opaque"], s["half_opaque"] - lo, True, ESTIMATE,
                    "validation/early_cloud_check.py, with the number free at five redshifts"])
    mid = table("Half-opaque clouds through time",
                about + "One count, and five estimates from the paths of light and the other clouds.",
                [("z", "", "Redshift of the clouds"), ("clouds", "per unit redshift", "Number on a line of sight")] + err[:2]
                + [("estimate", "", "True for the estimates, false for the count")] + err[2:], mid, EARLY)
    te = []
    for s in rec["igm"]["temperature_data"].values():
        for r in s["rows"]:
            te.append([r["z"], r["T0"], r["T0_plus"], r["T0_minus"], r["gamma"], r["gamma_plus"],
                       r["gamma_minus"], short(s["source"]), s["method"], s["source"]])
    te = table("Measured gas temperatures", "From the Lyman-alpha forest, at average density.",
               [("z", "", "Redshift"), ("t0_K", "K", "Temperature"), ("t0_error_up_K", "K", "One sigma upward"),
                ("t0_error_down_K", "K", "One sigma downward"), ("gamma", "", "Slope of temperature against density"),
                ("gamma_error_up", "", "One sigma upward"), ("gamma_error_down", "", "One sigma downward"),
                ("paper", "", "Short name"), ("method", "", "How it was measured"), ("source", "", "Reference")],
               te, "IGM.md")
    return dict(light_elements=light, planck_scales=scales, neutral_fraction_measured=neutral, ionizing_photons_measured=ph,
                uv_background_measured=ga, helium_rate_measured=he, helium_left_measured=left, free_path_measured=fp,
                light_path_measured=lp, late_neutral_measured=last, neutral_islands=spans, quasar_bubbles=bubbles,
                gas_clouds_measured=cl, cloud_sizes_measured=sizes, forest_absorption=lost, middle_clouds=middle,
                middle_clouds_measured=mid, gas_temperature_measured=te, **gas_patches(rec), **helium_light(rec))


READ_AGAIN = "Same spectra, read with quasar bubbles"
PRINTED = "paths longer in dense gas"                 # of the record's stand-ins, the one with the sign that the study prints
HUBBLE = {2016: "Worseck, Prochaska, Hennawi & McQuinn 2016, ApJ 825, 144, arXiv:1405.7405, table of measured depths",
          2019: "Worseck, Davies, Hennawi & Prochaska 2019, doi:10.3847/1538-4357/ab0fa1, arXiv:1808.05247, table of measured depths"}


def helium_light(rec):
    """The light that gets through the helium, measured and in the box of the fit before, and what
    the published way to read it makes of light whose helium is known."""
    r, rows = rec[SPECTRA], []
    for q in sorted(r["depths"], key=lambda q: (q["z"], q["quasar"])):
        v, limit = math.exp(-q["depth"]), q["up"] is None
        rows.append([q["z"], v, None if limit else math.exp(q["down"] - q["depth"]) - v,
                     None if limit else v - math.exp(-q["up"] - q["depth"]), limit, q["quasar"],
                     short(HUBBLE[q["paper"]]), HUBBLE[q["paper"]]])
    measured = table("Measured light that gets through the helium",
                     "Share of a quasar's light that passes helium with one electron at 304 A, on average over steps of 0.04 in "
                     "redshift, one by one from the spectra that Hubble took of 24 quasars.",
                     [("z", "", "Redshift of the helium"), ("through", "fraction", "Share of the light that gets through"),
                      ("error_up", "fraction", "One sigma upward; blank for limits"),
                      ("error_down", "fraction", "One sigma downward; blank for limits"),
                      ("upper_limit", "", "True where the spectrum shows no light. The share is then one sigma of its noise"),
                      ("quasar", "", "Name of the quasar"), ("paper", "", "Short name"), ("source", "", "Reference")], rows, SPECTRA_REPORT)
    drawn = table("Light that gets through the helium in simulated boxes",
                  "The same share for lines through boxes with the quasars of the fit before, whose numbers are nearly the same, "
                  "before any noise. Two thirds of the lines lie between low and high.",
                  [("z", "", "Redshift of the helium"), ("lowest", "fraction", "2.5% of the lines have less"),
                   ("low", "fraction", "16% of the lines have less"), ("middle", "fraction", "Half of the lines have less"),
                   ("high", "fraction", "16% of the lines have more"), ("highest", "fraction", "2.5% of the lines have more")],
                  [[q["z"], *q["below"]] for q in r["through"]], SPECTRA_REPORT)
    known = table("What the published way to read the helium makes of spectra whose answer is known",
                  "Mock spectra from the same simulated boxes, with the noise and the number of the measured ones, read by a "
                  "stand-in for the model of Gaikwad et al. 2025. Its light comes from many steady sources. It reads them twice: "
                  "with light that gets less far in dense gas (read), and with light that gets farther there, as the paper prints it "
                  "(printed). Two thirds of the readings lie between low and high.",
                  [("z", "", "Redshift, middle of the bin"), ("left", "fraction", "Helium with one electron left in the boxes"),
                   *((f"{name}_{k}", "fraction", text) for name in ("read", "printed") for k, text in (
                       ("low", "16% of the readings are lower"), ("middle", "Half of the readings are lower"),
                       ("high", "16% of the readings are higher"), ("measured", "What it reads from the measured spectra"))),
                   ("published", "fraction", "What Gaikwad et al. 2025 give, or their lower limit")],
                  [[q["z"], q["truth"], *(v for k in (q, w) for v in (*k["best"], k["measured"]["left"][0])), p.get("value", p.get("above"))]
                   for q, w, p in zip(r["study"]["study"], r["study"][PRINTED], sorted(r["final"]["left"], key=lambda q: q["z"]),
                                      strict=True)], SPECTRA_REPORT)
    return dict(helium_light_measured=measured, helium_light=drawn, helium_reading=known)


HOTTER = (8000, 10000, 12000, 14000, 16000)           # K, where the map of the gas changes color
FRONT_Z = (5.4, 7.0, 9.0)                             # where the page quotes the heat that light leaves: late, midway, early


def gas_patches(rec):
    """The gas of the fit, patch by patch: its temperature through time, and
    where the box of the dates has it warm."""
    gas = rec[FITTED]["gas"]
    rows = [[q["z"], q["T0"], q["spread"][0], q["spread"][2], q["gamma"]] for q in gas["rows"]]
    curve = table("Gas temperature, patch by patch",
                  "Gas at average density in the fit. Every patch of space is heated when the fit ionizes it and cools "
                  "from then on. In between only photons above 150 eV reach its helium, until a quasar's own bubble does.",
                  [("z", "", "Redshift"), ("t0_K", "K", "Temperature, the mean of its logarithm over space"),
                   ("t0_low_K", "K", "16% of the gas is cooler"), ("t0_high_K", "K", "16% of the gas is hotter"),
                   ("gamma", "", "Slope of temperature against density")], sorted(rows), REPORT)
    plane, left, runs = rec[MIX]["dates_box"]["main"]["plane"], gas["by_date"], []
    n = len(plane["rows"])

    def floor(date, z):
        """The largest of HOTTER that gas ionized at that date still exceeds at z."""
        d, T = left["date"], left["T0"][z]
        i = min(max(sum(v <= date for v in d) - 1, 0), len(d) - 2)
        w = min(max((date - d[i]) / (d[i + 1] - d[i]), 0.0), 1.0)
        return max([0] + [h for h in HOTTER if T[i] + w * (T[i + 1] - T[i]) >= h])
    for i, row in enumerate(plane["rows"]):
        cells = [plane["z0"] + plane["step"] * int(row[k:k + 2], 16) for k in range(0, 2 * n, 2)]
        cells, start = [(floor(q, "5"), floor(q, "4.2")) for q in cells], 0
        for k in range(1, n + 1):
            if k == n or cells[k] != cells[start]:
                runs.append([i, start, k, *cells[start]])
                start = k
    where = table("Where the gas is still warm",
                  f"The middle plane of a simulated box of {plane['size']:g} Mpc. A cell is {plane['size'] / n:g} Mpc "
                  "wide. Each row is a run of cells whose gas, taken at average density, lies in the same range of "
                  f"temperature at two times. The ranges start at 0 and at {', '.join(map(str, HOTTER[:-1]))} and "
                  f"{HOTTER[-1]} K. An example with the sources of an earlier fit, not a map of the real sky.",
                  [("row", "cells", "Row of the plane"), ("from_cell", "cells", "Where the run starts"),
                   ("to_cell", "cells", "Where it ends"), ("above_z5_K", "K", "Start of the range at redshift 5"),
                   ("above_z4p2_K", "K", "Start of the range at redshift 4.2")], runs, MIX_REPORT)
    return dict(front_heat=front_heat(rec), gas_by_patch=curve, gas_map=where)


def front_heat(rec):
    """What the light at the edges of ionized gas makes of its temperature."""
    r, assumed = rec[FITTED], 1e4 * rec[SPECTRA]["fit"]["x"]["front_temperature"]
    rows = [[q["z"], q["neutral"], q["mean"], q["edge"], q["slope"], q["T"], q["T"] * math.exp(-q["spread"]), q["T"] * math.exp(q["spread"]),
             assumed, r["factor"]["best"] * q["T"]] for q in r["final"]["heat"]]
    return table("How hot light leaves the gas",
                 "Temperature of gas just after hydrogen has lost its electrons, for the light of the fit at each time. The light "
                 "at the edges of ionized gas comes from simulated boxes. Two thirds of the gas lie between low and high.",
                 [("z", "", "Redshift"), ("neutral", "fraction", "Share of space that is still neutral"),
                  ("light_mean_km_s", "km/s", "Mean light in the ionized gas, as the speed with which it could move an edge"),
                  ("light_edge_km_s", "km/s", "The same light at the edges"),
                  ("light_slope", "", "Slope of the light there between 13.6 and 54.4 eV: photons per unit of frequency fall as nu to minus this"),
                  ("t_K", "K", "Calculated temperature, the mean of its logarithm"), ("t_low_K", "K", "16% of the gas is cooler"),
                  ("t_high_K", "K", "16% of the gas is hotter"), ("t_assumed_K", "K", "Assumed in earlier fits"),
                  ("t_preferred_K", "K", "What the measurements would like, if the fit may multiply the calculated one")], sorted(rows), REPORT)


CLOUD_SOURCES = {
    "HST": "O'Meara, Prochaska, Worseck et al. 2013, doi:10.1088/0004-637X/765/2/137, arXiv:1204.3093, Table 5, "
           "with the spectra of Ribaudo et al. 2011",
    "MagE": "Fumagalli, O'Meara, Prochaska & Worseck 2013, doi:10.1088/0004-637X/775/1/78, arXiv:1308.1101, Sect. 5.2",
    "SDSS": "Prochaska, O'Meara & Worseck 2010, doi:10.1088/0004-637X/718/1/392, arXiv:0912.0292, Table 4",
    "GMOS": "Crighton, Prochaska, Murphy et al. 2019, doi:10.1093/mnras/sty2762, arXiv:1810.10040, Table 4",
    "HST low": "Ribaudo, Lehner & Howk 2011, doi:10.1088/0004-637X/736/1/42, arXiv:1105.0659, Table 7"}
KIM = "Kim, Wakker, Nasir et al. 2021, doi:10.1093/mnras/staa3844, arXiv:2012.05861, Table 7"
RUDIE = ("Rudie, Steidel, Shapley & Pettini 2013, doi:10.1088/0004-637X/769/2/146, arXiv:1304.6719, as listed by "
         "Prochaska et al. 2014, arXiv:1310.0052, Table 1")
KIM2013 = ("Kim, Partl, Carswell & M\u00fcller 2013, doi:10.1051/0004-6361/201220042, arXiv:1302.6622, as listed by "
           "Prochaska et al. 2014, arXiv:1310.0052, Table 1")
TURNER = "Turner et al. 2024, doi:10.3847/1538-4357/ad8239, Table 3"
SONGAILA = "Songaila & Cowie 2010, doi:10.1088/0004-637X/721/2/1448, arXiv:1007.3262, Table 3"
REDERIVED = "Becker & Bolton 2013, with newer absorption"
FOR_GAS = ", for the fitted gas"
SAME_GAS = "Davies et al. 2024" + FOR_GAS
DAVIES2024 = "Davies, Bosman, Gaikwad et al. 2024, doi:10.3847/1538-4357/ad1d5d, arXiv:2312.08464, Fig. 6"
LATER = ("Becker et al. 2015, doi:10.1093/mnras/stu2646, Table 2, and Bosman et al. 2022, "
         "doi:10.1093/mnras/stac1046, Table 4")


def blocked(log_n):
    """Share of the light at 912 A that a cloud of 10^log_n atoms per cm2 stops."""
    return -math.expm1(-cross_section("HI", E_HI) * 10.0 ** log_n)


def rederived_rates(rec):
    """The measured rates as gas_mix_check fits them: Becker & Bolton's
    with newer optical depths, and those of Davies et al., both with the fitted
    gas above redshift 4.3."""
    r, out = rec[FITTED]["rates"], []

    def add(z, v, up, down, name, source):
        v *= 1e-12
        out.append([z, v, v * (10 ** up - 1), v * (1 - 10 ** -down), name, source])

    for z, v, s, plus, minus in zip(r["z"], r["measured"], r["sigma_dex"], r["shared_dex"]["plus"],
                                    r["shared_dex"]["minus"], strict=True):
        add(z, v, math.hypot(s, plus), math.hypot(s, minus), REDERIVED,
            "Becker & Bolton 2013, doi:10.1093/mnras/stt1610, Tables 1 and 2, with the optical depths of "
            + (TURNER if z < 4.2 else LATER + ", above redshift 4.5, and the fitted gas temperature"))
    e = r["early"]["davies2024"]
    for z, v, s in zip(e["z"], e["measured"], e["sigma_dex"], strict=True):
        add(z, v, s, s, SAME_GAS, DAVIES2024 + ", for the fitted gas temperature")
    return out


def helium_rates(rec):
    """Each set of measured He II rates [1e-15/s], with its reference."""
    old, new = rec["helium_fit"]["helium_data"], rec["quasar_light"]["data"]
    return dict(
        worseck2019=(old["worseck2019"], "Worseck, Davies, Hennawi & Prochaska 2019, doi:10.3847/1538-4357/ab0fa1, "
                                         "arXiv:1808.05247, Table 6"),
        makan2022=(old["makan2022"], "Makan, Worseck, Davies et al. 2022, doi:10.3847/1538-4357/ac524a, "
                                     "arXiv:2112.07691, Table 3"),
        gaikwad2025=(new["gaikwad2025"], "Gaikwad, Davies & Haehnelt 2025, doi:10.1088/1475-7516/2025/09/057, "
                                         "arXiv:2503.04893, Table 2"))


def rate_pulls(models, rates, systematic):
    """Pulls of log10 of the rates, with the errors helium_fit_check uses."""
    out = []
    for model, (_, _, v, up, down) in zip(models, rates, strict=True):
        d = math.log10(model / v)
        s = (math.hypot(math.log10(1.0 + up / v), systematic[0]) if d > 0
             else math.hypot(math.log10(1.0 - down / v), systematic[1]))
        out.append(d / s)
    return out


GAO = "Gao, Prochaska, Cai et al. 2025, doi:10.3847/2041-8213/adb48f, arXiv:2411.15838"
GAIKWAD2026 = "Gaikwad, Haehnelt, Bolton et al. 2026, arXiv:2612.02601"
DAVIES2025 = "Davies, Bosman, D'Odorico et al. 2025, doi:10.1093/mnras/staf1862, arXiv:2510.25829, Table 3"
SPINA = "Spina, Bosman, Davies et al. 2024, doi:10.1051/0004-6361/202450798, arXiv:2405.12273, abstract"
ZHU_GAPS = {
    "Zhu et al. 2022": "Zhu, Becker, Bosman et al. 2022, doi:10.3847/1538-4357/ac6e60, arXiv:2205.04569, Sect. 3.3",
    "Zhu et al. 2024": "Zhu, Becker, Bosman et al. 2024, doi:10.1093/mnrasl/slae061, arXiv:2405.12275, abstract"}
ZHU = "Zhu, Becker, Christenson et al. 2023, doi:10.3847/1538-4357/aceef4, arXiv:2308.04614"
PLANCK = "Planck 2018 VI, Table 2"
SCALES = dict(z_star="Redshift of last scattering", r_star_Mpc="Sound horizon at last scattering",
              theta_star_100="Acoustic angle", z_drag="Redshift of baryon drag", r_drag_Mpc="Sound horizon at drag")
FITTED_GAS = ("Boera2019", "Gaikwad2020")             # sets of temperatures that the fit used, with their
FITTED_LATER = "Gaikwad2021"                          # slopes, and the set of which it used no slopes
TOPICS = ("First minutes", "Reionization", "Ionizing photons",
          "Ultraviolet background", "Gas temperature")


def times(ratio):
    return f"{ratio:.2f} times the measured value on average"


def comparisons(rec):
    """The page's calculations against the measurements on it that they were not fitted to.

    Left out because they would agree by construction or count one measurement
    twice: the five scales of the microwave background, which are computed at
    Planck's own fitted parameters (planck_scales holds them), the baryon
    density from deuterium, the optical depths fitted to the neutral
    fractions, and for the sources fitted to the forests the photon numbers
    that Becker & Bolton 2013 and Gaikwad et al. 2023 derive from the rates in
    the fit, the temperatures of Boera et al. 2019 and Gaikwad et al. 2020 and
    2021 (but not the slopes of the last), the paths of Becker et al. 2021
    and Zhu et al. 2023, whose quasars are among those of the fitted paths of
    Gaikwad et al. 2026, and the helium rates of Worseck et al. 2019, whose
    spectra are fitted directly. The helium rates and shares of Makan et al. 2022
    and Gaikwad et al. 2025 stay in: they come in part from the same spectra but
    read them in another way."""
    rows = []

    def add(topic, what, model, against, report, *, pull=None, chi2=None, n=1, limit=None, detail=""):
        if limit is not None:
            if not limit:
                raise ValueError(f"{what} breaks its limit; give it a pull")
            rows.append([topic, what, model, against, None, None, n, None, "agrees", detail, report])
            return
        p = math.erfc(abs(pull) / math.sqrt(2)) if chi2 is None else chi2_tail(chi2, n)
        rows.append([topic, what, model, against, pull, chi2, n, sigma_of(p), verdict(p), detail, report])

    def helium_row(model, bins, name, report):
        """bins: the stored comparison of this calculation at the same redshifts."""
        data, source = helium_rates(rec)[name]
        at = {(r["z_low"], r["z_high"]): r["model"] for r in bins}
        models = [at[r[0], r[1]] for r in data["rates"]]
        pulls = rate_pulls(models, data["rates"], data.get("systematic", (0.1, 0.2)))
        ratio = sum(math.log10(m / r[2]) for m, r in zip(models, data["rates"])) / len(models)
        add(uvb, "Helium ionization rate", model, short(source), report, chi2=sum(v * v for v in pulls),
            n=len(pulls), detail=times(10 ** ratio))

    first, reio, phot, uvb, gast = TOPICS
    d = rec["bbn"]["data"]
    names = {"Y_p_bbn": "Helium-4", "D_H": "Deuterium"}
    for k, name in names.items():
        add(first, name, "Nucleosynthesis", short(d[k]["observed"]["source"]), "BBN.md", pull=d[k]["pull"])
    add(first, "Helium-3", "Nucleosynthesis", short(d["He3_H"]["observed"]["source"]), "BBN.md",
        limit=d["He3_H"]["below_upper_bound"], detail="below the measured upper limit")
    li = d["Li7_H"]
    add(first, "Lithium-7", "Nucleosynthesis", short(li["observed"]["source"]), "BBN.md",
        pull=li["pull_observational_only"], detail=f"{li['ratio_to_observed']:.1f} times the measured value")
    ig = rec["igm"]
    so, so_fit = (rec["ionizing_sources"][k] for k in ("fiducial", "fit_evolving_joint"))
    uv, uv_fit = (rec["uv_background"][k] for k in ("fiducial", "fit_evolving_joint"))
    pub, src, smooth = "Published background", "Galaxies and quasars", "Planck's smooth curve"
    fit = "Galaxies and quasars, escape fitted"
    both = "Galaxies and quasars, fitted to both forests"
    best, start = rec[FITTED]["models"][BEST], rec["helium_fit"]["published_sources"]
    for s in ("A", "B"):
        what = f"Neutral hydrogen, set {s}"
        v = ig["neutral_fraction"]["chi2"][s]
        add(reio, what, smooth, "Quasar and galaxy spectra", "REIONIZATION.md",
            chi2=v["tanh_at_planck_tau"], n=v["n"], detail="at Planck's central optical depth, without its error")
        add(reio, what, pub, "Quasar and galaxy spectra", "IGM.md", chi2=v["model"], n=v["n"])
        v = so["neutral_fraction"]["chi2"][s]
        add(reio, what, src, "Quasar and galaxy spectra", "IONIZING_SOURCES.md", chi2=v["model"], n=v["n"])
    v = so_fit["neutral_fraction"]["chi2"]["B"]          # set A was fitted
    add(reio, "Neutral hydrogen, set B", fit, "Quasar and galaxy spectra", "IONIZING_SOURCES.md", chi2=v["model"], n=v["n"])
    v = best["reionization"]["neutral_fraction"]["chi2"]["B"]          # so was this one
    add(reio, "Neutral hydrogen, set B", both, "Quasar and galaxy spectra", REPORT, chi2=v["model"], n=v["n"])
    late = best["early"]["neutral"]["spina2024"]
    if min(so["summary"]["z_HII_full"], so_fit["summary"]["z_HII_full"]) < late["z"]:
        raise ValueError("The assumed sources leave neutral hydrogen; compare its share")
    for model, left, rep in ((src, 0.0, "IONIZING_SOURCES.md"), (fit, 0.0, "IONIZING_SOURCES.md"),
                             (both, late["model"], REPORT)):
        add(reio, f"Neutral hydrogen, z = {late['z']}", model, short(SPINA), rep, pull=(left - late["value"]) / late["sigma"],
            detail=f"{100 * left:.0f}% where {100 * late['value']:.0f}% is measured")
    he = best["gaikwad2025"]["HeII_volume"]
    source = short(helium_rates(rec)["gaikwad2025"][1])
    if start["reionization"]["summary"]["z_HeIII_full"] < he["z"]:
        raise ValueError("The assumed sources leave singly ionized helium; compare its share")
    for model, left, rep in ((src, 0.0, "SOURCE_FIT.md"), (both, he["model"], REPORT)):
        add(reio, f"Helium still singly ionized, z = {he['z']}", model, source, rep,
            pull=(left - he["value"]) / (he["plus"] if left > he["value"] else he["minus"]),
            detail=f"{100 * left:.0f}% where {100 * he['value']:.0f}% is measured")
    few = [r for r in rec[FITTED]["final"]["left"] if "value" in r and r["z"] < 3.0]
    add(reio, f"Helium still singly ionized, z = {few[0]['z']:g} to {few[-1]['z']:g}", both, source, REPORT,
        chi2=sum(r["pull"] ** 2 for r in few), n=len(few),
        detail=f"{100 * few[-1]['model']:.0f}% at the start where {100 * few[-1]['value']:.0f}% is measured")
    add(reio, "Optical depth", pub, PLANCK, "IGM.md", pull=ig["planck2018"]["pull"])
    add(reio, "Optical depth", src, PLANCK, "IONIZING_SOURCES.md", pull=so["summary"]["planck_pull"])
    for s in so["emissivity"].values():
        add(phot, "Ionizing photons", src, short(s["source"]), "IONIZING_SOURCES.md", chi2=s["chi2"], n=s["n"],
            detail=times(10 ** s["mean_log_ratio"]))
    for name, s in so_fit["emissivity"].items():
        if name not in so_fit["fit"]["fitted_to"]:
            add(phot, "Ionizing photons", fit, short(s["source"]), "IONIZING_SOURCES.md", chi2=s["chi2"], n=s["n"],
                detail=times(10 ** s["mean_log_ratio"]))
    s = best["emissivity"]["Becker2021"]
    add(phot, "Ionizing photons", both, short(so["emissivity"]["Becker2021"]["source"]), REPORT,
        chi2=s["chi2"], n=s["n"])
    pahl = rec["source_fit"]["independent"]["pahl2021"]
    left = rec[FITTED]["fit"]["escape_fraction_at"][f"{pahl['z']:g}"]
    add(phot, f"Share of light leaving galaxies, z = {pahl['z']:g}", both, "Pahl et al. 2021", REPORT,
        pull=(left - pahl["escape_fraction"]) / pahl["sigma"],
        detail=f"{100 * left:.1f}% where {100 * pahl['escape_fraction']:.0f}% is measured in bright galaxies")
    # Of Worseck et al. 2014's list only the points of Prochaska et al. 2009 are
    # local mean free paths, 1 / opacity; the others are paths to a depth of one.
    local = lambda run: [r for r in run["data"]["mean_free_path"]["Worseck2014"]["rows"] if 3.7 < r["z"] < 4.3]
    mean = lambda rows, key="value": math.exp(sum(math.log(r["model"] / r[key]) for r in rows) / len(rows))

    def paths(model, run, rep, desi):
        d = run["absorbers"]["desi"]
        if desi:                                         # the other model was fitted to them
            add(uvb, "Path of quasar light", model, "Gao et al. 2025", rep, chi2=d["chi2"], n=d["n"],
                detail=times(mean(d["rows"], "telfer2002")))
        found = run["absorbers"]["other_paths"]
        if "early" in run:                               # paths found as in the spectra
            found = ([r for r in found if r["z"] < 4.5]
                     + [dict(r, source=run["early"]["paths"]["worseck2014"]["source"])
                        for r in run["early"]["paths"]["worseck2014"]["rows"]])
        for who in dict.fromkeys(r["source"] for r in found):
            s = [r for r in found if r["source"] == who]
            add(uvb, "Path of quasar light", model, who, rep, detail=times(mean(s)),
                **(dict(pull=s[0]["pull"]) if len(s) == 1 else dict(chi2=sum(r["pull"] ** 2 for r in s), n=len(s))))

    def clouds(model, c, sizes, rep, counts):
        """Counted gas clouds; `counts` where the model was not fitted to those after z = 2
        and to the lines counted by size."""
        blocks, dims = "Clouds that block ionizing light", "Clouds that dim ionizing light"
        sets = [("HST", "HST", 0.0), ("MagE", "MagE", 0.0), ("SDSS", "SDSS", c["counts"]["common_shift"]),
                ("GMOS", "GMOS", 0.0)] if counts else []
        for survey, source, shared in sets:
            s = [r for r in c["counts"]["rows"] if r["survey"] == survey]
            add(uvb, blocks, model, short(CLOUD_SOURCES[source]), rep, n=len(s), detail=times(mean(s)),
                chi2=sum(r["pull"] ** 2 for r in s) + shared ** 2)
        for name, s, source in (
                (blocks + ", z < 1.6", [r for r in c["low_redshift"] if r["z"] < 1.6], CLOUD_SOURCES["HST low"]),
                (blocks + ", z = 1.8", [r for r in c["low_redshift"] if r["z"] > 1.6], CLOUD_SOURCES["HST"]),
                (dims + " to 37% or less", sizes["songaila2010"]["rows"], SONGAILA),
                (dims + " to 14–61%", [sizes["half_opaque"]], CLOUD_SOURCES["HST"])):
            add(uvb, name, model, short(source), rep, chi2=sum(r["pull"] ** 2 for r in s), n=len(s),
                detail=times(mean(s)))
        for name, source in (("rudie2013", RUDIE), ("kim2013", KIM2013), ("kim2021", KIM)) if counts else ():
            s = sizes["lines"][name]
            ratio = (mean(s["rows"]) if name == "kim2021" else
                     10 ** (sum(r["model"] - r["value"] for r in s["rows"]) / len(s["rows"])))
            add(uvb, "Small clouds", model, short(source), rep, chi2=s["chi2"], n=len(s["rows"]), detail=times(ratio))
    for model, run in ((src, uv), (fit, uv_fit)):
        for s in run["data"]["Gamma_HI"].values():
            add(uvb, "Hydrogen ionization rate", model, short(s["source"]), "UV_BACKGROUND.md", chi2=s["chi2"], n=s["n"],
                detail=times(10 ** s["mean_log10_ratio"]))
    for model, run, rep in ((src, uv, "UV_BACKGROUND.md"), (fit, uv_fit, "UV_BACKGROUND.md"),
                            (both, best["uv_background"], REPORT)):
        s = local(run)
        add(uvb, "Mean free path", model, "Prochaska et al. 2009", rep, chi2=sum(r["pull"] ** 2 for r in s), n=len(s),
            detail=times(mean(s, "mfp_pmpc")))
        for name, s in run["data"]["mean_free_path"].items():
            if name == "Gaikwad2023" or (name == "Becker2021" and model != both):
                add(uvb, "Mean free path", model, short(s["source"]), rep, chi2=s["chi2"], n=s["n"],
                    detail=times(10 ** s["mean_log10_ratio"]))
    # the same absorbers in both models with assumed sources, so they are scored once
    published = rec["rate_shape"]["models"]["measured quasars"]
    for model, run, desi, rep in ((src, published, True, "RATE_SHAPE.md"), (both, best, False, REPORT)):
        paths(model, run, rep, desi)
    clouds(src, rec["gas_cloud"]["published_absorbers"], rec["small_cloud"]["published_absorbers"], SIZES, True)
    clouds(both, best["clouds"], best["sizes"], REPORT, False)
    stored = [r for t in start["helium"].values() for r in t["rows"]]
    for name in ("worseck2019", "makan2022", "gaikwad2025"):
        helium_row(src, stored, name, "HELIUM_FIT.md")
    for name in ("makan2022", "gaikwad2025"):            # moved to the gas of the fit
        s = rec[FITTED]["final"]["forest"][name]
        off = [math.log(r["model"] / r["published"]) - r["move"] * math.log(10.0) for r in s["rows"] if r["kind"] == "rates"]
        add(uvb, "Helium ionization rate", both, short(helium_rates(rec)[name][1]), REPORT, chi2=s["chi2"], n=s["n"],
            detail=times(math.exp(sum(off) / len(off))))
    for model, data, rep in ((pub, ig["temperature_data"], "IGM.md"),
                             (src, uv["gas"]["temperature_data"], "UV_BACKGROUND.md"),
                             (fit, uv_fit["gas"]["temperature_data"], "UV_BACKGROUND.md"),
                             (both, {k: s for k, s in rec[FITTED]["sets"].items() if k not in FITTED_GAS}, REPORT)):
        for k, s in data.items():
            if model != both or k != FITTED_LATER:
                add(gast, "Temperature", model, short(ig["temperature_data"][k]["source"]), rep, chi2=s["chi2_T0"],
                    n=s["n"], detail=times(s["mean_ratio_T0"]))
        for k, s in data.items():
            add(gast, "Slope with density", model, short(ig["temperature_data"][k]["source"]), rep,
                chi2=s["chi2_gamma"], n=s["n"])
    return table(
        "Comparisons with measurements",
        "The page's calculations against the measurements on it that they were not fitted to, on one scale. A "
        "chi-squared over n points becomes the number of sigma with the same probability, treating the points as "
        "independent. Within 2 sigma counts as agreement, 2 to 3 as strained, above 3 as disagreement. The "
        "scales in planck_scales.csv are left out because they are computed at Planck's own fitted parameters.",
        [("topic", "", "Part of the history"), ("quantity", "", "What is compared"), ("model", "", "Which calculation"),
         ("against", "", "Measurement"), ("pull", "sigma", "Difference in measured errors, where there is one number"),
         ("chi2", "", "Chi-squared, where there are several points"), ("points", "", "Number of points"),
         ("sigma", "sigma", "Size of the disagreement on one scale"), ("verdict", "", "agrees, strained or disagrees"),
         ("detail", "", "Extra number"), ("report", "", "Report with the full comparison")], rows, "README.md")


def record_numbers(rec, compared):
    """Numbers in the page's text that come from the records alone; replay() recomputes them."""
    r = rec["recombination"]["planck2018"][rec["recombination"]["parameter_set"]]["values"]
    hyrec = rec["recombination"]["class"]["HyRec"]["ours_minus_class"]["z_star"]
    ig, so = rec["igm"]["default_solution"]["summary"], rec["ionizing_sources"]["fiducial"]["summary"]
    ig_data = rec["igm"]["temperature_data"]
    ug = rec["uv_background"]["fiducial"]["gas"]["summary"]
    joint = rec["uv_background"]["fit_evolving_joint"]
    d = rec["bbn"]["data"]
    v = compared["values"]["verdict"]
    uv = rec["uv_background"]["fiducial"]["data"]
    nf = rec["reionization"]["neutral_fraction"]
    fits = {k: nf["fits"][k]["fixed_width"] for k in ("A", "B")}
    planck = rec["reionization"]["planck2018"][rec["reionization"]["parameter_set"]]
    # same escape fraction, galaxies to M = -17 (counted) against all to -13
    bright, every = (rec["ionizing_sources"]["sensitivity"][k] for k in ("m_lim_-17", "z_start_30"))
    late = {r["z"]: r["model"] / r["gamma12"] for r in uv["Gamma_HI"]["Gaikwad2023"]["rows"]}
    path = {k: {r["z"]: r["model"] / r["mfp_pmpc"] for r in uv["mean_free_path"][k]["rows"]} for k in uv["mean_free_path"]}
    photon = [10 ** (r["model_log"] - r["log"])
              for r in rec["ionizing_sources"]["fiducial"]["emissivity"]["BeckerBolton2013"]["rows"]]
    before = [math.log(q) for z, q in late.items() if z < 6]
    ql = rec["quasar_light"]
    rs, gc, sc = rec["rate_shape"], rec["gas_cloud"], rec["small_cloud"]
    ep, one, pc, rd, isl = rec["early_path"], rec[BEFORE[0]], rec[FITTED], rec[SPECTRA], rec[ISLANDS]
    planes, variants, heavy = pc["box"]["planes"], isl["box"]["variants"], "sources in halos above 1e10 suns"
    patch = lambda x: next(bf["island_radius_cmpc"] * r[1] for r in pc["histories"]["box"]["history"] if r[0] == x)
    best, bf = pc["models"][BEST], pc["fit"]
    share, error = bf["x"]["log10_quasar_scale"], pc["parabolic_errors"]["log10_quasar_scale"]
    paths = rs["paths_alone"]["puchwein2019"]["published"]["model_over_measured"]
    rates = lambda f: f["chi2"]["BeckerBolton2013"] + f["chi2"]["BB13_common_shift"]
    low, older = (rec[LAST[0]]["gap"][k]["sets"] for k in ("after", "before"))
    low, older = low[LAST[1]], older["as before"]
    gas = rec[ONE_GAS]
    now, spread = pc["rates"], [v for k, v in gas["studies"]["spread"].items() if k.startswith("same spectra")]
    seen = {q["study"]: q for q in gas["studies"]["rows"] if q["z"] == 5.0}
    cool, warm = (seen[n] for n in ("Bosman et al. 2022, Sherwood", "Gaikwad et al. 2023"))
    own, dated = pc["gas"]["own_gas"], pc["gas"]["by_date"]
    still = lambda z: dated["T0"]["5"][dated["date"].index(z)]
    versions = [pc["ladder"][BEST], *pc["variants"].values()]
    ends, helium_ends = ([f["when"]["dates"]["0.001"] for f in versions], [f["done"] for f in versions])
    factor = best["sizes"]["factor_on_published"]
    thin, before_thin = (k["lines"]["kim2021"]["rows"][0] for k in (best["sizes"], sc["previous_absorbers"]))
    half, before_half = (k["half_opaque"] for k in (best["sizes"], sc["previous_absorbers"]))
    lost, before_lost = (k["mean_absorption"]["models"][WIDTH] for k in (best["sizes"], sc["previous_absorbers"]))
    far = [r for r in best["sizes"]["songaila2010"]["rows"] if 4.0 < r["z"] < 5.0]
    laws = rec["early_cloud"]["laws"]
    third = gc["third_optical_depth"]
    left = {f"{q['z']:g}": q for q in pc["final"]["left"]}
    he, tail, wait = left["3.16"], left["2.88"], [q for q in left.values() if "above" in q]
    again, again_tail, known, printed = (next(q for q in rows if q["z"] == r["z"]) for rows, r in (
        (rd["scan"]["allowed"]["past"], he), (rd["scan"]["allowed"]["past"], tail), (rd["study"]["study"], he), (rd["study"][PRINTED], he)))
    mix = rec[MIX]
    old = mix["fit"]["x"]
    # light at 2 keV over the measured one, had the earlier spectrum gone on so far
    xray = old["log10_quasar_scale"] - old["quasar_index"] * math.log10(2000.0 / E_HI) - pc["xray"]["used"][0]
    hot, hot_before = (max((r for r in q["rows"] if r["z"] < 4.5), key=lambda r: r["T0"]) for q in (pc["gas"], mix["low"]))
    seen_hot = max(ig_data["Gaikwad2021"]["rows"], key=lambda q: q["T0"])
    off = {k: 100 * (pc["sets"][k]["mean_ratio_T0"] - 1) for k in ("Hiss2018", "Walther2019", FITTED_LATER)}
    early = best["early"]
    far_path = next(r for r in early["paths"]["gaikwad2026"]["rows"] if r["z"] == 5.31)
    older_path = next(r for r in ep["previous_fit"]["early"]["paths"] if r["z"] == far_path["z"])
    at = early["table"]["z"].index(5.3)
    front = [next(q for q in pc["final"]["heat"] if q["z"] == z) for z in FRONT_Z]
    num = dict(
        tau_planck=planck["tau"], tau_planck_error=planck["tau_sigma"],
        helium_percent=100 * d["Y_p_bbn"]["ours"], helium_sigma=abs(d["Y_p_bbn"]["pull"]),
        deuterium_sigma=abs(d["D_H"]["pull"]), lithium_ratio=d["Li7_H"]["ratio_to_observed"],
        z_star=r["z_star"]["ours"], hyrec_shift=hyrec, hyrec_sigma=hyrec / r["z_star"]["sigma"],
        z_re_tanh=planck["z_re"]["ours"], half_ionized_published_z=ig["z_HII_half"],
        half_ionized_sources_z=so["z_HII_half"], ionized_sources_z=so["z_HII_full"],
        helium_done_z=ig["z_HeIII_0p99"],
        peak_hydrogen_K=ig["T_peak_hydrogen"]["T"], peak_hydrogen_z=ig["T_peak_hydrogen"]["z"],
        peak_helium_K=ig["T_peak_helium"]["T"], peak_helium_z=ig["T_peak_helium"]["z"], gas_today_K=ig["T0"]["0"],
        peak_helium_sources_K=ug["T_peak_helium"]["T"], peak_helium_sources_z=ug["T_peak_helium"]["z"],
        tau_published=rec["igm"]["planck2018"]["tau"], tau_sources=so["tau"], tau_sources_sigma=abs(so["planck_pull"]),
        tau_sources_uv=rec["uv_background"]["fiducial"]["gas"]["planck2018"]["tau"],
        tau_fit=rec["ionizing_sources"]["fit_evolving_joint"]["summary"]["tau"],
        tau_fit_uv=joint["gas"]["planck2018"]["tau"],
        tau_neutral_a=fits["A"]["tau"]["mean"], tau_neutral_a_error=fits["A"]["tau"]["sd"],
        tau_neutral_b=fits["B"]["tau"]["mean"], tau_neutral_b_error=fits["B"]["tau"]["sd"],
        neutral_b_fit_chi2=fits["B"]["best_fit"]["chi2"],
        faint_share_percent=100 * (1 - bright["n_dot_6"] / every["n_dot_6"]),
        gamma_excess_early=10 ** uv["Gamma_HI"]["BeckerBolton2013"]["mean_log10_ratio"],
        gamma_excess_late=math.exp(sum(before) / len(before)), gamma_short_z6=1 / late[6.0],
        photon_excess_low=min(photon), photon_excess_high=max(photon),
        path_long_5p9=path["Gaikwad2023"][5.9], path_short_z6_low=1 / path["Becker2021"][6.0],
        path_short_z6_high=1 / path["Gaikwad2023"][6.0],
        fit_chi2=bf["chi2_total"], fit_points=bf["n_data"], fit_values=bf["n_free"],
        fit_quasar_percent=100 * bf["quasar_scale"],
        fit_quasar_low_percent=100 * 10 ** (share - error), fit_quasar_high_percent=100 * 10 ** (share + error),
        fit_galaxies_z6_percent=100 * bf["f6"], fit_galaxies_z3_percent=100 * bf["escape_fraction_at"]["3"],
        box_mpc=planes["size"], box_cell_mpc=planes["size"] / planes["cells"],
        patch_mpc=bf["island_radius_cmpc"], patch_early_mpc=patch(0.5), patch_late_mpc=patch(0.01),
        patch_neutral_percent=100 * X_REFERENCE,
        patch_heavy_percent=100 * (variants[heavy]["radius_cmpc"] / variants[heavy]["reference"]["radius_cmpc"] - 1),
        patch_all_end_z=isl["ladder"]["sizes of the box"]["when"]["dates"]["0.001"],
        patch_heavy_end_z=isl["variants"][heavy]["when"]["dates"]["0.001"],
        small_percent=100 * (factor[f"{SIZE_Z:g}"]["small"] - 1.0), near_factor=factor[f"{SIZE_Z:g}"]["near"],
        thick_percent=100 * (factor[f"{SIZE_Z:g}"]["thick"] - 1.0), near_z4_factor=factor["4"]["near"],
        galaxies_z3_before_percent=100 * rs["fit"]["escape_fraction_at"]["3"],
        small_clouds_z=thin["z"], small_clouds_ratio=thin["model"] / thin["value"],
        small_clouds_ratio_before=before_thin["model"] / before_thin["value"],
        half_opaque=half["model"], half_opaque_measured=half["value"], half_opaque_error=half["plus"],
        half_opaque_before=before_half["model"], half_opaque_z=half["z"],
        absorption_low=lost["lowest_ratio"], absorption_high=lost["highest_ratio"],
        absorption_low_before=before_lost["lowest_ratio"], absorption_high_before=before_lost["highest_ratio"],
        steady_clouds=laws["steady per unit redshift"]["half_opaque"]["3.7"],
        steady_rise=laws["steady per unit redshift"]["chi2"] - laws["free power law"]["chi2"],
        growing_rise=laws["published evolution"]["chi2"] - laws["free power law"]["chi2"],
        early_thick_clouds=math.exp(sum(math.log(r["model"] / r["value"]) for r in far) / len(far)),
        keck_points=third["n"], keck_older_chi2=third["chi2"]["becker2013"], keck_desi_chi2=third["chi2"]["turner2024"],
        fit_helium_done_z=best["reionization"]["summary"]["z_HeIII_full"],
        helium_done_before_z=mix["models"][MIX_BEST]["reionization"]["summary"]["z_HeIII_full"],
        fit_helium_left_percent=100 * he["model"], helium_left_percent=100 * he["value"], helium_left_z=he["z"],
        helium_left_from_percent=100 * (he["value"] - he["minus"]), helium_left_to_percent=100 * (he["value"] + he["plus"]),
        fit_helium_tail_percent=100 * tail["model"], helium_tail_percent=100 * tail["value"], helium_tail_z=tail["z"],
        helium_tail_to_percent=100 * (tail["value"] + tail["plus"]),
        helium_photons=pc["final"]["photons_per_helium"]["end"],
        helium_photons_before=rec[END]["ladder"]["last study"]["photons_per_helium"]["end"],
        fit_helium_wait_percent=100 * wait[-1]["model"], helium_wait_percent=100 * wait[-1]["above"], helium_wait_z=wait[-1]["z"],
        spectra_places=len(rd["depths"]), spectra_quasars=len({q["quasar"] for q in rd["depths"]}),
        reading_sets=known["mocks"], known_left_percent=100 * known["truth"],
        known_read_low_percent=100 * known["best"][0], known_read_high_percent=100 * known["best"][2],
        known_printed_low_percent=100 * printed["best"][0], known_printed_high_percent=100 * printed["best"][2],
        real_read_percent=100 * known["measured"]["left"][0], real_printed_percent=100 * printed["measured"]["left"][0],
        **{f"{name}{k}_percent": 100 * v for name, q in (("again_left", again["as_given"]), ("again_tail", again_tail["as_given"]))
           for k, v in (("", q["best"]), ("_from", q["1"][0]), ("_to", q["1"][1]))},
        any_light_from_percent=100 * again["1"][0], any_light_to_percent=100 * again["1"][1],
        dark_from_percent=100 * next(q["share"] for q in rd["dark_from"] if q["z"] == he["z"]),
        bubble_box_mpc=rd["planes"]["size"], bubble_cell_mpc=rd["planes"]["size"] / rd["planes"]["cells"],
        xray_before_times=10 ** xray,
        shape_chi2_before=rates(rs["fit"]), shape_chi2_older=rates(gc["ladder"]["two factors"]),
        shape_low_percent=100 * (1 - low["mean_ratio"]), shape_chi2=rates(bf),
        rate_gap_percent=100 * abs(now["mean_ratio"] - 1),
        rate_worst_percent=100 * max(abs(q - 1) for q in now["model_over_measured"]),
        last_rate_z=now["z"][-1], last_rate_down_percent=100 * (1 - low["measured"][-1] / older["measured"][-1]),
        studies_apart=max(v["rate"]["largest_over_smallest"] for v in spread),
        studies_apart_one_gas_percent=100 * (max(v["on_common"]["largest_over_smallest"] for v in spread) - 1),
        study_cool_K=cool["T0"], study_warm_K=warm["T0"], study_cool_rate=cool["rate"], study_warm_rate=warm["rate"],
        own_gas_K=own["T0"]["5"], own_gas_low_K=own["spread"]["5"][0], own_gas_high_K=own["spread"]["5"][2],
        own_gas_before_K=gas["own_gas"]["T0"]["5"],
        gas_from_z6_K=still(6.0), gas_from_z8_K=still(8.0),
        front_assumed_K=1e4 * rd["fit"]["x"]["front_temperature"], front_assumed_chi2=pc["variants"]["20,000 K"]["chi2_total"],
        front_best_K=1e4 * pc["variants"]["20,000 K times a free number"]["x"]["front_temperature"],
        front_early_z=front[-1]["z"], front_early_K=front[-1]["T"], front_half_z=front[1]["z"], front_half_K=front[1]["T"],
        front_end_z=front[0]["z"], front_end_K=front[0]["T"], front_best_percent=100 * pc["factor"]["best"],
        front_best_error_percent=100 * pc["factor"]["error"], front_best_chi2=pc["factor"]["chi2_total"],
        front_best_sigma=math.sqrt(bf["chi2_total"] - pc["factor"]["chi2_total"]),
        variant_fits=len(ends), end_low_z=min(ends), end_high_z=max(ends),
        helium_end_low_z=min(helium_ends), helium_end_high_z=max(helium_ends),
        late_peak_K=hot["T0"], late_peak_z=hot["z"], late_peak_before_K=hot_before["T0"], late_peak_before_z=hot_before["z"],
        late_peak_measured_K=seen_hot["T0"], late_peak_measured_z=seen_hot["z"],
        late_cooler_percent=-off["Hiss2018"], late_hotter_percent=off["Walther2019"],
        late_fitted_percent=abs(off[FITTED_LATER]),
        path_published_low=min(paths), path_published_high=max(paths),
        early_path_z=far_path["z"], early_path_mpc=far_path["model"], early_path_measured=far_path["value"],
        early_path_from=far_path["value"] - far_path["minus"], early_path_to=far_path["value"] + far_path["plus"],
        early_path_before=older_path["model"],
        early_clouds_factor=early["table"]["cloud_factor"][at],
        neutral_end_z=best["dates"]["0.001"], neutral_end_before_z=one["models"][BEFORE[1]]["dates"]["0.001"],
        neutral_late_percent=100 * early["neutral"]["spina2024"]["model"],
        neutral_end_simulated_z=isl["published"]["Hashemi et al. 2026"]["end"],
        clouds_free_rise=one["ladder"]["photons counted, clouds free"]["chi2_total"] - one["fit"]["chi2_total"],
        early_neutral_measured_percent=100 * early["neutral"]["spina2024"]["value"],
        early_neutral_error_percent=100 * early["neutral"]["spina2024"]["sigma"],
        agree=v.count("agrees"), strained=v.count("strained"), disagree=v.count("disagrees"), compared=len(v))
    return {k: rnd(x) for k, x in num.items()}


def key_numbers(rec, m, gas, compared):
    """Every number the page quotes: those of the records, and those only the solvers give."""
    tau_cdf = lambda q: _solve(lambda z: 1.0 - math.exp(-m.rec.optical_depth(z)) - q, 800.0, 1500.0)
    z10, z90 = tau_cdf(0.1), tau_cdf(0.9)
    held = record_numbers(rec, compared)
    b = m.bbn
    z_star = held["z_star"]
    half = _solve(lambda x: b.abundances(math.exp(x))["He4"] * 4.0 - 0.5 * b.Y_p_bbn,
                  math.log(0.2), math.log(0.03))
    z_cold = _solve(lambda z: m.rec.T_m(z) / m.rec.state(z)["T_cmb"] - 0.9, 20.0, 600.0)
    gyr = lambda z: m.age(z) / (1e9 * YEAR_S)
    coldest = min(((gas.T(z), z) for z in steps((10, 20, 0.05))))
    first = b.abundances(_solve(lambda T: b.time(T) - 1.0, 3.0, 0.3))
    num = dict(
        age_today_gyr=gyr(0.0), helium_half_s=b.time(math.exp(half)),
        neutrons_kept_percent=100 * 0.5 * b.Y_p_bbn / (first["n"] + 2 * first["He4"] + first["d"]),
        z_star_age_yr=m.age(z_star) / YEAR_S, z_star_temperature_K=m.p.T_cmb_K * (1 + z_star),
        release_start_yr=m.age(z90) / YEAR_S, release_end_yr=m.age(z10) / YEAR_S, release_start_z=z90, release_end_z=z10,
        gas_cools_z=z_cold, gas_cools_myr=1e3 * gyr(z_cold), gas_coldest_K=coldest[0], gas_coldest_z=coldest[1],
        gas_coldest_light_K=m.p.T_cmb_K * (1 + coldest[1]),
        half_ionized_sources_gyr=gyr(held["half_ionized_sources_z"]), peak_helium_gyr=gyr(held["peak_helium_z"]),
        neutral_z7_tanh_percent=100 * m.tanh.x_HI(7.0), neutral_z7_tanh_high_percent=100 * m.tanh_lo.x_HI(7.0),
        neutral_z7_sources_percent=100 * m.sources.x_HI(7.0),
        neutral_z7_published_percent=100 * gas.state(7.0)["x_HI"], fit_helium_done_gyr=gyr(held["fit_helium_done_z"]),
        free_path_z6_mpc=m.uv.mean_free_path(6.0)["912"])
    return {**held, **{k: rnd(x) for k, x in num.items()}}


def _solve(f, lo, hi):
    flo = f(lo)
    if flo * f(hi) > 0:
        raise ValueError("No crossing in the bracket")
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        fm = f(mid)
        if flo * fm <= 0:
            hi = mid
        else:
            lo, flo = mid, fm
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------------------
# build
# ---------------------------------------------------------------------------
def compute(out):
    from .fast_solver import fast
    rec = read_records(out)
    with fast():
        m = Models(rec)
    fine = steps((0, 16, 0.05))
    zt = steps((0, 14, 0.05))
    a, b, c = m.gas(zt), m.gas(zt, m.uv.uvb_table()), m.gas(zt, m.uv_forest_fog.uvb_table())
    gas, gas_src = a["mean"], b["mean"]
    tables = dict(
        thermal_history=thermal_history(m, gas), nucleosynthesis=nucleosynthesis(m),
        recombination=recombination(m), reionization=reionization(m, fine, gas, gas_src),
        ionizing_photons=photons(m, steps((0, 15, 0.05))), uv_background=ultraviolet(m, steps((0, 15, 0.05))),
        forest_fit=forest_fit(m, steps((0, 15, 0.05))), cloud_sizes=cloud_sizes(m),
        gas_temperature=temperature(m, zt, a, b, c),
        comparisons=comparisons(rec), **measurements(rec))
    return dict(format=FORMAT, parameter_set=m.p.name, helium_mass_fraction=m.Y,
                note="Six significant digits. Built by validation/early_view.py.",
                numbers=key_numbers(rec, m, gas, tables["comparisons"]), tables=tables)


def dump(data):
    return json.dumps(data, ensure_ascii=False, allow_nan=False, separators=(",", ":"))


def as_csv(t):
    text = io.StringIO()
    w = csv.writer(text, lineterminator="\n")
    keys = [c["key"] for c in t["columns"]]
    w.writerow(keys)
    for row in zip(*(t["values"][k] for k in keys)):
        w.writerow(["" if v is None else str(v).lower() if isinstance(v, bool) else v for v in row])
    return text.getvalue()


def dictionary(data):
    lines = ["# Early-universe data files", "",
             "Written by `python -m validation.early_view` from `UniverseSim`. Do not edit by hand. "
             "Each CSV has one header row and plain numbers with six significant digits. A blank cell means the "
             "quantity does not exist there. [data.json](data.json) holds the same tables with these descriptions, "
             "and [EarlyUniverse.html](../EarlyUniverse.html) draws them. [GUIDE.md](../../../GUIDE.md) explains "
             "the results.", ""]
    return "\n".join(lines + described(data["tables"])) + "\n"


def described(tables):
    """What each file and column holds, as lines of a README."""
    lines = []
    for name, t in tables.items():
        n = len(next(iter(t["values"].values())))
        link = f"../../{t['report']}"
        lines += [f"## [{name}.csv]({name}.csv)", "", f"**{t['title']}**, {n} rows. {t['about']} "
                  f"Report: [{t['report']}]({link}).", "", "| Column | Unit | Meaning |", "|---|---|---|"]
        lines += [f"| `{c['key']}` | {c['unit']} | {c['about']} |" for c in t["columns"]]
        lines.append("")
    return lines[:-1]


def rows_of(t):
    keys = [c["key"] for c in t["columns"]]
    return [dict(zip(keys, r)) for r in zip(*(t["values"][k] for k in keys))]


def signed(v, spec):
    return format(v, "+" + spec).replace("-", "\u2212")


ICONS = {
    "agrees": '<circle cx="7" cy="7" r="6.5" fill="var(--good)"/><path d="M4 7.2l2.1 2.1L10 5" fill="none" stroke="#fff" stroke-width="1.6"/>',
    "strained": '<path d="M7 .6l6.6 12H.4z" fill="var(--warn)"/><path d="M7 4.8v3.8m0 1.2v1.4" stroke="#0b0b0b" stroke-width="1.5"/>',
    "disagrees": '<path d="M4.3.5h5.4l3.8 3.8v5.4l-3.8 3.8H4.3L.5 9.7V4.3z" fill="var(--bad)"/><path d="M4.7 4.7l4.6 4.6m0-4.6L4.7 9.3" stroke="#fff" stroke-width="1.6"/>',
}


def comparison_table(data):
    out = ['<div class="scroll"><table class="compare words"><thead><tr><th>Quantity and calculation</th>'
           "<th>Measured by</th><th>Difference</th><th>Verdict</th></tr></thead><tbody>"]
    topic = None
    for r in rows_of(data["tables"]["comparisons"]):
        if r["topic"] != topic:
            topic = r["topic"]
            out.append(f'<tr class="group" data-topic="{escape(topic)}"><th colspan="4">{escape(topic)}</th></tr>')
        if r["pull"] is not None:
            diff = f"{signed(r['pull'], '.2f')} σ"
        elif r["chi2"] is not None:
            diff = f"χ² {r['chi2']:.1f} for {r['points']} points"
        else:
            diff = "Within the limit"
        detail = f"<small>{escape(r['detail'])}</small>" if r["detail"] and r["sigma"] is not None else ""
        size = f" · {r['sigma']:.2f} σ" if r["chi2"] is not None else ""
        out.append(
            f'<tr data-verdict="{r["verdict"]}" data-topic="{escape(topic)}"><td><a href="{REPORTS}{r["report"]}">'
            f'{escape(r["quantity"])}</a><small>{escape(r["model"])}</small></td><td>{escape(r["against"])}</td>'
            f'<td>{diff}{detail}</td><td><span class="mark"><svg width="14" height="14" viewBox="0 0 14 14" '
            f'aria-hidden="true">{ICONS[r["verdict"]]}</svg>{r["verdict"].capitalize()}{size}</span></td></tr>')
    return "\n".join(out) + "\n</tbody></table></div>"


def planck_table(data):
    form = {"Redshift of last scattering": (".2f", ""), "Sound horizon at last scattering": (".2f", " Mpc"),
            "Acoustic angle": (".5f", ""), "Redshift of baryon drag": (".2f", ""), "Sound horizon at drag": (".2f", " Mpc")}
    out = ["<div class=\"scroll\"><table><thead><tr><th>Quantity</th><th>Computed</th><th>Planck 2018</th>"
           "<th>Difference</th></tr></thead><tbody>"]
    for r in rows_of(data["tables"]["planck_scales"]):
        f, unit = form[r["quantity"]]
        out.append(f"<tr><td>{r['quantity']}</td><td>{r['computed']:{f}}{unit}</td><td>{r['measured']:{f}} ± "
                   f"{r['error']:{f}}</td><td>{signed(r['pull'], '.2f')} σ</td></tr>")
    return "\n".join(out) + "\n</tbody></table></div>"


def file_table(data, folder=FOLDER):
    out = ['<div class="scroll"><table class="words"><thead><tr><th>File</th><th>What it holds</th><th>Rows</th></tr></thead><tbody>']
    for name, t in data["tables"].items():
        n = len(next(iter(t["values"].values())))
        out.append(f'<tr><td><a href="{folder}/{name}.csv">{name}.csv</a></td><td>{escape(t["title"])}</td><td>{n}</td></tr>')
    out.append(f'<tr><td><a href="{folder}/data.json">data.json</a></td><td>All of the above, with units and descriptions</td><td></td></tr>')
    return "\n".join(out) + "\n</tbody></table></div>"


def template(path):
    """A page's template with the style and the charts that all pages share."""
    html = path.read_text(encoding="utf8")
    for slot, name in SHARED:
        if html.count(slot) != 1:
            raise ValueError(f"Expected one {slot.strip()} in {path.name}")
        html = html.replace(slot, path.with_name(name).read_text(encoding="utf8"))
    return html


def render(data):
    return filled(TEMPLATE, data, dict(PLANCK=planck_table(data), COMPARISONS=comparison_table(data), FILES=file_table(data)))


def filled(path, data, parts):
    """A page: its template with the stored numbers in {{name}} and {{name:format}}, the texts `parts`
    in their slots, and the data. The format 3s means three significant digits with
    thousands separators."""
    num = data["numbers"]

    def fill(match):
        key, _, spec = match[1].partition(":")
        v = num[key]
        if spec == "3s":
            v, spec = float(f"{v:.3g}"), ",.0f"
        return escape(format(v, spec)) if spec else escape(str(v))
    html = template(path)
    html = re.sub(r"\{\{(\w+(?::[^{}]+)?)\}\}", fill, html)
    if "{{" in html:
        raise ValueError("Unfilled number in the template")
    # A phone may let the browser open the HTML alone. Keep the exact CSV
    # spellings here instead of converting rounded floats to strings in JS.
    csv_files = {f"{name}.csv": as_csv(t) for name, t in data["tables"].items()}
    parts = dict(parts, **{slot: dump(content).replace("</", "<\\/") for slot, content in (("CSV", csv_files), ("DATA", data))})
    for slot, text in parts.items():
        if html.count(f"__{slot}__") != 1:
            raise ValueError(f"Expected one __{slot}__ in {path.name}")
        html = html.replace(f"__{slot}__", text)
    return html


def outputs(data):
    files = {f"{FOLDER}/{name}.csv": as_csv(t) for name, t in data["tables"].items()}
    files[f"{FOLDER}/data.json"] = dump(data) + "\n"
    files[f"{FOLDER}/README.md"] = dictionary(data)
    files[PAGE] = render(data)
    return files


def stored(out):
    return json.loads((out / FOLDER / "data.json").read_text(encoding="utf8"))


def replay(out):
    """Check the written files against data.json, and data.json against the check records.

    Covers every file, the measurements, the comparisons, the page's numbers that
    come from the records, and the curves at the records' own redshifts. Only
    --check, which runs the solvers again, covers the curves in between."""
    out = Path(out)
    data = stored(out)
    for rel, text in outputs(data).items():
        if (out / rel).read_bytes() != text.encode("utf8"):
            raise ValueError(f"{rel} is stale; run python -m validation.early_view --page")
    extra = {p.name for p in (out / FOLDER).iterdir()} - {Path(r).name for r in outputs(data)}
    if extra:
        raise ValueError(f"Unexpected files {sorted(extra)}")
    rec = read_records(out)
    compared = comparisons(rec)
    for name, t in {"comparisons": compared, **measurements(rec)}.items():
        close_table(data["tables"][name], json.loads(dump(t)), name)
    for k, v in record_numbers(rec, compared).items():
        close(data["numbers"][k], v, f"numbers/{k}")
    through_records(data["tables"], rec)
    return data


def through_records(tables, rec):
    """The curves at the redshifts where the check records store the same quantity."""
    def at(name, key, z):
        v = tables[name]["values"]
        return v[key][v["z"].index(z)] if z in v["z"] else None

    def same(name, key, z, value):
        mine = at(name, key, z)
        if mine is not None:
            # a share near zero is stored as one minus a number near one
            close(mine, value, f"{name}/{key}/z={z}", floor=1e-9 if key.startswith("neutral") else 0.0)
    for row in rec["igm"]["default_solution"]["table"]:
        same("gas_temperature", "t0_published_uv_K", row["z"], row["T"])
        same("reionization", "neutral_published_uv", row["z"], row["x_HI"])
    for run, end in (("fiducial", ""), ("fit_evolving_joint", "_fit")):
        for row in rec["uv_background"][run]["table"]:
            same("uv_background", "gamma_hi" + end, row["z"], row["Gamma_HI"])
            same("uv_background", "gamma_heii" + end, row["z"], row["Gamma_HeII"])
            same("uv_background", f"free_path_912{end}_mpc", row["z"], row["mfp912_pmpc"])
        for row in rec["ionizing_sources"][run]["table"]:
            same("reionization", "neutral_sources" + end, row["z"], 1.0 - row["Q_HII"])
    for row in rec["ionizing_sources"]["fiducial"]["table"]:
        same("ionizing_photons", "galaxies", row["z"], row["n_dot_galaxies"] / 1e51)
        same("ionizing_photons", "quasars", row["z"], row["n_dot_quasars"] / 1e51)
    best = rec[FITTED]["models"][BEST]
    for row in best["uv_background"]["table"]:
        for key, name in (("gamma_hi", "Gamma_HI"), ("gamma_heii", "Gamma_HeII"),
                          ("free_path_912_mpc", "mfp912_pmpc"), ("free_path_228_mpc", "mfp228_pmpc"),
                          ("helium_doubly_ionized", "Q_HeIII")):
            same("forest_fit", key, row["z"], row[name])
        same("forest_fit", "neutral", row["z"], 1.0 - row["Q_HII"])
    for row in rec[FITTED]["light"]:
        same("forest_fit", "gamma_heii", row["z"], row["mean"])
        if seen(row) is not None:
            same("forest_fit", "gamma_heii_typical", row["z"], row["typical"])
    for row in rec[MIX]["models"][MIX_BEST]["uv_background"]["table"]:
        same("forest_fit", "helium_before", row["z"], row["Q_HeIII"])
    for key, c in (("clouds", best["clouds"]), ("clouds_published_absorbers", rec["gas_cloud"]["published_absorbers"])):
        same("forest_fit", key, 3.0, c["crighton_fit"]["at_z3"])
    for log_n, group in ((15.0, "small"), (17.0, "near"), (19.0, "thick")):
        v = tables["cloud_sizes"]["values"]
        close(v["times_published"][v["log_atoms"].index(log_n)],
              best["sizes"]["factor_on_published"][f"{SIZE_Z:g}"][group], f"cloud_sizes/{group}")
    for z, share in rec[FITTED]["fit"]["escape_fraction_at"].items():
        same("forest_fit", "escape_fraction_galaxies", int(z), share)
    for row in rec["reionization"]["neutral_fraction"]["rows"]:
        same("reionization", "neutral_tanh", row["z"], row["model"])
    for gas, key in ((rec["igm"], "published_uv"),
                     (rec["uv_background"]["fiducial"]["gas"], "sources_uv"),
                     (best["gas_with_fog"], "forest_fit_uv")):
        for row in gas["thermal_state"]:
            same("gas_temperature", f"t0_{key}_K", row["z"], row["T0"])
            same("gas_temperature", f"gamma_{key}", row["z"], row["gamma"])
    last = {k: v[-1] for k, v in tables["nucleosynthesis"]["values"].items()}
    ten = rec["bbn"]["default_solution"]["summary"]
    h = last["p"] + last["n"]
    for mine, value, name in ((4 * last["he4"], ten["Y_p_bbn"], "helium-4"), (last["d"] / h, ten["D_H"], "deuterium"),
                              ((last["li7"] + last["be7"]) / h, ten["Li7_H"], "lithium-7")):
        close(mine, value, f"nucleosynthesis/{name}")


def close(a, b, where, rtol=1e-4, floor=0.0):
    if (isinstance(a, (int, float)) and isinstance(b, (int, float))
            and not isinstance(a, bool) and not isinstance(b, bool)):
        if math.isclose(a, b, rel_tol=rtol, abs_tol=floor):
            return
    elif a == b:
        return
    raise ValueError(f"Early-universe data differ at {where} ({a} vs {b}); run python -m validation.early_view")


def close_table(a, b, name):
    """Compare two tables. A value may differ by 1e-4 of itself or 1e-9 of its column's largest."""
    if {k: v for k, v in a.items() if k != "values"} != {k: v for k, v in b.items() if k != "values"}:
        raise ValueError(f"The columns or descriptions of {name} changed; run python -m validation.early_view")
    for key, x in a["values"].items():
        y = b["values"][key]
        if len(x) != len(y):
            raise ValueError(f"{name}/{key} has a different length; run python -m validation.early_view")
        size = max((abs(v) for v in y if isinstance(v, (int, float)) and not isinstance(v, bool)), default=0.0)
        for i, (p, q) in enumerate(zip(x, y)):
            close(p, q, f"{name}/{key}/{i}", 1e-4, 1e-9 * size)


def close_data(a, b):
    if a["tables"].keys() != b["tables"].keys() or a["numbers"].keys() != b["numbers"].keys():
        raise ValueError("Different tables or numbers; run python -m validation.early_view")
    for name in a["tables"]:
        close_table(a["tables"][name], b["tables"][name], name)
    for k in a["numbers"]:
        close(a["numbers"][k], b["numbers"][k], f"numbers/{k}")


def main():
    cli = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    cli.add_argument("--out", type=Path, default=Path("runs"))
    mode = cli.add_mutually_exclusive_group()
    mode.add_argument("--check", action="store_true", help="recompute and compare; write nothing")
    mode.add_argument("--page", action="store_true", help="rewrite the files and page from data.json")
    args = cli.parse_args()
    t0 = time.time()
    if args.check:
        replay(args.out)
        close_data(stored(args.out), json.loads(dump(compute(args.out))))
        print(f"Recomputed the early-universe data in {time.time() - t0:.0f} s. Stored files match.")
        return
    data = stored(args.out) if args.page else json.loads(dump(compute(args.out)))
    (args.out / FOLDER).mkdir(exist_ok=True)
    for rel, text in outputs(data).items():
        (args.out / rel).write_bytes(text.encode("utf8"))
        print(f"{len(text.encode('utf8')):>9,}  {rel}")
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
