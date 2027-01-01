"""Moonquake loads (task T21, standard library only).

No ground-motion simulation runs here. The module keeps the Apollo shallow-moonquake record and
published hazard results, checks them against each other, and works out what shaking means at
lunar gravity: when unanchored equipment slides and when regolith slopes give way.

Sources (DATA_SOURCES.md):
  S-NAKAMURA-1979-PDS     NASA PDS table of the 28 shallow moonquakes, 1971-1976: dates, epicentres and
                          Nakamura's amplitude magnitude (data/nakamura_1979_sm_locations.csv, verbatim)
  S-OBERST-1987           Seismic moments of the same 28 events, as listed in S-RUIZ-2022 Table 1
  S-OBERST-NAKAMURA-1992  Lunar Bases conference paper: recurrence law and seismic risk for a base
  S-RUIZ-2022             Probabilistic hazard (PSHA) at the Apollo 17 site from the Lee-Lincoln scarp,
                          with ground-motion equations made for Earth (Icarus 383, 115056; NTRS copy)
  S-PATINO-2023           Response of a regolith-covered sulfur-concrete habitat to S-RUIZ-2022 spectra
                          (Acta Astronautica; NTRS copy)
  S-WATTERS-2024          South polar faults and the 1973 N9 moonquake (PSJ 5, 22). Read in the publisher's
                          copy on 1 January 2027, after the site had stopped blocking automated access.

Accelerations are horizontal, in m/s^2 unless a name says otherwise. "k" is an acceleration as a
fraction of local lunar gravity, the usual pseudo-static seismic coefficient.
"""

import csv
import hashlib
import math
from pathlib import Path

from . import regolith
from .constants import R_MOON_M

G_MOON = regolith.G_SURFACE                   # 1.624 m/s^2
MOON_AREA_KM2 = 4.0 * math.pi * (R_MOON_M / 1000.0) ** 2

CATALOGUE_PATH = Path(__file__).resolve().parents[1] / "data" / "nakamura_1979_sm_locations.csv"
CATALOGUE_SHA256 = "151307757fd66017c3e71dda2db27be4f27c58012a869b56763c0305d86759b5"
OBSERVATION_YEARS = 8.0       # "28 shallow moonquake events ... during the eight years" (S-OBERST-NAKAMURA-1992)

# Seismic moment (N m) of each event, keyed by (year, day of year): S-OBERST-1987 via S-RUIZ-2022 Table 1.
# The table's coordinates match the PDS file except two signs and one digit lost in its print.
MOMENT_NM = {
    (1971, 107): 4.4e14, (1971, 140): 6.6e13, (1971, 192): 5.2e13,
    (1972, 2): 2.3e14, (1972, 261): 1.1e13, (1972, 341): 1.9e13, (1972, 344): 1.2e13,
    (1973, 39): 5.5e12, (1973, 72): 6.6e14, (1973, 171): 1.3e14, (1973, 274): 3.4e13,
    (1974, 54): 4.7e12, (1974, 86): 1.5e13, (1974, 109): 1.0e13, (1974, 149): 6.3e13, (1974, 192): 2.5e14,
    (1975, 3): 1.6e15, (1975, 12): 1.1e14, (1975, 13): 1.0e13, (1975, 44): 1.9e13, (1975, 127): 2.9e13,
    (1975, 147): 2.3e13, (1975, 314): 4.8e13,
    (1976, 4): 4.2e13, (1976, 12): 1.1e14, (1976, 66): 3.0e14, (1976, 68): 5.6e13, (1976, 137): 1.3e13,
}
# Moment magnitudes as printed in S-RUIZ-2022 Table 1, same keys, used only as a check.
RUIZ_MW = {
    (1971, 107): 3.7, (1971, 140): 3.2, (1971, 192): 3.1, (1972, 2): 3.5, (1972, 261): 2.7,
    (1972, 341): 2.8, (1972, 344): 2.7, (1973, 39): 2.5, (1973, 72): 3.8, (1973, 171): 3.4,
    (1973, 274): 3.0, (1974, 54): 2.4, (1974, 86): 2.8, (1974, 109): 2.6, (1974, 149): 3.2,
    (1974, 192): 3.6, (1975, 3): 4.1, (1975, 12): 3.3, (1975, 13): 2.6, (1975, 44): 2.8,
    (1975, 127): 2.9, (1975, 147): 2.9, (1975, 314): 3.1, (1976, 4): 3.0, (1976, 12): 3.3,
    (1976, 66): 3.6, (1976, 68): 3.1, (1976, 137): 2.7,
}
N9_KEY = (1973, 72)          # the south-polar event (Nakamura's N9)

# --- S-OBERST-NAKAMURA-1992 -------------------------------------------------------------------
# Eq. (1): log10 N = -1.8 mb + 7.8, N = cumulative shallow moonquakes per year per 10^6 km^2 with
# body-wave magnitude above mb (mb from radiated energy, mb = (log E + 1.2)/2.4). The text then says
# a base at a random site has "approximately one in 400 years" for mb > 4.5 within 100 km.
ON1992_A, ON1992_B = 7.8, 1.8
ON1992_STATED_YEARS = 400.0
ON1992_LARGEST_MB = 5.0       # "greater than 5", the largest event of the eight years

# --- S-RUIZ-2022: PSHA at the Apollo 17 site (20.19 N, 30.76 E) --------------------------------
RUIZ = {
    "site": "Apollo 17 landing site, Taurus-Littrow Valley",
    "fault": "Lee-Lincoln lobate scarp, 14 km long, dip 30 deg, 1 km deep; site 5.8-15.6 km from it",
    "mmax_wells_coppersmith": 6.4, "fault_length_km": 14.0,
    "b_value": (1.04, 0.83, 1.25), "mc": 3.1, "vs30_m_s": 90.0,
    "gmpes": "Earth equations: ASK-14 (weight 0.31) and a blend of BO-07, AKK-10, AB-11, ZR-19 (0.69)",
    "pga_475yr_cm_s2": 151.9, "rate_475yr": 0.0021,
    "pga_max_near_fault_cm_s2": 280.0,
    "sa_02s_475yr_cm_s2": 297.9,
    "deagg_pga_475yr": {"mean_mw": 4.68, "mean_r_km": 7.8, "mean_epsilon": 5.5},
    "deagg_sa02_475yr": {"mean_mw": 4.63, "mean_r_km": 8.4, "mean_epsilon": 6.9},
}
# --- S-PATINO-2023: habitat response to the S-RUIZ-2022 spectra ---------------------------------
PATINO_RETURN_YEARS = (75, 475, 970, 2475)            # 50, 10, 5, 2% in 50 years
PATINO_TENSILE_MPA = (2.55, 3.53, 4.03, 4.97)          # peak tensile stress, modal spectral analysis
PATINO_TENSILE_PCT = (45.54, 63.04, 71.96, 88.75)      # of the sulfur concrete's tensile strength
PATINO_FIRST_MODE_HZ = 1.20
# Peak accelerations actually recorded by Apollo for shallow moonquakes, 490-2930 km away (Table 2)
APOLLO_RECORDED_PGA_M_S2 = (2.80e-8, 3.96e-7)
APOLLO_RECORDED_DISTANCE_KM = (490.0, 2930.0)

# --- S-WATTERS-2024 (Sects. 2 to 5, Table 1, Figs. 7 and 12) ------------------------------------
WATTERS_2024 = {
    "source_event": "N9 (1973 day 72), plausibly on the de Gerlache lobate scarp",
    "scarp_lat_lon": (-88.02, 300.95),  # the largest scarp of the cluster (deg, east)
    "scarp_length_m": 4030.0,           # with the next three from Table 1
    "scarp_dip_deg": 30.0,
    "scarp_depth_m": 1000.0,            # of the fault's lower end
    "scarp_slip_m": 160.0,              # all of it in one event, so the moment is an upper limit
    "scarp_shear_modulus_pa": 1.0e8,    # of near-surface regolith
    "scarp_moment_nm": 1.29e17,
    "scarp_mw": 5.3,                    # moonquake that could form the de Gerlache scarp
    "n9_mb_range": (5.0, 5.6),          # body-wave magnitudes that they quote for N9
    "strong_shaking_km": 40.0,          # strong to moderate shaking at least this far from the source
    "light_shaking_km": 50.0,           # moderate to light beyond about this
    "landslide_cohesion_pa": 100.0,     # regolith cohesion "on the order of 0.1 kPa"
    "k_1m_slab_over_30deg": 0.023,      # "~2.3% g", friction angle 30 deg
    "scarp_distance_from_pole_km": 60.0,  # "less than 60 km from the pole"
}

# Pseudo-static parameters
FRICTION_COEFFICIENTS = (0.3, 0.5, 0.7)   # dry contact, footing on regolith: assumed range
SLOPE_PROFILES = (("reference", None, None), ("low", None, None), ("watters", 100.0, 30.0))

CR1 = (-89.4394, 222.8065)                # latitude, east longitude (deg)


# --- catalogue ----------------------------------------------------------------------------------
def moment_magnitude(m0_nm):
    """Hanks and Kanamori (1979), as S-RUIZ-2022 Eq. (2): Mw = 2/3 (log10 M0 - 9.05)."""
    return 2.0 / 3.0 * (math.log10(m0_nm) - 9.05)


def load_catalogue(path=CATALOGUE_PATH, check_digest=True):
    raw = Path(path).read_bytes()
    if check_digest and hashlib.sha256(raw).hexdigest() != CATALOGUE_SHA256:
        raise ValueError("shallow moonquake table differs from the NASA PDS copy")
    rows = []
    for r in csv.DictReader(raw.decode("ascii").splitlines()):
        key = (int(r["Year"]), int(r["Day"]))
        m0 = MOMENT_NM[key]
        rows.append({"year": key[0], "day": key[1],
                     "lat": float(r["Lat"]) if r["Lat"] else None,
                     "lon": float(r["Long"]) if r["Long"] else None,
                     "nakamura_mag": float(r["Magnitude"]), "m0_nm": m0,
                     "mw": moment_magnitude(m0), "comment": r["Comments"]})
    if len(rows) != 28 or {(r["year"], r["day"]) for r in rows} != set(MOMENT_NM):
        raise ValueError("catalogue does not match the 28 events with published moments")
    return rows


def b_value(mags, mc, dm=0.1):
    """Aki (1965) maximum-likelihood b with the binning correction, and the Shi and Bolt (1982)
    standard error, for magnitudes rounded to dm and at or above mc. Returns (b, sigma_b, n)."""
    sel = [round(m / dm) * dm for m in mags]
    sel = [m for m in sel if m >= mc - 1e-9]
    n = len(sel)
    mean = sum(sel) / n
    b = math.log10(math.e) / (mean - (mc - dm / 2.0))
    sigma = 2.30 * b * b * math.sqrt(sum((m - mean) ** 2 for m in sel) / (n * (n - 1)))
    return b, sigma, n


def rate_density(mw, rows=None, mc=3.1, b=None):
    """Shallow moonquakes per year per km^2 with moment magnitude >= mw, if they occur anywhere on
    the Moon with equal probability (the S-OBERST-NAKAMURA-1992 assumption)."""
    rows = rows or load_catalogue()
    mws = [r["mw"] for r in rows]
    if b is None:
        b = b_value(mws, mc)[0]
    n_mc = sum(1 for m in mws if round(m, 1) >= mc - 1e-9)
    return n_mc / OBSERVATION_YEARS / MOON_AREA_KM2 * 10.0 ** (-b * (mw - mc))


def chance_within(mw, radius_km, years, density=None):
    """Probability of at least one event >= mw within radius_km of a site in the given years."""
    lam = (density if density is not None else rate_density(mw)) * math.pi * radius_km ** 2 * years
    return 1.0 - math.exp(-lam)


def surface_distance_km(lat1, lon1, lat2, lon2, radius_km=R_MOON_M / 1000.0):
    p1, p2 = math.radians(lat1), math.radians(lat2)
    c = math.sin(p1) * math.sin(p2) + math.cos(p1) * math.cos(p2) * math.cos(math.radians(lon2 - lon1))
    return radius_km * math.acos(max(-1.0, min(1.0, c)))


def on1992_rate(mb):
    """S-OBERST-NAKAMURA-1992 Eq. (1): events per year per 10^6 km^2 with body-wave magnitude > mb."""
    return 10.0 ** (ON1992_A - ON1992_B * mb)


# --- consequences at lunar gravity ---------------------------------------------------------------
def sliding_threshold(mu, g=G_MOON):
    """Horizontal acceleration (m/s^2) at which an unanchored rigid object starts to slide."""
    return mu * g


def slope_yield_k(slope_deg, depth_m, profile="reference", cohesion_pa=None, friction_deg=None):
    """Pseudo-static yield coefficient of an infinite regolith slope.

    Slab of vertical thickness depth_m on a plane parallel to the surface, weight per unit horizontal
    area W = regolith.overburden(depth). Horizontal inertia k W acts down-slope. Factor of safety 1 gives
        k = (c + W cos^2(b) tan(phi) - W cos(b) sin(b)) / (W cos(b) (cos(b) + sin(b) tan(phi))).
    Cohesion and friction come from the regolith profile at the slab base unless given.
    k <= 0 means the slope already fails under gravity alone.
    """
    beta = math.radians(slope_deg)
    w = regolith.overburden(depth_m)
    c = regolith.cohesion(depth_m, profile) if cohesion_pa is None else cohesion_pa
    phi = math.radians(regolith.friction_angle(depth_m, profile) if friction_deg is None else friction_deg)
    t = math.tan(phi)
    num = c + w * math.cos(beta) ** 2 * t - w * math.cos(beta) * math.sin(beta)
    den = w * math.cos(beta) * (math.cos(beta) + math.sin(beta) * t)
    return num / den


def slope_table(slopes=(10, 20, 25, 30, 32, 35, 40, 45), depths=(0.3, 1.0, 3.0)):
    out = []
    for name, c, phi in SLOPE_PROFILES:
        prof = "low" if name == "watters" else name
        for z in depths:
            ks = [slope_yield_k(s, z, prof, c, phi) for s in slopes]
            out.append({"profile": name, "depth_m": z, "slopes_deg": list(slopes),
                        "yield_k": [round(k, 4) for k in ks]})
    return out


# --- checks -------------------------------------------------------------------------------------
def checks(rows=None):
    rows = rows or load_catalogue()
    out = []

    def add(name, value, expected, ok, note=""):
        out.append({"check": name, "value": value, "expected": expected, "ok": bool(ok), "note": note})

    worst = max(abs(round(r["mw"], 1) - RUIZ_MW[(r["year"], r["day"])]) for r in rows)
    add("Mw from Oberst's moments vs Ruiz 2022 Table 1", f"largest difference {worst:.1f}", "0.0", worst < 0.05)
    b, sb, n = b_value([r["mw"] for r in rows], 3.1)
    rb, lo, hi = RUIZ["b_value"]
    add("b value of the 28 events, Mw >= 3.1 (Aki maximum likelihood)", f"{b:.2f} +/- {sb:.2f} ({n} events)",
        f"{rb} (range {lo}-{hi})", abs(b - rb) <= max(sb, hi - rb),
        "the paper's estimator is not reproduced exactly; within one standard error")
    rate = len(rows) / OBSERVATION_YEARS
    add("Detected shallow moonquakes per year", f"{rate:.1f}", "about 4 (Ruiz 2022)", 3.0 <= rate <= 5.0)
    mmax = 5.08 + 1.16 * math.log10(RUIZ["fault_length_km"])
    add("Wells-Coppersmith Mmax for a 14 km rupture", f"{mmax:.2f}", RUIZ["mmax_wells_coppersmith"],
        abs(mmax - RUIZ["mmax_wells_coppersmith"]) < 0.05)
    add("475-year return period vs annual rate in Ruiz Fig. 7", f"{1 / 475:.5f}", RUIZ["rate_475yr"],
        abs(1 / 475 - RUIZ["rate_475yr"]) < 5e-5)
    tr = [-50.0 / math.log(1.0 - p) for p in (0.5, 0.1, 0.05, 0.02)]
    add("Return periods for 50/10/5/2% in 50 years (Patino 2023)", "/".join(f"{t:.0f}" for t in tr),
        "/".join(str(t) for t in PATINO_RETURN_YEARS), all(abs(t - e) / e < 0.05 for t, e in zip(tr, PATINO_RETURN_YEARS)),
        "the paper rounds 72 and 975 years to 75 and 970")
    per_site = on1992_rate(4.5) * math.pi * 100.0 ** 2 / 1e6
    add("Oberst-Nakamura Eq. (1): one mb > 4.5 within 100 km every ... years", f"{1 / per_site:.0f}",
        f"about {ON1992_STATED_YEARS:.0f} (their text)", abs(1 / per_site - ON1992_STATED_YEARS) / ON1992_STATED_YEARS < 0.3,
        "Eq. (1) gives about 1 in 64 years; their Fig. 1 data points give about 1 in 400. The equation "
        "follows the largest events and lies above the incomplete small-event data, so the two disagree")
    k = slope_yield_k(31.0, 1.0, "low", WATTERS_2024["landslide_cohesion_pa"], 30.0)
    add("1 m regolith slab on a 31 deg slope, c 0.1 kPa, phi 30 deg: yield k", f"{k:.3f}",
        f"about {WATTERS_2024['k_1m_slab_over_30deg']} on slopes above 30 deg (Watters 2024)",
        0.5 <= k / WATTERS_2024["k_1m_slab_over_30deg"] <= 2.0,
        "their Eq. (4) gives 0.037 at 30 deg and 0.017 at 31 deg")
    q = WATTERS_2024
    m0 = (q["scarp_shear_modulus_pa"] * q["scarp_slip_m"] * q["scarp_length_m"] * q["scarp_depth_m"]
          / math.sin(math.radians(q["scarp_dip_deg"])))
    add("Moment and Mw of one slip that forms the de Gerlache scarp (Watters 2024, Table 1)",
        f"{m0:.2e} N m, Mw {moment_magnitude(m0):.1f}", f"{q['scarp_moment_nm']:.2e} N m, Mw about {q['scarp_mw']}",
        abs(m0 / q["scarp_moment_nm"] - 1.0) < 0.01 and abs(moment_magnitude(m0) - q["scarp_mw"]) <= 0.1)
    return out


# --- report -------------------------------------------------------------------------------------
def report():
    rows = load_catalogue()
    mws = [r["mw"] for r in rows]
    b, sb, n = b_value(mws, 3.1)
    dens = {m: rate_density(m, rows, b=b) for m in (3.5, 4.0, 4.5, 5.0, 5.5)}
    n9 = next(r for r in rows if (r["year"], r["day"]) == N9_KEY)
    nearest = sorted((surface_distance_km(*CR1, r["lat"], r["lon"]), r) for r in rows if r["lat"] is not None)
    chance = []
    for m in (4.0, 5.0):
        for radius in (50.0, 100.0):
            p = chance_within(m, radius, 100.0, dens[m])
            chance.append({"mw_at_least": m, "within_km": radius, "years": 100,
                           "probability": p, "once_per_years": 1.0 / (dens[m] * math.pi * radius ** 2)})
    pga = RUIZ["pga_475yr_cm_s2"] / 100.0
    pga_max = RUIZ["pga_max_near_fault_cm_s2"] / 100.0
    return {
        "task": "T21",
        "basis": "Apollo shallow-moonquake record and published hazard results; no ground-motion simulation",
        "catalogue": {"events": len(rows), "years": OBSERVATION_YEARS, "mw_range": [min(mws), max(mws)],
                      "b_value": b, "b_sigma": sb, "events_mw_ge_3_1": n,
                      "largest": max(rows, key=lambda r: r["mw"]),
                      "pds_sha256": CATALOGUE_SHA256},
        "rate_per_km2_yr": {str(k): v for k, v in dens.items()},
        "uniform_moon_chance_cr1": chance,
        "cr1": {"lat": CR1[0], "lon_e": CR1[1],
                "n9_epicentre_nakamura": [n9["lat"], n9["lon"]],
                "n9_distance_km": surface_distance_km(*CR1, n9["lat"], n9["lon"]),
                "n9_mw_from_moment": n9["mw"], "n9_nakamura_mag": n9["nakamura_mag"],
                "next_nearest_km": nearest[1][0],
                "distance_to_pole_km": surface_distance_km(*CR1, -90.0, 0.0),
                "de_gerlache_scarp_km": surface_distance_km(*CR1, *WATTERS_2024["scarp_lat_lon"]),
                "watters_2024": WATTERS_2024},
        "ruiz_2022": RUIZ,
        "patino_2023": {"return_years": PATINO_RETURN_YEARS, "tensile_mpa": PATINO_TENSILE_MPA,
                        "tensile_pct_of_strength": PATINO_TENSILE_PCT, "first_mode_hz": PATINO_FIRST_MODE_HZ,
                        "finding": "global stability lost for return periods above 475 years; one 75-year "
                                   "record already ruptured the pressurised shell in the time-history runs"},
        "apollo_recorded_pga_m_s2": APOLLO_RECORDED_PGA_M_S2,
        "apollo_recorded_distance_km": APOLLO_RECORDED_DISTANCE_KM,
        "lunar_gravity": {"g_m_s2": G_MOON,
                          "ruiz_475yr_pga_over_g": pga / G_MOON, "ruiz_near_fault_pga_over_g": pga_max / G_MOON,
                          "sliding_threshold_m_s2": {str(mu): sliding_threshold(mu) for mu in FRICTION_COEFFICIENTS}},
        "slopes": slope_table(),
        "checks": checks(rows),
    }


if __name__ == "__main__":
    import json
    data = report()
    out = Path(__file__).resolve().parents[1] / "outputs" / "seismic.json"
    out.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8", newline="\r\n")
    for c in data["checks"]:
        print(("ok   " if c["ok"] else "WARN ") + c["check"] + ": " + str(c["value"]) + " vs " + str(c["expected"]))
