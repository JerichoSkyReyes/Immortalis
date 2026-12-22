"""Radiation dose against regolith cover on the Moon (task T20, standard library only).

No particle transport runs here. The module keeps published dose-versus-shielding results,
interpolates them, converts shielding mass (g/cm2) to cover thickness (m) with WorldSim's own
regolith density and adds up the dose of a stay on the surface.

Sources (DATA_SOURCES.md):
  S-MATTHIAE-BERGER-2024  Geant4 11.0 with the ICRP male voxel phantom in a 0.5 g/cm2 suit on regolith,
                          under a half-sphere regolith shelter of 2 m inner radius. GCR at solar minimum
                          (maximum GCR intensity), Z = 1-26. Solar particle events (SPE) as Band-function
                          spectra (Tylka et al. 2010). Text, Tables 1-3 and the Summary were read.
  S-ZHANG-2020-LND        Chang'E 4 Lunar Lander Neutrons and Dosimetry, Jan-Feb 2019 (low solar activity)
  S-NEALY-1988            NASA TP-2869, BRYNTRN slab and habitat doses for three large flares, 5 cm tissue
  S-SIMONSEN-NEALY-1991   NASA TP-3079, GCR solar-minimum doses in regolith-covered habitats
  S-NASA-STD-3001-2023    NASA-STD-3001 Volume 1 Revision C, section 4.8: dose limits and the quantities they use

Thickness convention: "regolith g/cm2" is the mass of regolith above the person, on top of the
0.5 g/cm2 suit that every S-MATTHIAE-BERGER-2024 case includes. 0 means suit only.
"""

import math

from . import regolith

DAYS_PER_YEAR = 365.25
HOURS_PER_YEAR = DAYS_PER_YEAR * 24.0

# --- galactic cosmic rays (GCR), solar minimum ---------------------------------------------------
# Effective dose equivalent from particle fluence and ICRP conversion coefficients, mSv/year.
# S-MATTHIAE-BERGER-2024 Table 2: suit only 299 +/- 6 (Hayatsu and Naito rows); 1, 10, 30, 60 g/cm2:
# 288 +/- 6, 228 +/- 4, 212 +/- 3, 213 +/- 2 (Dobynde and Guo row). The paper interpolated 30 and 60
# between its simulated thicknesses (0, 1, 5, 10, 20, 45, 90, 180 g/cm2).
GCR_EFFECTIVE_MSV_YR = ((0.0, 299.0), (1.0, 288.0), (10.0, 228.0), (30.0, 212.0), (60.0, 213.0))
# Whole-body dose equivalent in the phantom, mSv/day (section 3.2 and Summary): 0.84 with the suit
# only, a local minimum of 0.6 "at around 20 g/cm2", 0.65 at 90 and 0.55 at 180 g/cm2. The paper
# notes that the maximum near 90 g/cm2 is poorly resolved because 45, 90 and 180 were the only
# thick cases. It agrees with the conversion-coefficient result within 2% (suit) and 10% (180).
GCR_WHOLE_BODY_MSV_D = ((0.0, 0.84), (20.0, 0.60), (90.0, 0.65), (180.0, 0.55))
# Whole-body absorbed dose, mGy/day: 0.25 with the suit, about 0.28 between 40 and 90 g/cm2, and
# "hardly reaches values below the initial 0.25" at 180 g/cm2. Absorbed dose barely changes.
GCR_ABSORBED_MGY_D = ((0.0, 0.25), (40.0, 0.28), (90.0, 0.28))
# Spread between recent models: Dobynde and Guo (2024) and Naito et al. (2020) are 40-50% above
# S-MATTHIAE-BERGER-2024 (its section 3.3). Used as the upper end of a design range.
GCR_MODEL_SPREAD = 1.5
# Solar maximum vs minimum: Burahmah and Heilbronn (2023) behind 2.33 g/cm2 Al, 260.8 vs 762.1 uSv/d,
# as listed in S-MATTHIAE-BERGER-2024 Table 2.
GCR_SOLAR_MAX_OVER_MIN = 260.8 / 762.1

# Other GCR results kept for comparison, mSv/year unless noted
GCR_COMPARISON = (
    {"source": "Dobynde and Guo 2024 (via S-MATTHIAE-BERGER-2024 Table 2)", "shield": "Al",
     "points": ((1.0, 411.0), (10.0, 349.0), (30.0, 311.0), (60.0, 322.0))},
    {"source": "Naito et al. 2020 (via S-MATTHIAE-BERGER-2024 Table 2)", "shield": "none",
     "points": ((0.0, 416.0),)},
    {"source": "Hayatsu et al. 2008, H*(10) (via S-MATTHIAE-BERGER-2024 Table 2)", "shield": "none",
     "points": ((0.0, 310.0),)},
    {"source": "Nealy et al. 1989 BFO, old quality factor (S-SIMONSEN-NEALY-1991 Table 5)",
     "shield": "regolith", "points": ((75.0, 120.0), (112.5, 100.0))},
)

# Chang'E 4 LND, January-February 2019 (S-ZHANG-2020-LND, Table 1 and Results), thin silicon detector
# behind about 1 g/cm2 of Al-equivalent lander and instrument structure.
LND = {
    "charged_si_ugy_h": (10.2, 0.9),
    "neutral_si_ugy_h": (3.1, 0.5),
    "total_si_ugy_h": (13.2, 0.7),
    "charged_dose_equivalent_usv_h": (57.1, 10.6),  # Si to water x1.30, mean quality factor 4.3 +/- 0.7
    "mean_quality_factor": (4.3, 0.7),
}
# The same quantity from the S-MATTHIAE-BERGER-2024 model (Table 3): 64.7 +/- 0.8 uSv/h in tissue.
MODEL_THIN_TISSUE_CHARGED_USV_H = (64.7, 0.8)

# --- solar particle events (SPE) -----------------------------------------------------------------
# Red bone marrow (blood-forming organs, BFO) gray-equivalent for the whole event, mGy-Eq.
# 4 August 1972, S-MATTHIAE-BERGER-2024 Table 2: 533 +/- 6, 88 +/- 2, 37 +/- 1, 14.3 +/- 0.8.
SPE_1972_BFO_MGY_EQ = ((0.0, 533.0), (5.0, 88.0), (10.0, 37.0), (20.0, 14.3))
# Sum of the 19-24 October 1989 events, NASA's design reference SPE. Only stated in the text, so
# approximate: suit only "comparable" to 1972 (about 0.5 Gy-Eq), "right on the limit" (250) at 4 g/cm2,
# 125 needs "about 10 g/cm2". The figure was not digitised.
SPE_OCT1989_BFO_MGY_EQ_APPROX = ((0.0, 500.0), (4.0, 250.0), (10.0, 125.0))
# NASA 1988 values for 1972 read off its Figure 5 by S-MATTHIAE-BERGER-2024 (Table 2), converted to mSv:
NASA1988_1972_BFO_MSV = ((0.0, 4000.0), (5.0, 1900.0), (10.0, 860.0), (20.0, 230.0))
# S-NEALY-1988 Table II, BFO (5 cm tissue) rem, BRYNTRN, regolith 1.5 g/cm3: slab, cylinder centre,
# sphere centre at 50 cm (75 g/cm2) and 100 cm (150 g/cm2) of regolith.
NEALY1988_TABLE2_REM = {
    "Feb 1956": {75.0: (13.30, 7.48, 7.04), 150.0: (5.55, 2.70, 2.94)},
    "Nov 1960": {75.0: (3.59, 1.60, 1.90), 150.0: (0.43, 0.16, 0.23)},
    "Aug 1972": {75.0: (0.56, 0.25, 0.30), 150.0: (0.07, 0.03, 0.04)},
}

# --- limits ----------------------------------------------------------------------------------------
# All from S-NASA-STD-3001-2023, read directly.
# Table 4.8-1, 30-day limits for non-cancer effects, mGy-Eq (S-MATTHIAE-BERGER-2024 Table 1 quotes the same).
LIMIT_30D_MGY_EQ = {"lens": 1000.0, "skin": 1500.0, "bfo": 250.0, "circulatory": 250.0}
# V1 4030: total career effective dose from spaceflight, the same for all ages and sexes. NASA computes it
# with its own quality factor and a 35-year-old female model. The table above holds whole-body dose
# equivalent in a male phantom, so days to this limit are a comparison and not NASA's own calculation.
CAREER_LIMIT_MSV = 600.0
# V1 4031: effective dose behind the design's shielding from the reference event (sum of October 1989).
# The stored event doses are for the blood-forming organs, so nothing here is tested against it.
SPE_DESIGN_LIMIT_MSV = 250.0
# V1 4033: cosmic-ray effective dose rate inside systems that support a crew for more than 60 days,
# at the 2009 solar minimum, in mSv/day.
GCR_DESIGN_LIMIT_MSV_D = {"free_space": 1.3, "planetary_surface": 0.9}

# Placed (piled) cover density. NASA's 1988 and 1991 studies assumed 1.5 g/cm3 (reported range 0.8-2.15).
# moonbase.py uses 1734 kg/m3 (Project Chrono example); natural ground below 1 m is about 1.9 g/cm3.
PLACED_DENSITY_KG_M3 = 1500.0


def _interp(points, x, log=False):
    """Piecewise interpolation inside the published range; None outside it."""
    if x < points[0][0] - 1e-12 or x > points[-1][0] + 1e-12:
        return None
    for (x0, y0), (x1, y1) in zip(points, points[1:]):
        if x0 - 1e-12 <= x <= x1 + 1e-12:
            t = 0.0 if x1 == x0 else (x - x0) / (x1 - x0)
            if log:
                return math.exp(math.log(y0) + t * (math.log(y1) - math.log(y0)))
            return y0 + t * (y1 - y0)
    return points[-1][1]


def gcr_effective_msv_yr(g_cm2):
    """GCR effective dose equivalent at solar minimum, mSv/year (0-60 g/cm2 regolith)."""
    return _interp(GCR_EFFECTIVE_MSV_YR, g_cm2)


def gcr_whole_body_msv_d(g_cm2):
    """GCR whole-body dose equivalent at solar minimum, mSv/day (0-180 g/cm2 regolith)."""
    return _interp(GCR_WHOLE_BODY_MSV_D, g_cm2)


def spe_1972_bfo_mgy_eq(g_cm2):
    """August 1972 event, BFO gray-equivalent, mGy-Eq (0-20 g/cm2; exponential between points)."""
    return _interp(SPE_1972_BFO_MGY_EQ, g_cm2, log=True)


def spe_oct1989_bfo_mgy_eq(g_cm2):
    """October 1989 reference event, approximate BFO gray-equivalent, mGy-Eq (0-10 g/cm2)."""
    return _interp(SPE_OCT1989_BFO_MGY_EQ_APPROX, g_cm2, log=True)


def g_cm2_for_dose(points, target):
    """Shielding at which an exponentially interpolated, falling dose table reaches `target`."""
    for (x0, y0), (x1, y1) in zip(points, points[1:]):
        if y0 >= target >= y1:
            return x0 + (x1 - x0) * math.log(y0 / target) / math.log(y0 / y1)
    return None


# --- cover thickness ------------------------------------------------------------------------------

def natural_g_cm2(depth_m):
    """Regolith mass above `depth_m` in undisturbed ground, g/cm2 (regolith.density profile)."""
    return regolith.overburden(depth_m) / regolith.G_SURFACE / 10.0


def natural_depth_m(g_cm2, tol=1e-9):
    """Depth in undisturbed ground that holds `g_cm2` of regolith above it."""
    lo, hi = 0.0, 1.0
    while natural_g_cm2(hi) < g_cm2:
        hi *= 2.0
    while hi - lo > tol:
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if natural_g_cm2(mid) < g_cm2 else (lo, mid)
    return 0.5 * (lo + hi)


def placed_g_cm2(thickness_m, density_kg_m3=PLACED_DENSITY_KG_M3):
    """Mass of a piled layer of constant density, g/cm2 (1 g/cm2 = 10 kg/m2)."""
    return thickness_m * density_kg_m3 / 10.0


def placed_thickness_m(g_cm2, density_kg_m3=PLACED_DENSITY_KG_M3):
    return g_cm2 * 10.0 / density_kg_m3


# --- a stay on the surface ------------------------------------------------------------------------

def stay_dose_msv(days, inside_g_cm2, eva_hours_per_day=0.0, eva_g_cm2=0.0, spread=1.0):
    """GCR whole-body dose equivalent of a stay at solar minimum, mSv.

    Time inside sits behind `inside_g_cm2` of regolith, EVA time behind `eva_g_cm2` (0 = suit only).
    `spread` scales the result (1 = S-MATTHIAE-BERGER-2024, GCR_MODEL_SPREAD = upper model).
    """
    inside = gcr_whole_body_msv_d(inside_g_cm2)
    eva = gcr_whole_body_msv_d(eva_g_cm2)
    if inside is None or eva is None:
        raise ValueError("shielding outside the published 0-180 g/cm2 range")
    f_eva = eva_hours_per_day / 24.0
    return days * ((1.0 - f_eva) * inside + f_eva * eva) * spread


def gcr_rate_against_design_limit(points_g_cm2=(0.0, 20.0, 90.0, 180.0)):
    """Cosmic-ray rate at the published shielding points beside NASA's surface design limit, mSv/day."""
    limit = GCR_DESIGN_LIMIT_MSV_D["planetary_surface"]
    rows = []
    for g in points_g_cm2:
        rate = gcr_whole_body_msv_d(g)
        rows.append({"g_cm2": g, "msv_day": rate, "upper_msv_day": round(rate * GCR_MODEL_SPREAD, 3)})
    return {"limit_msv_day": limit, "applies_to": "systems that support a crew for more than 60 days",
            "points": rows}


def cover_table(thicknesses_m=(0.0, 0.025, 0.05, 0.10, 0.20, 0.50, 0.75, 1.0, 1.2),
                density_kg_m3=PLACED_DENSITY_KG_M3):
    """Doses under piled cover of constant density, with the natural-ground depth for the same mass."""
    rows = []
    for t in thicknesses_m:
        g = placed_g_cm2(t, density_kg_m3)
        wb = gcr_whole_body_msv_d(g)
        rows.append({
            "cover_m": t, "g_cm2": g, "same_mass_natural_depth_m": natural_depth_m(g),
            "gcr_effective_msv_yr": gcr_effective_msv_yr(g),
            "gcr_whole_body_msv_yr": None if wb is None else wb * DAYS_PER_YEAR,
            "gcr_whole_body_upper_msv_yr": None if wb is None else wb * DAYS_PER_YEAR * GCR_MODEL_SPREAD,
            "days_to_career_limit": None if wb is None else CAREER_LIMIT_MSV / wb,
            "spe_1972_bfo_mgy_eq": spe_1972_bfo_mgy_eq(g),
            "spe_oct1989_bfo_mgy_eq_approx": spe_oct1989_bfo_mgy_eq(g),
        })
    return rows


def checks():
    """Consistency checks between the stored numbers and the statements in the sources."""
    out = []

    def add(name, value, expected, ok, note):
        out.append({"check": name, "value": value, "expected": expected, "ok": bool(ok), "note": note})

    model, mu = MODEL_THIN_TISSUE_CHARGED_USV_H
    lnd, sig = LND["charged_dose_equivalent_usv_h"]
    add("LND charged dose equivalent vs Geant4 model, uSv/h", model, lnd,
        abs(model - lnd) <= math.hypot(sig, mu), "S-ZHANG-2020-LND vs S-MATTHIAE-BERGER-2024 Table 3")
    yr = GCR_WHOLE_BODY_MSV_D[0][1] * DAYS_PER_YEAR
    add("Suit-only whole-body GCR, mSv/year", round(yr, 1), 310.0, abs(yr - 310.0) < 5.0, "paper: about 310")
    drop = 1.0 - GCR_WHOLE_BODY_MSV_D[-1][1] / GCR_WHOLE_BODY_MSV_D[0][1]
    add("Reduction by 180 g/cm2 of regolith", round(drop, 3), 0.35, abs(drop - 0.35) < 0.01,
        "Summary says 35%; the abstract's 25% does not match its own 0.84 and 0.55 mSv/d")
    g250 = g_cm2_for_dose(SPE_1972_BFO_MGY_EQ, LIMIT_30D_MGY_EQ["bfo"])
    add("1972 event: regolith for the 250 mGy-Eq BFO limit, g/cm2", round(g250, 2), "below 4",
        g250 < 4.0, "paper: above 4 g/cm2 all organ doses fall below the 30-day limits")
    ratios = [round(n / m, 1) for (_, n), (_, m) in zip(NASA1988_1972_BFO_MSV, SPE_1972_BFO_MGY_EQ)]
    add("NASA 1988 / Geant4 2024, 1972 BFO at 0, 5, 10, 20 g/cm2", ratios, "about 8 to over 20",
        min(ratios) > 5.0, "older transport and quality factors; paper section 3.3")
    dg = dict(GCR_COMPARISON[0]["points"])
    r = [round(dg[x] / gcr_effective_msv_yr(x), 2) for x in (1.0, 10.0, 30.0, 60.0)]
    add("Dobynde and Guo 2024 / this table at 1, 10, 30, 60 g/cm2", r, "1.4 to 1.5",
        all(1.3 <= v <= 1.6 for v in r), "paper: 40-50% greater (Al instead of regolith)")
    return out


def report():
    """Everything the launcher shows, as one JSON-ready dict."""
    rows = cover_table()
    eva_case = {"days": 180, "inside_cover_m": 1.0, "eva_hours_per_day": 2.0}
    g_in = placed_g_cm2(eva_case["inside_cover_m"])
    eva_case["dose_msv"] = stay_dose_msv(180, g_in, 2.0)
    eva_case["dose_upper_msv"] = stay_dose_msv(180, g_in, 2.0, spread=GCR_MODEL_SPREAD)
    eva_case["suit_only_msv"] = stay_dose_msv(180, 0.0)
    spe_cover = {}
    for label, target in (("30-day BFO limit", LIMIT_30D_MGY_EQ["bfo"]), ("half the limit", LIMIT_30D_MGY_EQ["bfo"] / 2)):
        g72 = g_cm2_for_dose(SPE_1972_BFO_MGY_EQ, target)
        g89 = g_cm2_for_dose(SPE_OCT1989_BFO_MGY_EQ_APPROX, target)
        spe_cover[label] = {"aug1972_g_cm2": g72, "oct1989_g_cm2_approx": g89,
                            "oct1989_placed_cm": placed_thickness_m(g89) * 100.0}
    return {
        "task": "T20",
        "basis": "published dose-versus-shielding results; no transport calculation in WorldSim",
        "placed_density_kg_m3": PLACED_DENSITY_KG_M3,
        "lnd_measured": LND,
        "cover": rows,
        "spe_cover_needed": spe_cover,
        "stay_example": eva_case,
        "nealy1988_table2_rem": {k: {str(g): v for g, v in d.items()} for k, d in NEALY1988_TABLE2_REM.items()},
        "gcr_comparison": [dict(c, points=[list(p) for p in c["points"]]) for c in GCR_COMPARISON],
        "solar_max_over_min": GCR_SOLAR_MAX_OVER_MIN,
        "limits": {"source": "NASA-STD-3001 Volume 1 Revision C (2023), section 4.8",
                   "30_day_mgy_eq": LIMIT_30D_MGY_EQ, "career_msv": CAREER_LIMIT_MSV,
                   "design_event_msv": SPE_DESIGN_LIMIT_MSV, "gcr_design_msv_day": GCR_DESIGN_LIMIT_MSV_D},
        "gcr_rate_against_design_limit": gcr_rate_against_design_limit(),
        "checks": checks(),
    }


if __name__ == "__main__":
    import json
    import sys
    from pathlib import Path
    data = report()
    out = Path(__file__).resolve().parent.parent / "outputs" / "radiation.json"
    if "--print" in sys.argv:
        print(json.dumps(data, indent=1))
    else:
        out.write_text(json.dumps(data, indent=1) + "\n", encoding="utf-8", newline="\r\n")
        print("wrote", out)
