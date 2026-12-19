"""T15h. Recheck lunar dissipation using the original laser-ranging constraints.

The saved T15g scan uses rounded lower bounds on Q. Williams & Boggs (2015)
also give approximate upper limits on the quadrature response -Im k2. Test
both interpretations without changing the original fits or their selection.
"""
import argparse
import hashlib
import json
import math
from pathlib import Path

from . import creep, love, moon_creep, moon_love, moon_soft_layer as layer

EVIDENCE = layer.EVIDENCE.with_name("moon_laser.json")
# S-WILLIAMS-BOGGS-2015, sections 6.2, 6.5, 9 and Tables 4 and 7, R = 1738 km.
LONG_DAYS = (1095., 2190.)
LIMITS = (3.5e-4, 4.5e-4)
ANNUAL_MAS = (5.1, 1.1)
# Use the T15d fortnight and year and the paper's reference month.
SHORT_DAYS = (13.660791, 27.212, creep.YEAR_DAYS)
COLUMNS = ["Q1095", "loss1095", "Q2190", "loss2190"]
FINE_COLUMNS = COLUMNS + ["loss_fortnight", "loss_month", "loss_year"]


def annual_mas(fortnight, month, year):
    """Approximate annual longitude term in milliarcseconds, per section 6.2.

    The linear combination of loss terms in the paper gives arcseconds.
    """
    return 1000 * (8.5 * year - .2 * month - .1 * fortnight)


def loss_test(loss3, loss6):
    """The two approximate upper limits are one-sided and inclusive."""
    if not all(math.isfinite(x) and x >= 0 for x in (loss3, loss6)):
        raise ValueError("Invalid dissipation")
    return loss3 <= LIMITS[0] and loss6 <= LIMITS[1]


def response_row(models, fit, step, fine=False):
    """Return Q and -Im(k2) at both long periods and optionally three short losses."""
    mu = fit["mu_gpa"]
    soft = layer.soften(models[fit["model"]], fit["top_km"] * 1e3, None if mu is None else mu * 1e9)
    if fine:
        params = fit["params"]
    else:
        params = dict(alpha=fit["alpha"], zeta=moon_creep.ZETA,
                      log10_eta_basal=fit["log10_eta_layer"], log10_eta_mantle=fit["log10_eta_mantle"])

    def tide(days):
        k, _ = moon_creep.response(soft, params, days, h_max=step)
        q, loss = creep.quality(k)
        if not (math.isfinite(q) and math.isfinite(loss) and q >= 1 and loss > 0):
            raise ValueError("Expected a dissipative tidal response")
        return round(q, 7), round(loss, 13)

    values = [v for t in LONG_DAYS for v in tide(t)]
    if fine:
        values.extend(tide(t)[1] for t in SHORT_DAYS)
    return values


def source_hash():
    return hashlib.sha256(layer.EVIDENCE.read_bytes()).hexdigest()


def calculate():
    if not moon_love.have_table():
        raise FileNotFoundError("Need the VPREMOON table. See README.md for the fetch command.")
    if moon_creep.REF_RADIUS_M != 1738e3:
        raise ValueError("The reference radius changed")
    ev = layer.load_evidence()
    models = moon_creep.base_models(moon_love.read_table(moon_love.table_path()))
    scan = [response_row(models, row, ev["scan_step_m"]) for row in layer._rows(ev["scan"])]
    fine = [response_row(models, f, love.H_MAX, fine=True) for f in ev["fits"]]
    return dict(source="S-WILLIAMS-BOGGS-2015", scan_sha256=source_hash(),
                table_sha256=moon_love.VPREMOON["sha256"], reference_radius_m=moon_creep.REF_RADIUS_M,
                long_days=list(LONG_DAYS), short_days=list(SHORT_DAYS), scan_step_m=ev["scan_step_m"],
                fine_step_m=love.H_MAX, scan_columns=COLUMNS, fine_columns=FINE_COLUMNS,
                scan=scan, fine=fine)


def flags(row):
    """Compare the rounded Q bounds and direct loss bounds at identical periods."""
    q3, loss3, q6, loss6 = row[:4]
    if not all(math.isfinite(x) and x >= 1 for x in (q3, q6)):
        raise ValueError("Invalid Q")
    return (q3 >= moon_creep.Q_LOWER_BOUNDS[0][1] and q6 >= moon_creep.Q_LOWER_BOUNDS[1][1],
            loss_test(loss3, loss6))


def summary(record):
    ev = layer.load_evidence()
    if (record["scan_sha256"] != source_hash() or record["table_sha256"] != moon_love.VPREMOON["sha256"]
            or record["long_days"] != list(LONG_DAYS) or record["short_days"] != list(SHORT_DAYS)
            or record["reference_radius_m"] != 1738e3 or record["scan_step_m"] != ev["scan_step_m"]
            or record["fine_step_m"] != love.H_MAX or record["scan_columns"] != COLUMNS
            or record["fine_columns"] != FINE_COLUMNS or ev["columns"] != layer.COLUMNS):
        raise ValueError("Mismatched T15g inputs or columns")
    rows = layer._rows(ev["scan"])
    controls = {scale: 0 for scale in (0.99, 1., 1.01)}
    changes = []
    counts = {}
    for i, (fit, row) in enumerate(zip(rows, record["scan"], strict=True)):
        if len(row) != len(COLUMNS):
            raise ValueError("Invalid scan row")
        q_ok, loss_ok = flags(row)
        if not fit["matches_tidal_set"]:
            continue
        name = fit["model"]
        c = counts.setdefault(name, dict(candidates=0, original=0, same_period_Q=0, direct_loss=0))
        c["candidates"] += 1
        c["original"] += fit["meets_bounds"]
        c["same_period_Q"] += q_ok
        c["direct_loss"] += loss_ok
        for scale in controls:
            controls[scale] += row[1] <= scale * LIMITS[0] and row[3] <= scale * LIMITS[1]
        if fit["meets_bounds"] != q_ok or q_ok != loss_ok:
            changes.append(i)
    annual = []
    fine_pass = 0
    for _, row in zip(ev["fits"], record["fine"], strict=True):
        if len(row) != len(FINE_COLUMNS) or not all(math.isfinite(v) and v > 0 for v in row[4:]):
            raise ValueError("Invalid fine row")
        fine_pass += flags(row)[1]
        annual.append(annual_mas(*row[4:]))
    x, s = ANNUAL_MAS
    return dict(scan_total=len(rows), after_yearly_and_h2=counts, changed_scan_indices=changes,
                loss_counts_by_limit_multiplier=controls, fine_total=len(annual), fine_direct_pass=fine_pass, annual_mas=[min(annual), max(annual)],
                within_one_quoted_uncertainty=sum(abs(a-x) <= s for a in annual),
                within_two_quoted_uncertainties=sum(abs(a-x) <= 2*s for a in annual))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--recompute", action="store_true", help="Run the Love solver and store the response table")
    args = parser.parse_args()
    data = calculate() if args.recompute else json.loads(EVIDENCE.read_bytes())
    result = summary(data)
    if args.recompute:
        EVIDENCE.write_text(json.dumps(data, allow_nan=False, separators=(",", ":")) + "\n",
                            encoding="utf8", newline="\n")
    print(json.dumps(result, indent=2))
