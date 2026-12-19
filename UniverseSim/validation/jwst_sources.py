"""Perturb only the high-redshift galaxy contribution using BEACON III.

The factors below are ratios of luminosity densities. They are evaluated
at the nominal redshifts of two broad observational bins. No likelihood
is constructed from the two points or the external optical-depth limits.
"""
import argparse
import math
from pathlib import Path

from immortalis.cosmology import Background
from immortalis.ionizing_sources import IonizingSources, SourceReionization, LF_BOUWENS2021
from immortalis.parameters import get_parameters
from .qualification import read, write
from .ionizing_sources_check import FIDUCIAL, PARAMETER_SET

# Kreilgaard et al. 2026, arXiv:2604.17963v2, Table 3, Schechter rows.
# z, M*, phi* per cMpc^3, alpha, rho_1500(M < -17), lower and upper errors.
# The last three columns are in 10^25 erg s^-1 Hz^-1 cMpc^-3.
BEACON = ((7.5, -21.27, 3.55e-5, -2.18, 2.48, .25, .42),
          (10., -20.35, 2.25e-5, -2.16, .45, .07, .31))
# Genesini et al. 2026, arXiv:2603.22454, low-ell EE alone.
EE = (.0575, .0058, .0048)
# Thornton et al. 2026, arXiv:2612.07860v1, baseline model, 95% upper bound.
KSZ_LIMIT = .0686
SCENARIOS = ("bright_only", "same_multiplier", "schechter_tail")


def calibration(source, row, *, beta=-2., shift=0):
    """Compare in the survey frame, transforming the fixed engine faint cut.

    L_lambda ~ lambda**beta, so L_nu ~ lambda**(beta+2). The redshift
    dependent H(z) factor cancels between the two luminosity functions.
    """
    z, star, phi, slope, rho, lower, upper = row
    if shift not in (-1, 0, 1) or not math.isfinite(beta):
        raise ValueError("Invalid luminosity scenario")
    color = (1600. / 1500.) ** (beta + 2.)
    delta = 2.5 * math.log10(color)
    faint = source.m_lim + 5 * math.log10(
        source._dc_ratio(z, LF_BOUWENS2021["reference_cosmology"]))
    if faint + delta < -17:
        raise ValueError("Faint limit must include the BEACON integral")
    integrate = source.luminosity_density_schechter
    old = source.schechter(z)
    old_bright = integrate(*old, -17 - delta)
    old_total = integrate(*old, faint)
    measured = (rho + (upper if shift == 1 else -lower if shift == -1 else 0)) * 1e25
    new_bright = measured * color
    # The printed fit coefficients are rounded. Normalize exactly at -17.
    fit = integrate(star, phi, slope, -17)
    tail = integrate(star, phi, slope, faint + delta) / fit
    return dict(z=z, beta=beta, reference_limit_1600=faint, observed_1500=measured,
                integrated_fit_1500=fit, predicted_1500=old_bright / color,
                old_bright_fraction=old_bright / old_total, fit_bright_fraction=1 / tail,
                factors=dict(bright_only=1 + (new_bright - old_bright) / old_total,
                             same_multiplier=new_bright / old_bright,
                             schechter_tail=new_bright * tail / old_total))


class WeightedGalaxies:
    """Only the escaping galaxy rate changes. Preserve the quasar bands."""

    def __init__(self, source, nodes, scenario, edges=(6., 12.)):
        left, right = nodes
        if not edges[0] < left["z"] < right["z"] < edges[1]:
            raise ValueError("Non-increasing redshift knots")
        self.bg = source.bg
        self.source = source
        self.n_dot_quasars = source.n_dot_quasars
        self.knots = [(edges[0], 0.)] + [
            (row["z"], math.log(row["factors"][scenario])) for row in nodes
        ] + [(edges[1], 0.)]

    def factor(self, z):
        for (a, x), (b, y) in zip(self.knots, self.knots[1:]):
            if a <= z <= b:
                return math.exp(x + (z-a) / (b-a) * (y-x))
        return 1.

    def n_dot_galaxies(self, z):
        return self.source.n_dot_galaxies(z) * self.factor(z)


def observables(source, helium, step=.01):
    history = SourceReionization(source, helium_fraction=helium, step=step)
    tau = history.tau
    return dict(tau=tau, z_half=history.redshift_at(.5), z_full=history.redshift_at(1.),
                x_HI_7=history.x_HI(7.), x_HI_10=history.x_HI(10.),
                z_HeIII_full=history.redshift_at(1., "HeIII"),
                tau_minus_ee_center=tau-EE[0], below_ksz_upper=tau < KSZ_LIMIT)


def assess(out):
    ref = read(out / "ionizing_sources_check.json")
    if ref["parameter_set"] != PARAMETER_SET:
        raise ValueError("Mismatched reference cosmology")
    source = IonizingSources(Background(get_parameters(PARAMETER_SET)), **FIDUCIAL)
    helium = ref["helium_mass_fraction"]
    baseline = observables(source, helium)
    for name, key in (("tau", "tau"), ("z_half", "z_HII_half"), ("z_full", "z_HII_full")):
        if not math.isclose(baseline[name], ref["fiducial"]["summary"][key], abs_tol=1e-9):
            raise ValueError("Baseline differs from the saved source solution")
    nodes = [calibration(source, row) for row in BEACON]
    results = {}
    for scenario in SCENARIOS:
        series = WeightedGalaxies(source, nodes, scenario)
        nominal = observables(series, helium)
        finer = observables(series, helium, step=.005)
        variants = {}
        for label, beta, shift, edges in (
            ("both_low", -2., -1, (6., 12.)), ("both_high", -2., 1, (6., 12.)),
            ("blue", -2.5, 0, (6., 12.)), ("red", -1.5, 0, (6., 12.)),
            ("narrow", -2., 0, (7., 11.)), ("wide", -2., 0, (5., 14.)),
        ):
            rows = [calibration(source, row, beta=beta, shift=shift) for row in BEACON]
            variants[label] = observables(WeightedGalaxies(source, rows, scenario, edges), helium)
        results[scenario] = dict(nominal=nominal, variants=variants, finer=finer,
                                 tau_shift=nominal["tau"] - baseline["tau"])
    return dict(parameter_set=PARAMETER_SET, helium=helium, baseline=baseline,
                anchors=nodes, models=results, ee_interval=[EE[0]-EE[1], EE[0]+EE[2]],
                ksz_upper_95=KSZ_LIMIT, scope="Two survey bins. Sensitivity only. No refit.")


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("--out", type=Path, default=Path("runs"))
    args = cli.parse_args()
    report = assess(args.out)
    write(args.out / "jwst_sources.json", report)
    print(report["baseline"])
    for key, row in report["models"].items():
        print(key, row["nominal"])
