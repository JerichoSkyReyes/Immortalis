"""Why are the model's hydrogen ionization rates below the measured ones?

After island_size_check the model has 16% less ionizing light between galaxies
at z = 2.4-4.75 than Becker & Bolton 2013 (BB13) measure, and 32% less at z =
4.75. A rate is not seen directly. BB13 take the mean absorption of quasar light
in the Lyman-alpha forest and the temperature of the gas, and ask a simulation
which rate gives that absorption. This check looks at each of the three.

  absorption    above z = 4.5 BB13 rest on Becker et al. 2013, who used light
                close to the quasars there, where their estimate of the quasar's
                own light comes out too low (Bosman et al. 2022, Sect. 4.1). Two
                later sets of spectra, which share no quasar near z = 4.8,
                replace it: the regions of Becker et al. 2015 and the means of
                Bosman et al. 2022.
  temperature   Gaikwad et al. 2021 and Boera et al. 2019 instead of Becker et
                al. 2011 with an assumed slope with density of 1.4 +- 0.2.
  simulation    the rates other simulations give for the same absorption.

The first change goes into the fit. The second is a second fit. Further fits ask
what it would cost to put the model on the measured rates, and what the other
measured rates at z = 5 change.

  gap         the last fit beside the rates, one change at a time
  ladder      the fits: rates as before, newer absorption, measured gas as well
  variants    other rates, and the measured rates without their shared error
  profiles    kappa held at other values
  box         island_size_check's box once more with the new sources
  models      the best fit at full resolution against data that were not fitted

    python -m validation.rate_gap_check --cache FILE       # half an hour, 4 workers

RATE_GAP.md holds the results.
"""
import argparse
import math
import os
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.uv_background import SOLVER_VERSION
from . import gas_cloud_check as gc
from . import helium_fit_check as hf
from . import island_box as ib
from . import island_size_check as iz
from . import photon_count_check as pc
from . import quasar_light_check as ql
from . import rate_shape_check as rs
from . import small_cloud_check as sc
from . import source_fit_check as sf
from .igm_check import T0_DATA
from .qualification import read, write
from .uv_background_check import BB13_GAMMA

NAMES, SPACE, XI = pc.NAMES, pc.SPACE, pc.XI
I_K, I_CURVE = NAMES.index("kappa"), sc.I_CURVE
xs = pc.xs
LAST = "island_size_check.json"
_LN10 = math.log(10.0)


# -- absorption ------------------------------------------------------------------
Z_NEW = 4.5                        # Becker et al. 2013 are replaced above this redshift
# Becker et al. 2015 (arXiv:1407.4850), Table 2: middle and mean transmission of
# every region of 50 / h comoving Mpc in 23 quasars between z = 4.1 and 5.05.
BECKER2015 = (
    (4.113, 0.3936), (4.125, 0.4666), (4.134, 0.3536), (4.134, 0.4124), (4.143, 0.2964),
    (4.158, 0.2943), (4.166, 0.3496), (4.170, 0.2769), (4.170, 0.3874), (4.216, 0.3439),
    (4.223, 0.4019), (4.235, 0.2862), (4.242, 0.3131), (4.244, 0.2941), (4.244, 0.4253),
    (4.253, 0.4706), (4.269, 0.3374), (4.278, 0.2976), (4.282, 0.3828), (4.282, 0.4632),
    (4.329, 0.3861), (4.333, 0.3283), (4.336, 0.3269), (4.349, 0.4517), (4.355, 0.3538),
    (4.358, 0.3949), (4.384, 0.4558), (4.393, 0.2214), (4.425, 0.3780), (4.446, 0.4248),
    (4.450, 0.2846), (4.453, 0.2700), (4.473, 0.2865), (4.484, 0.2901), (4.502, 0.2072),
    (4.511, 0.2967), (4.525, 0.3175), (4.545, 0.1696), (4.567, 0.2327), (4.571, 0.3549),
    (4.594, 0.2896), (4.605, 0.3036), (4.608, 0.1929), (4.625, 0.2043), (4.634, 0.2784),
    (4.648, 0.2598), (4.669, 0.1828), (4.691, 0.2951), (4.696, 0.1835), (4.720, 0.1508),
    (4.731, 0.2251), (4.734, 0.1919), (4.776, 0.1560), (4.797, 0.1074), (4.824, 0.1940),
    (4.858, 0.1402), (4.861, 0.1256), (4.864, 0.1761), (4.907, 0.1627), (4.929, 0.1720),
    (4.992, 0.0770), (4.996, 0.2550), (4.999, 0.1673), (5.043, 0.1266))
GROUPS = ((4.1, 4.3), (4.3, 4.5), (4.5, 4.65), (4.65, 4.9))
# Bosman et al. 2022 (arXiv:2108.03699), Table 4: z, mean transmission, +, -.
BOSMAN2022 = ((4.8, 0.194, 0.018, 0.015), (4.9, 0.171, 0.014, 0.014),
              (5.0, 0.1581, 0.0082, 0.0089), (5.1, 0.1428, 0.0068, 0.0054))
# Not used in the main fit. Boera et al. 2019 (arXiv:1809.06980), Table 5: the
# optical depth that their fit to the forest's power spectrum prefers. Kamble et
# al. 2020 (arXiv:1904.01110), Sect. 3.2, from 40,035 low-resolution spectra.
BOERA2019 = ((4.2, 1.02, 0.04, 0.04), (4.6, 1.41, 0.08, 0.09), (5.0, 1.69, 0.10, 0.11))
KAMBLE2020 = dict(tau0=5.54e-3, index=3.182, z_max=4.4)
Z_PIVOT = 4.75


def group(lo, hi):
    """Mean redshift, mean transmission and its error from the scatter between
    the regions of Becker et al. 2015 at lo <= z < hi."""
    z, f = np.array([r for r in BECKER2015 if lo <= r[0] < hi]).T
    return dict(z=float(z.mean()), transmission=float(f.mean()), n=len(z),
                sigma=float(f.std(ddof=1) / math.sqrt(len(f))))


def new_absorption():
    """tau = tau_pivot ((1 + z) / (1 + Z_PIVOT))^index through the means above
    Z_NEW, by least squares in the transmission, with the covariance of
    (ln tau_pivot, index)."""
    rows = [(g["z"], g["transmission"], g["sigma"]) for g in (group(*b) for b in GROUPS) if g["z"] > Z_NEW]
    rows += [(z, f, 0.5 * (a + b)) for z, f, a, b in BOSMAN2022]
    z, f, e = np.array(rows).T
    x, v = np.log((1.0 + z) / (1.0 + Z_PIVOT)), np.array([math.log(1.6), 4.0])
    for _ in range(50):
        tau = np.exp(v[0] + v[1] * x)
        J = np.stack([-tau, -tau * x], axis=1) * np.exp(-tau)[:, None] / e[:, None]
        cov = np.linalg.inv(J.T @ J)
        step = cov @ J.T @ ((f - np.exp(-tau)) / e)
        v = v + step
        if np.abs(step).max() < 1e-12:
            break
    return dict(tau_pivot=float(math.exp(v[0])), index=float(v[1]), covariance=cov.tolist(),
                chi2=float((((f - np.exp(-np.exp(v[0] + v[1] * x))) / e) ** 2).sum()), n=len(rows))


NEW = new_absorption()


def new_tau(z):
    return NEW["tau_pivot"] * ((1.0 + z) / (1.0 + Z_PIVOT)) ** NEW["index"]


def boera_tau(z):
    return float(np.exp(np.interp(z, [r[0] for r in BOERA2019], [math.log(r[1]) for r in BOERA2019])))


def kamble_tau(z):
    return KAMBLE2020["tau0"] * (1.0 + z) ** KAMBLE2020["index"]


def absorption_change(name):
    """Change of log10 Gamma_HI at the seven redshifts for another absorption
    than Becker et al. 2013's, and the covariance of what replaces it.

    new         Becker et al. 2015 and Bosman et al. 2022 at z > 4.5. The errors
                are those of one of the two sets: twice the variance of both.
    boera2019   Boera et al. 2019 where DESI measures nothing."""
    move, cov, share = np.zeros(7), np.zeros((7, 7)), np.zeros(7)
    dtau, dindex = np.zeros(7), np.zeros(7)
    for i, b in enumerate(gc.BINS):
        for v in b:
            if gc.in_desi(b) or (name == "new" and v < Z_NEW):
                continue
            p = gc._scale(v, 1) / len(b)
            tau = new_tau(v) if name == "new" else boera_tau(v)
            move[i] += p * math.log10(tau / gc._tau2013(v))
            dtau[i] += p / _LN10
            dindex[i] += p / _LN10 * math.log((1.0 + v) / (1.0 + Z_PIVOT))
            share[i] += 1.0 / len(b)
    if name == "new":
        D = np.stack([dtau, dindex], axis=1)
        cov = 2.0 * D @ np.array(NEW["covariance"]) @ D.T
    elif name == "boera2019":
        for j, (z, tau, a, b) in enumerate(BOERA2019):
            w = np.array([sum(gc._scale(v, 1) / len(q) / _LN10
                              * float(np.interp(v, [r[0] for r in BOERA2019], np.eye(3)[j]))
                              for v in q) if share[i] else 0.0 for i, q in enumerate(gc.BINS)])
            cov += np.outer(w, w) * (0.5 * (a + b) / tau) ** 2
    else:
        raise ValueError(f"unknown absorption {name!r}")
    return move, cov, share


# -- temperature -----------------------------------------------------------------
JEANS = dict(plus=(0.001, 0.006, 0.012, 0.016, 0.021, 0.023, 0.023),      # BB13, Table 1
             minus=(0.016, 0.008, 0.003, 0.003, 0.004, 0.005, 0.014))


def _rows(*names):
    return [(z, t[0], 0.5 * (t[1] + t[2]), g[0], 0.5 * (g[1] + g[2]))
            for n in names for z, t, g in T0_DATA[n]["rows"]]


GAS = {"measured": _rows("Gaikwad2021", "Boera2019"), "walther2019": _rows("Walther2019")}


def gas_shift(rows):
    """gas_cloud_check.temperature_shift for measured (z, T0, error, gamma, error)."""
    z = [r[0] for r in rows]
    at = lambda v: (10.0 ** float(np.interp(v, z, [math.log10(r[1]) for r in rows])),
                    float(np.interp(v, z, [r[3] for r in rows])))
    return np.array(gc.temperature_shift([at(b[0]) for b in gc.BECKER2011]))


def gas_change(name):
    """The shifts for measured gas, their covariance if all errors are
    independent, and the size of the error that all bins share if every
    measurement is off by one sigma in the same direction. The papers do not say
    how much is shared, so the fit takes both."""
    rows = GAS[name]
    move = gas_shift(rows)
    by_t, by_g = np.zeros((7, len(rows))), np.zeros((7, len(rows)))
    for j, (z, t, e, g, s) in enumerate(rows):
        by_t[:, j] = gas_shift(rows[:j] + [(z, t * math.exp(e / t), e, g, s)] + rows[j + 1:]) - move
        by_g[:, j] = gas_shift(rows[:j] + [(z, t, e, g + s, s)] + rows[j + 1:]) - move
    return move, by_t @ by_t.T + by_g @ by_g.T, np.hypot(by_t.sum(axis=1), by_g.sum(axis=1))


# -- the rates -------------------------------------------------------------------
def rate_set(absorption=None, gas=None, shared=1.0):
    """BB13's rates with DESI's absorption below z = 4.2 (gas_cloud_check) and
    the changes asked for: the change of log10 Gamma_HI, its covariance, and the
    error that all seven share, up and down, times `shared`."""
    move, cov = np.array(gc.optical_depth_shift()), gc.rate_covariance("desi")
    common = {k: np.array(v) for k, v in ql.BB13_SYSTEMATIC.items()}
    if absorption is not None:
        m, c, share = absorption_change(absorption)
        # a bin that is replaced as a whole loses its old error, with its share in others
        whole = share > 1.0 - 1e-9
        keep = np.array([gc.in_desi(b) for b in gc.BINS])
        old = np.where(np.logical_or.outer(keep, keep), 0.0, gc.optical_depth_covariance())
        cov = cov - np.where(np.logical_or.outer(whole, whole), old, 0.0) + c
        move = move + m
    if gas is not None:
        m, c, s = gas_change(gas)
        cov, move = cov - gc.temperature_covariance() + c, move + m
        common = {k: np.hypot(s, JEANS[k]) for k in JEANS}
    return move, cov, {k: shared * v for k, v in common.items()}


def rate_pulls(absorption=None, gas=None, shared=1.0):
    """A function like quasar_light_check.bb13_pulls for rate_set."""
    move, cov, common = rate_set(absorption, gas, shared)
    W = np.linalg.inv(np.linalg.cholesky(cov))

    def pulls(diff):
        d, best = W @ (np.asarray(diff, dtype=float) - move), None
        for side, sign in (("plus", 1.0), ("minus", -1.0)):
            k = W @ common[side]
            s = float(k @ d / (1.0 + k @ k))
            s = max(s, 0.0) if sign > 0 else min(s, 0.0)
            r = d - s * k
            chi2 = float(r @ r) + s * s
            if best is None or chi2 < best[0]:
                best = (chi2, [float(v) for v in r], s)
        return best[1], best[2]
    return pulls


SETS = {
    "as before": {},
    "newer absorption": dict(absorption="new"),
    "measured gas": dict(gas="measured"),
    "newer absorption and measured gas": dict(absorption="new", gas="measured"),
    "absorption of Boera et al. 2019": dict(absorption="boera2019"),
    "newer absorption, gas of Walther et al. 2019": dict(absorption="new", gas="walther2019"),
}
MAIN = "newer absorption"


def gap(model12):
    """The model's rates [1e-12/s] at BB13's redshifts beside every set."""
    ratio = [math.log10(m) - lg for m, (_, lg, _, _) in zip(model12, BB13_GAMMA)]
    out = {}
    for name, o in SETS.items():
        move, cov, common = rate_set(**o)
        r, s = rate_pulls(**o)(ratio)
        q = [10.0 ** (a - b) for a, b in zip(ratio, move)]
        out[name] = dict(
            measured=[10.0 ** (lg + m) for (_, lg, _, _), m in zip(BB13_GAMMA, move)],
            sigma_dex=[math.sqrt(v) for v in np.diag(cov)], shared_dex={k: v.tolist() for k, v in common.items()},
            model_over_measured=q, mean_ratio=math.exp(sum(map(math.log, q)) / len(q)),
            whitened_pulls=r, common_shift=s, chi2=sum(v * v for v in r) + s * s, n=len(r))
    return dict(z=[r[0] for r in BB13_GAMMA], model=list(map(float, model12)), sets=out)


# -- other simulations -------------------------------------------------------------
# Rates [1e-12/s] that simulations need for a mean transmission: (z, optical
# depth, rate). Bolton et al. 2017 (arXiv:1605.03462), Eq. 1 and Sect. 2.2;
# D'Aloisio et al. 2018 (arXiv:1611.02711), Table 2; Bosman et al. 2022, Table 5
# with their transmission; Becker et al. 2021 (arXiv:2103.16610), Sect. 3.3.
_SHERWOOD = lambda z: (1.274 * ((1.0 + z) / 5.4) ** 2.90 - 0.132 if z <= 4.4 else 1.142 * ((1.0 + z) / 5.4) ** 4.91)
_BOSMAN = {z: -math.log(f) for z, f, _, _ in BOSMAN2022}
SIMULATIONS = {
    "Bolton et al. 2017, Sherwood": tuple((z, _SHERWOOD(z), g) for z, g in ((3.0, 0.86), (4.0, 0.83), (5.0, 0.71))),
    "D'Aloisio et al. 2018": ((4.8, -math.log(0.16), 0.58), (5.0, -math.log(0.14), 0.53)),
    "Becker et al. 2021, Sherwood": ((5.1, -math.log(0.14), 0.70),),
    "Bosman et al. 2022, Sherwood": ((5.0, _BOSMAN[5.0], 0.785), (5.1, _BOSMAN[5.1], 0.757)),
    "Bosman et al. 2022, Nyx": ((5.0, _BOSMAN[5.0], 0.734), (5.1, _BOSMAN[5.1], 0.692)),
    # the same spectra as Bosman et al. 2022, with a background that varies in space
    "Gaikwad et al. 2023": ((5.0, _BOSMAN[5.0], 0.557), (5.1, _BOSMAN[5.1], 0.508)),
}


def bb13_rate(z, tau):
    """BB13's simulation asked for the rate [1e-12/s] at another optical depth:
    their rates brought to an optical depth of 1 with their own scaling, on a
    straight line in log (1 + z) between their redshifts, and beyond the last on
    the line through the last three."""
    lx = [math.log(1.0 + r[0]) for r in BB13_GAMMA]
    unit = [lg - float(np.mean([gc._scale(v, 1) * math.log10(gc._tau2013(v)) for v in b]))
            for (_, lg, _, _), b in zip(BB13_GAMMA, gc.BINS)]
    x = math.log(1.0 + z)
    u = float(np.interp(x, lx, unit)) if x <= lx[-1] else float(np.polyval(np.polyfit(lx[-3:], unit[-3:], 1), x))
    return 10.0 ** (u + float(gc._scale(z, 1)) * math.log10(tau))


def simulations():
    return {n: [dict(z=z, tau=t, rate=g, bb13=bb13_rate(z, t), ratio=g / bb13_rate(z, t),
                     beyond=z > BB13_GAMMA[-1][0] + 0.1) for z, t, g in rows]
            for n, rows in SIMULATIONS.items()}


def absorption_record():
    """Every measured optical depth near the change, beside Becker et al. 2013."""
    zs = [2.15 + 0.1 * i for i in range(len(gc.BECKER2013_F))]
    old = lambda z: float(np.exp(np.interp(z, zs, [math.log(-math.log(f)) for f in gc.BECKER2013_F])))
    rows = [dict(source="Becker et al. 2015", z=g["z"], tau=-math.log(g["transmission"]), n=g["n"],
                 sigma=g["sigma"] / g["transmission"]) for g in (group(*b) for b in GROUPS)]
    rows += [dict(source="Bosman et al. 2022", z=z, tau=-math.log(f), sigma=0.5 * (a + b) / f)
             for z, f, a, b in BOSMAN2022]
    rows += [dict(source="Boera et al. 2019", z=z, tau=t, sigma=0.5 * (a + b)) for z, t, a, b in BOERA2019]
    rows += [dict(source="Kamble et al. 2020", z=z, tau=kamble_tau(z), sigma=None) for z in (4.2, 4.4)]
    for r in rows:
        r["becker2013"] = old(r["z"]) if r["z"] < zs[-1] + 0.05 else None
        r["fitted"] = r["z"] > Z_NEW and r["source"] in ("Becker et al. 2015", "Bosman et al. 2022")
    return dict(rows=rows, line=NEW, z_new=Z_NEW, z_pivot=Z_PIVOT)


# -- model and pulls -------------------------------------------------------------
# Bosman et al. 2022's rates where a uniform background still describes their
# spectra (z < 5.3), with the error Becker et al. 2021 give for this method
# (0.15 dex) shared by all and that of the mean transmission for each.
EARLY = ((5.0, 0.785), (5.1, 0.757))
EARLY_SHARED = 0.15


def early_pulls(u):
    d, e = [], []
    for (z, g), (_, f, a, b) in zip(EARLY, BOSMAN2022[-len(EARLY):]):
        d.append(math.log10(1e12 * u.rates(z)["Gamma_HI"] / g))
        e.append(-float(gc._scale(z, 1)) * 0.5 * (a + b) / f / -math.log(f) / _LN10)
    w = [1.0 / v ** 2 for v in e]
    s = EARLY_SHARED * sum(q * v for q, v in zip(w, d)) / (1.0 + EARLY_SHARED ** 2 * sum(w))
    return [(v - EARLY_SHARED * s) / q for v, q in zip(d, e)] + [s]


def residuals(base, Y, p, x, *, absorption=None, gas=None, shared=1.0, early=False, **kw):
    """Pulls by data set, as photon_count_check.residuals with the rates of
    rate_set; early replaces Gaikwad et al. 2023's rates by Bosman et al. 2022's."""
    if kw.pop("tau", "desi") != "desi":
        raise ValueError("the rates here start from DESI's absorption")
    if early:
        kw["drop"] = ("Gaikwad2023", "Gaikwad2023_late")
        kw["more"] = lambda rei, u, out: out.update(Bosman2022=early_pulls(u))
    return pc.residuals(base, Y, p, x, rates=rate_pulls(absorption, gas, shared), **kw)


def _run(task):
    parameter_set, Y, x0, fixed, kw = task
    base, p = sf._context(parameter_set)
    return hf.fit(base, Y, p, x0, fixed=fixed, run=residuals, not_data=pc.NOT_DATA, space=SPACE, **kw)


def solution(base, Y, x, kw, resolution=None):
    """The solved background of a fit down to z = 2.3."""
    more = {} if resolution is None else dict(resolution=resolution)
    late = pc.answer(base, Y, x, kw["xi"], kw["quasars"], pc._uv(kw), **more)[0]
    return rs.background(base, Y, x, kw["quasars"], clouds=sc.clouds(x[:len(sc.NAMES)]), z_min=2.3,
                         absorber_late=late, **pc._uv(kw), **more)[2]


def _gap(task):
    """The rates of a fit beside every set, at the resolution of the fits."""
    parameter_set, Y, x, kw = task
    u = solution(sf._context(parameter_set)[0], Y, x, kw, sf.FIT_RESOLUTION)
    out = gap([1e12 * u.rates(r[0])["Gamma_HI"] for r in BB13_GAMMA])
    out["early"] = {f"{z:g}": 1e12 * u.rates(z)["Gamma_HI"] for z in (5.0, 5.1)}
    return out


# -- the check -------------------------------------------------------------------
def check(workers=1, cache=None):
    from concurrent.futures import ProcessPoolExecutor
    import camb
    import scipy
    p = sf.get_parameters(sf.PARAMETER_SET)
    base, _ = sf._context(sf.PARAMETER_SET)
    last = read(Path(__file__).resolve().parents[1] / "runs" / LAST)
    Y, before = last["helium_mass_fraction"], last["fit"]
    x_prev = xs(before)
    still = {NAMES.index(n): v for n, v in before["fixed"].items()}
    history = last["histories"]["box"]
    kw = dict(quasars="kulkarni2019_m21", xi=XI, history=[list(v) for v in history["history"]])
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__, scipy=scipy.__version__),
               fit_resolution=sf.FIT_RESOLUTION, fit_z_min=hf.Z_MIN, parameters=list(NAMES),
               xi=XI, sets=SETS, main=MAIN, absorption=absorption_record(), gas={k: v for k, v in GAS.items()},
               simulations=simulations())
    t0 = time.time()

    def say(text):
        print(f"{time.time() - t0:.0f} s: {text}", flush=True)

    def task(x, fixed, **k):
        return sf.PARAMETER_SET, Y, tuple(map(float, x)), dict(fixed), dict(kw, **k)

    def many(tasks, label):
        fits = hf.fit_all(tasks, workers, cache, run=_run)
        say(f"{label}, {len(fits)} fits, lowest chi2 {min(f['chi2_total'] for f in fits):.3f}")
        return fits

    def lowest(fits):
        return min(fits, key=lambda f: f["chi2_total"])

    def each(run, jobs):
        if workers > 1:
            with ProcessPoolExecutor(max_workers=workers) as ex:
                return list(ex.map(run, jobs))
        return [run(j) for j in jobs]

    def short(f, t):
        out = dict(hf._brief(f), **hf.physical(f))
        out["fixed"] = {NAMES[i]: v for i, v in t[3].items()}
        out["settings"] = dict({k: v for k, v in t[4].items() if k != "history"}, history="box")
        return out

    # the fits
    new = SETS[MAIN]
    begin = {"from the last fit": x_prev,
             "from few early photons": x_prev[:I_K] + (0.5,) + x_prev[I_K + 1:],
             "from many early photons": x_prev[:I_K] + (3.0,) + x_prev[I_K + 1:]}
    tasks = [task(x, still, **new) for x in begin.values()]
    free_curve = {i: v for i, v in still.items() if i != I_CURVE}
    variants = {
        "newer absorption and measured gas": (still, SETS["newer absorption and measured gas"]),
        "absorption of Boera et al. 2019": (still, SETS["absorption of Boera et al. 2019"]),
        "no shared error in the rates": (still, dict(new, shared=0.0)),
        "measured gas, no shared error": (still, dict(new, gas="measured", shared=0.0)),
        "without Gaikwad et al. 2023": (still, dict(new, drop=("Gaikwad2023", "Gaikwad2023_late"))),
        "Bosman et al. 2022's rates at z = 5": (still, dict(new, early=True)),
        "both": (still, dict(new, early=True, shared=0.0)),
        "escape with curvature": (free_curve, new),
    }
    vt = [task(x_prev, f, **k) for f, k in variants.values()]
    fits = many(tasks + vt, "starts and variants")
    starts, vfits = fits[:len(tasks)], fits[len(tasks):]
    best = lowest(starts)
    names_free, cov = gc._curvature(task(xs(best), still, **new), residuals, SPACE)
    points = gc.profile_starts(xs(best), names_free, cov, ("kappa",), SPACE)
    prof = many([task(x, {**still, I_K: v}, **new) for _, v, x in points], "profile of kappa")
    cand = lowest([best] + prof)
    if cand is not best:
        best = lowest([many([task(xs(cand), still, **new)], "polish")[0], cand])
        best = dict(best, n_free=len(NAMES) - len(still), fixed={NAMES[i]: v for i, v in still.items()})
    res["starts"] = [short(f, t) for f, t in zip(starts, tasks)]
    res["fit"] = dict(best, **hf.physical(best), settings=short(best, tasks[0])["settings"])
    res["histories"] = {"box": history}
    res["parabolic_errors"] = {NAMES[i]: math.sqrt(cov[j, j]) for j, i in enumerate(names_free)}
    res["variants"] = {n: short(f, t) for f, t, n in zip(vfits, vt, variants)}
    pts = sorted([(v, f) for (_, v, _), f in zip(points, prof)] + [(best["x"]["kappa"], best)],
                 key=lambda t: t[0])
    res["profiles"] = dict(kappa=dict(
        points=[dict(value=v, chi2_total=f["chi2_total"], x=f["x"]) for v, f in pts],
        interval_68=sf.interval([(v, f["chi2_total"]) for v, f in pts], best["x"]["kappa"],
                                best["chi2_total"], parabolic=True)))
    xm = xs(best)
    jobs = [(sf.PARAMETER_SET, Y, x, kw) for x in [x_prev, xm] + [xs(f) for f in vfits]]
    gaps, when = each(_gap, jobs), each(pc._dates, jobs)
    res["ladder"] = {
        "rates as before": dict(last["ladder"]["sizes of the box"], when=when[0], gap=gaps[0]),
        MAIN: dict(short(best, tasks[0]), when=when[1], gap=gaps[1])}
    for n, g, d in zip(variants, gaps[2:], when[2:]):
        res["variants"][n].update(gap=g, when=d)
    say("rates and dates")

    # the box with the new sources
    rows = iz.mean_rows(base, Y, xm, kw)
    boxes = [t for o, seeds in ((dict(iz.MAIN, slices=True), iz.SEEDS[:1]), (iz.MAIN, iz.SEEDS[1:]))
             for t in iz.box_tasks(sf.PARAMETER_SET, Y, rows, o, seeds)]
    runs = hf.fit_all(boxes, workers, cache, run=iz._box)
    box = iz.average(runs)
    res["box"] = dict(radius_cmpc=box["radius_cmpc"], history=box["history"], dates=box["dates"],
                      neutral=box["neutral"], used=dict(radius_cmpc=history["radius_cmpc"],
                                                        history=history["history"]),
                      planes=dict(size=iz.MAIN["size"], cells=iz.MAIN["cells"], planes=runs[0]["planes"]))
    say("box %.2f Mpc, used %.2f" % (box["radius_cmpc"], history["radius_cmpc"]))
    with ProcessPoolExecutor(max_workers=workers) as ex:
        full = ex.submit(pc._full, (sf.PARAMETER_SET, Y, xm, MAIN, kw))
        res["numerics"] = list(ex.map(pc._numerics, [(sf.PARAMETER_SET, Y, xm, kw, r) for r in (210, 140, 70)]))
        res["models"] = {MAIN: full.result()}
    u = solution(base, Y, xm, kw)
    res["gap"] = dict(before=gap([10.0 ** (r["log10_measured"][i]) * r["model_over_measured"][i]
                                  for r in [last["models"]["sizes of the box"]["rates"]["desi"]]
                                  for i in range(7)]),
                      after=gap([1e12 * u.rates(r[0])["Gamma_HI"] for r in BB13_GAMMA]),
                      early={f"{z:g}": 1e12 * u.rates(z)["Gamma_HI"] for z in (4.8, 5.0, 5.1)})
    res["limits"] = [dict(z=z, value=v, sigma=e, kind=k, source=n, model=u.x_HI(z))
                     for z, v, e, k, n in iz.LIMITS]
    say("full-resolution model")
    return res


def settings(r, f):
    """The options of residuals for a stored fit."""
    k = dict(f["settings"])
    k["history"] = tuple(map(tuple, r["histories"][k["history"]]["history"]))
    return k


def replay(out, rtol=1e-6):
    """Recompute the pulls at the stored fit and everything that needs no fit,
    and compare."""
    r = read(Path(out) / "rate_gap_check.json")
    base, p = sf._context(r["parameter_set"])
    f, last = r["fit"], read(Path(out) / LAST)
    if r["histories"]["box"] != last["histories"]["box"]:
        raise ValueError("the islands of the fit are not those of island_size_check")
    for name, stored, now in (("absorption", r["absorption"]["line"], NEW),
                              ("gap", r["gap"]["after"]["sets"], gap(r["gap"]["after"]["model"])["sets"]),
                              ("simulations", r["simulations"], simulations())):
        _close(stored, now, name)
    got = residuals(base, r["helium_mass_fraction"], p, xs(f), **settings(r, f))
    if {k: len(v) for k, v in got.items()} != {k: len(v) for k, v in f["pulls"].items()}:
        raise ValueError("rate gap mismatch in the data sets")
    for k, vals in got.items():
        for i, (a, c) in enumerate(zip(vals, f["pulls"][k])):
            if not math.isclose(a, c, rel_tol=rtol, abs_tol=1e-6):
                raise ValueError(f"rate gap mismatch at {k}[{i}] ({a} vs {c})")
    others = [s["chi2_total"] for s in r["starts"]] + [q["chi2_total"] for q in r["profiles"]["kappa"]["points"]]
    if f["chi2_total"] > min(others) + 1e-9:
        raise ValueError("the stored fit is not the lowest chi2 found")


def _close(a, b, where):
    if isinstance(a, dict):
        if set(a) != set(b):
            raise ValueError(f"rate gap mismatch in {where}")
        for k in a:
            _close(a[k], b[k], f"{where} {k}")
    elif isinstance(a, (list, tuple)):
        if len(a) != len(b):
            raise ValueError(f"rate gap mismatch in {where}")
        for i, (v, w) in enumerate(zip(a, b)):
            _close(v, w, f"{where}[{i}]")
    elif isinstance(a, float) and not isinstance(b, bool):
        if not math.isclose(a, b, rel_tol=1e-9, abs_tol=1e-9):
            raise ValueError(f"rate gap mismatch in {where} ({a} vs {b})")
    elif a != b:
        raise ValueError(f"rate gap mismatch in {where}")


def report(res):
    two = lambda v: [round(q, 3) for q in v]

    def sets(label, g):
        print(label, "model", two(g["model"]))
        for n, s in g["sets"].items():
            print("   %-46s" % n, two(s["model_over_measured"]), "mean %.3f chi2 %.2f shift %.2f" % (
                s["mean_ratio"], s["chi2"], s["common_shift"]))

    def line(label, f):
        x = f["x"]
        print(label, "chi2 %.2f (%d, %d free)" % (f["chi2_total"], f["n_data"], f["n_free"]),
              {k: round(f[k], 3) for k in ("f6", "kappa", "quasar_scale", "quasar_index")},
              "f3 %.3f" % f["escape_fraction_at"]["3"], "curve %.3f" % x["escape_curvature"],
              {k: round(v, 2) for k, v in f["chi2"].items()}, f["at_bound"])
        g = f["gap"]["sets"]
        for n in ("as before", MAIN, "newer absorption and measured gas"):
            print("    %-40s" % n, two(g[n]["model_over_measured"]), "mean %.3f" % g[n]["mean_ratio"])
        d = f["when"]
        print("    dates", {k: v and round(v, 2) for k, v in d["dates"].items()}, "tau %.4f" % d["tau"],
              {k: round(v, 3) for k, v in d["gamma12"].items()}, "paths", [round(q["model"], 2) for q in d["paths"]])
    a = res["absorption"]
    print("line", a["line"])
    for r in a["rows"]:
        print("    %-20s z %.3f tau %.3f +- %s, 2013: %s" % (r["source"], r["z"], r["tau"], r["sigma"] and round(
            r["sigma"], 3), r["becker2013"] and round(r["becker2013"], 3)))
    for n, rows in res["simulations"].items():
        for r in rows:
            print("    %-30s z %.1f tau %.3f rate %.3f BB13 %.3f ratio %.2f%s" % (
                n, r["z"], r["tau"], r["rate"], r["bb13"], r["ratio"], " (extrapolated)" if r["beyond"] else ""))
    for n, s in res["gap"]["after"]["sets"].items():
        print("rates", n, two(s["measured"]), "errors", two(s["sigma_dex"]), "shared", two(s["shared_dex"]["plus"]))
    sets("before", res["gap"]["before"])
    sets("after", res["gap"]["after"])
    print("early", res["gap"]["early"])
    for group_ in ("ladder", "variants"):
        for n, f in res[group_].items():
            line(n, f)
    print("starts", [round(s["chi2_total"], 3) for s in res["starts"]])
    print("errors", {k: round(v, 3) for k, v in res["parabolic_errors"].items()})
    q = res["profiles"]["kappa"]
    print("kappa", [(round(v["value"], 3), round(v["chi2_total"], 2)) for v in q["points"]], q["interval_68"])
    b = res["box"]
    print("box R %.2f used %.2f" % (b["radius_cmpc"], b["used"]["radius_cmpc"]), b["dates"])
    for h, k in zip(b["history"], b["used"]["history"]):
        print("   ", [round(v, 3) for v in h], [round(v, 3) for v in k])
    for r in res["numerics"]:
        print("resolution", r["resolution"], r["dates"], r["gamma12"])
    for r in res["limits"]:
        print("    z %.2f %s %.3f +- %.3f model %.4f" % tuple(r[k] for k in ("z", "kind", "value", "sigma", "model")),
              r["source"])
    m = res["models"][MAIN]
    print("dates", m["dates"], "per hydrogen", m["photons_counted"]["emitted_per_hydrogen"])
    pc.ep.report_model(m)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    ap.add_argument("--workers", type=int, default=min(4, os.cpu_count() or 1),
                    help="processes for the fits and boxes (default: up to 4)")
    ap.add_argument("--cache", type=Path,
                    help="keep finished fits and boxes in this file and continue from it after an interruption")
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    t0 = time.time()
    res = check(max(1, args.workers), args.cache)
    write(args.out / "rate_gap_check.json", res)
    report(res)
    print(f"{time.time() - t0:.0f} s with {args.workers} workers")


if __name__ == "__main__":
    main()
