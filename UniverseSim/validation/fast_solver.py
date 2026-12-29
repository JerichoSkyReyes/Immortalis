"""The three costliest steps of the ultraviolet background in numpy, for the thousands
of runs of a fit.

The solver itself (immortalis/uv_background) uses the standard library alone. Most of its
time goes into sums over gas clouds and frequencies. While `fast()` is open those sums run
in numpy, with the same results to rounding (tests/test_helium_end.py). The fits of
validation/helium_end_check.py use it, and verify_release recomputes their results without.
"""
from contextlib import contextmanager
import math

import numpy as np

from immortalis import uv_background as uv
from immortalis.uv_background import UVBackground, recombination_coefficient

PLAIN = {n: getattr(UVBackground, n) for n in ("_absorber_state", "_absorber_opacity", "_recombination_source")}


def _arrays(u):
    """The solver's tables as arrays, made once for each solver."""
    if "_arrays" not in u.__dict__:
        n19 = 1e19 * np.array(u.sig["HI"])
        u._arrays = dict(
            n=np.array(u.abs.n), rec=np.array(u._rec_hi), nt2=np.array(u._nt_he2), absorbed=np.array(u._abs_hi),
            through=np.array(u._exp_hi + [np.where(n19 < uv._EXP_CUT, np.exp(-n19), 0.0)]),
            high=np.maximum(np.minimum((np.array(u.abs.log_n) - 19.0) / 3.0, 1.0), 0.0),
            **{s: np.array(u.sig[s]) for s in u.sig}, **{"w_" + s: np.array(u.w[s]) for s in u.w})
    return u._arrays


def _absorber_state(u, J, z):
    g_hi, g_he1, g_he2 = (u._gamma(J, s) for s in ("HI", "HeI", "HeII"))
    if g_hi <= 0.0:
        return PLAIN["_absorber_state"](u, J, z)
    t, chi, pref = _arrays(u), u.chi, uv._FOUR_PI / uv._H_ERG
    T = min(max(uv._T_ABS * (J[0] / 1e-22) ** 0.1, 3e3), 1e5)
    a_h, a_he3, a_he2 = (recombination_coefficient(s, T) for s in ("HII_A", "HeIII_A", "HeII_A"))
    n, J = np.append(t["n"], 1e19), np.array(J)
    gabs_h = pref * np.einsum("ij,j->i", t["through"], J * t["HI"] * t["w_HI"])
    gabs_he2 = 0.0
    if g_he2 > 0.0:
        jm = u.j_he2
        tau = np.multiply.outer(chi * g_hi * a_he3 / (g_he2 * a_h) * n, t["HeII"][jm:])
        gabs_he2 = pref * np.einsum("ij,j->i", np.where(tau < uv._EXP_CUT, np.exp(-tau), 0.0),
                                    (J * t["HeII"] * t["w_HeII"])[jm:])
    ne = uv._NE_17_2 * (n / 10 ** 17.2) ** (2.0 / 3.0) * (g_hi / 1e-12) ** (2.0 / 3.0)
    gh, ghe = 0.5 * (g_hi + gabs_h), 0.5 * (g_he2 + gabs_he2) * np.ones(len(n))
    tau912 = n * u.sig912
    L = 0.25 * chi * tau912 * gh / (ne * a_h) / (1.0 + uv._FARDAL_A * tau912)
    b = 1.0 + ghe / (ne * a_he3) - L * uv._FARDAL_B
    eta = 2.0 * L / (b + np.sqrt(b * b + 4.0 * uv._FARDAL_B * L)) / (u.sig228 * n)
    zeta = np.minimum(eta * ne * a_he2 / g_he1, chi) if g_he1 > 0.0 else np.full(len(n), chi)
    l19 = math.log10(max(zeta[-1], 1e-300))                # above 1e19: log-linear to chi at 1e22
    zeta = np.where(t["high"] > 0.0, 10.0 ** (l19 + (math.log10(chi) - l19) * t["high"]), zeta[:-1])
    on = 1.0 if u.absorber_helium else 0.0
    return dict(eta=(on * eta[:-1]).tolist(), zeta=(on * zeta).tolist(), g_hi=gh[:-1].tolist(),
                g_he2=ghe[:-1].tolist(), T=T, thin=(g_hi, g_he1, g_he2))


def _absorber_opacity(u, nf, state, helium, base=None):
    t, nf = _arrays(u), np.array(nf)
    if not helium:
        return np.einsum("i,ij->j", nf, t["absorbed"]).tolist()
    out = np.array(base) if base is not None else np.einsum("i,ij->j", nf, t["absorbed"])
    j0 = u.j_th["HeI"]
    tau = (np.multiply.outer(t["n"] * state["zeta"], t["HeI"][j0:])
           + np.multiply.outer(t["n"] * state["eta"], t["HeII"][j0:]))
    out[j0:] -= np.einsum("i,ij,ij->j", nf, t["through"][:-1, j0:], np.expm1(-tau))
    return out.tolist()


def _recombination_source(u, z, nf, state, q_hii, q_heiii):
    s = [0.0] * (u.J_top + 1)
    if not u.recombination or state["thin"][0] <= 0.0:
        return s
    t, T, nf = _arrays(u), state["T"], np.array(nf)
    pre = uv._H_ERG / (uv._FOUR_PI * (1.0 + z) ** 2)

    def add(ion, edge, first, share, rows):
        a, b = recombination_coefficient(ion + "_A", T), recombination_coefficient(ion + "_B", T)
        j, phi = zip(*u._profile(edge, T, first))
        for i, v in zip(j, (pre * share * (a - b) / a * np.array(phi) * rows(list(j))).tolist()):
            s[i] += v
    add("HII", uv.E_HI, 0, q_hii, lambda j: np.einsum("ji,i->j", t["rec"][j], nf * state["g_hi"]))
    if q_heiii > 0.0 and u.absorber_helium:
        c, light = np.array(state["eta"]) * t["n"], nf * state["g_he2"]
        add("HeIII", uv.E_HEII, u.j_he2, q_heiii, lambda j: t["nt2"][j] * np.einsum(
            "ji,i->j", -np.expm1(-c / t["nt2"][j][:, None]), light))
    return s


@contextmanager
def fast():
    """Every UVBackground solved inside runs these versions."""
    for n in PLAIN:
        setattr(UVBackground, n, globals()[n])
    try:
        yield
    finally:
        for n, f in PLAIN.items():
            setattr(UVBackground, n, f)
