"""The temperature of many patches of gas at once, each ionized at its own date.

igm.py follows one parcel in time, which takes about a second. A fit that heats
its gas with its own light needs hundreds of parcels for every trial of the
sources. This module integrates them together with numpy, in a fraction of a
second, with the rates and cooling terms of igm.py.

  dates       hydrogen of a patch is ionized at once at its date and left at the
              temperature of the front. Its helium loses the last electron at a
              later date, in a bubble around quasars, and takes up the energy
              of the light that stopped there.
  outside     until then only light above uv_background's helium_split_ev reaches
              the helium. It ionizes a part of it and heats all of it.
  balance     H I and He I hold the balance between light and recombination,
              which they reach in some 10^12 s. The He II goes towards its own
              balance at the rate that belongs to it.
  mix         every patch counts with the share of space that the solver ionizes
              at its date

validation/helium_end_check.py uses it, and tests/test_helium_end.py compares it
with igm.py.
"""
import math

import numpy as np

from immortalis.igm import _COMPTON, _EV_ERG, _KB_CGS, rate_coefficients
from immortalis import uv_background as uv

STEP = 0.01                        # in ln(1 + z)
EVERY = 3                          # steps between dates
Z_FRONTS = (15.0, 4.8)             # dates of the hydrogen; what is ionized before the first counts there
Z_BUBBLES = 7.0                    # first date of the helium
CONTRAST = 1e-3                    # of the second density, today
K_EV = 8.617333e-5                 # Boltzmann's constant [eV / K]

_LN_T = np.linspace(math.log(300.0), math.log(1e6), 1600)
_TABLE = []


def coefficients(ln_t):
    """The coefficients of igm.py at an array of ln T, one row each, summed where
    only the sum is needed: recombination to H I, He I and He II, ionization by
    electrons of the same three, cooling by those (with excitation), by the
    recombinations, and by free electrons."""
    if not _TABLE:
        rows = []
        for t in np.exp(_LN_T):
            r = rate_coefficients(float(t))
            rows.append([r["alpha_HII"], r["alpha_HeII"] + r["alpha_d"], r["alpha_HeIII"], r["k_HI"], r["k_HeI"],
                         r["k_HeII"], r["ci_HI"] + r["ce_HI"], r["ci_HeI"], r["ci_HeII"] + r["ce_HeII"],
                         r["rc_HII"], r["rc_HeII"] + r["rc_d"], r["rc_HeIII"], r["brems"]])
        _TABLE.append(np.array(rows).T)
    x = np.clip((ln_t - _LN_T[0]) / (_LN_T[1] - _LN_T[0]), 0.0, len(_LN_T) - 1.001)
    i = x.astype(int)
    f = x - i
    return _TABLE[0][:, i] * (1.0 - f) + _TABLE[0][:, i + 1] * f


def growth(bg, x):
    """D / D(0) and dln D / dln a at x = ln(1 + z), as igm.py takes them."""
    ln = np.linspace(-6.0, 0.0, 6001)
    a = np.exp(ln)
    e = np.sqrt([bg.E2(float(v)) - bg.Omega_gamma / v ** 4 - bg.Omega_nu_rel(float(v)) for v in a])
    f = a / (a * e) ** 3
    d = e * (0.4 * f[0] + np.concatenate([[0.0], np.cumsum(0.5 * (f[1:] + f[:-1]) * np.diff(ln))]))
    return np.interp(-x, ln, d / d[-1]), np.interp(-x, ln, np.gradient(np.log(d), ln))


def light(u, edge_ev=None):
    """The light of a solved background: redshifts, the rates of H I, He I and
    He II [1/s, eV/s in turn] in the bubbles and outside, and the energy [eV] per
    photon that ends at the edge of a bubble, which count_helium finds. Without
    it edge_ev is that energy, and light above helium_split_ev is what gets out."""
    ks = [k for k in range(u.k_min, u.K) if u.J[k][0] > 0.0]
    J, E = np.array([u.J[k] for k in ks]) * 4.0 * math.pi / uv._H_ERG, np.array(u.E)
    dark = J.copy()
    dark[:, u.j_he2:u.j_split] = 0.0

    def rates(J):
        out = []
        for s in ("HI", "HeI", "HeII"):
            f = np.array(u.sig[s]) * np.array(u.w[s])
            out += [J @ f, J @ (f * np.maximum(E - uv.VERNER1996[s][0], 0.0))]
        return np.array(out).T
    return dict(z=np.array([u.z[k] for k in ks]), bubble=rates(J), outside=rates(dark),
                edge=np.array([u.light_nodes[k]["excess"] if edge_ev is None else edge_ev for k in ks]))


class PatchGas:
    """Temperatures of patches in one light.

    bg, n_H0 [1/cm^3 today], fHe : the background and its gas (igm.py's)
    table : light(u), or the same keys from elsewhere
    front : temperature behind the hydrogen front [K], one for each date, or a function
        of the date that gives it for gas of mean density and d ln T / d ln density
    z_min : last redshift
    """

    def __init__(self, bg, n_H0, fHe, table, front=2e4, z_min=1.95, step=STEP, every=EVERY):
        self.fHe, top = fHe, math.log1p(Z_FRONTS[0])
        n = self.n = int(math.ceil((top - math.log1p(z_min)) / step - 1e-9))
        self.x = top - step * np.arange(n + 1)
        self.z = np.expm1(self.x)
        half = top - 0.5 * step * np.arange(2 * n + 1)                   # nodes and midpoints
        lx = np.log1p(table["z"])
        self._light = {k: np.exp(np.array([np.interp(half, lx, np.log(np.maximum(c, 1e-40))) for c in table[k].T]))
                       for k in ("bubble", "outside")}
        self._edge = np.interp(half, lx, table["edge"])
        self._H = np.array([bg.H(math.exp(-v)) for v in half])
        self._nH, self._Tr = n_H0 * np.exp(3.0 * half), bg.params.T_cmb_K * np.exp(half)
        D, f = growth(bg, half)
        d = CONTRAST * D
        self._density = np.stack([np.ones_like(D), 1.0 + d])             # of the two parcels of a patch
        self._thickens = np.stack([np.zeros_like(D), f * d / (1.0 + d)])
        self.ln_density = np.log(self._density[1, ::2])
        below = lambda z: int(np.searchsorted(-self.z, -z))
        self.i_h = np.arange(0, below(Z_FRONTS[1]) + 1, every)
        self.i_he = np.arange(below(Z_BUBBLES), n + 1, every)
        self.dates, self.bubble_dates = self.z[self.i_h], self.z[self.i_he]
        front, tilt = np.array([front(float(z)) for z in self.dates]).T if callable(front) else (front, 0.0)
        self.front = np.broadcast_to(np.asarray(front, dtype=float), self.dates.shape)
        self.tilt = np.broadcast_to(np.asarray(tilt, dtype=float), self.dates.shape)
        self._run(step)

    def _change(self, c, T, he, m, where):
        """dT/dt, without the electrons that helium sets free, and the photoheating
        [eV/s per H nucleus]. he is the share of helium not fully ionized."""
        f, d, shape = self.fHe, self._density[:, m], (2,) + (1,) * (T.ndim - 1)
        G1, E1, G2, E2, _, E3 = self._light[where][:, m]
        a1, a2, _, k1, k2, _, l1, l2, l3, rc1, rc2, rc3, brems = c
        xe = 1.0 + f * (2.0 - he)
        ne = self._nH[m] * d.reshape(shape) * xe
        x1, r = ne * a1 / (G1 + ne * (k1 + a1)), ne * a2 / (G2 + ne * k2)
        x2, x3, x4 = 1.0 - x1, f * he / (1.0 + r), f * (1.0 - he)
        x5 = x3 * r
        heat = x1 * E1 + x5 * E2 + x3 * E3
        cool = (ne * (x1 * l1 + x5 * l2 + x3 * l3 + x2 * rc1 + x3 * rc2 + x4 * rc3 + brems * (x2 + x3 + 4.0 * x4))
                + xe * _COMPTON * self._Tr[m] ** 4 * (T - self._Tr[m]))
        H = self._H[m]
        return (2.0 * H * T * (self._thickens[:, m].reshape(shape) / 3.0 - 1.0)
                + 2.0 / 3.0 * (heat * _EV_ERG - cool) / (_KB_CGS * (1.0 + f + xe))), heat

    def _towards(self, c, he, m, where, dt):
        """The share of helium not fully ionized after dt, and its mean over dt."""
        G2, _, G3 = self._light[where][2:5, m]
        ne = self._nH[m] * self._density[:, m].reshape((2,) + (1,) * (he.ndim - 1)) * (1.0 + self.fHe * (2.0 - he))
        rate = (G3 + ne * c[5]) / (1.0 + ne * c[1] / (G2 + ne * c[4])) + ne * c[2]
        balance, t = ne * c[2] / rate, rate * dt
        left = np.exp(-t)
        return balance + (he - balance) * left, balance + (he - balance) * (1.0 - left) / t

    def _advance(self, T, he, i, dt, where):
        """One step of the midpoint rule from node i."""
        f, particles = self.fHe, lambda h: 2.0 + self.fHe * (3.0 - h)
        c = coefficients(np.log(T))
        h, mean = self._towards(c, he, 2 * i, where, 0.5 * dt)
        a, _ = self._change(c, T, mean, 2 * i, where)
        half = T + 0.5 * dt * a + T * f * (h - he) / particles(mean)
        c = coefficients(np.log(half))
        h, mean = self._towards(c, he, 2 * i + 1, where, dt)
        a, heat = self._change(c, half, mean, 2 * i + 1, where)
        return T + dt * a + half * f * (h - he) / particles(mean), h, heat

    def _run(self, step):
        n, nh, nb = self.n, len(self.i_h), len(self.i_he)
        T, he, taken = np.repeat(self.front[None, :], 2, axis=0), np.ones((2, nh)), np.zeros(nh)
        T[1] *= np.exp(self.tilt * self.ln_density[self.i_h])
        Tb, hb = np.zeros((2, nb, nh)), np.zeros((2, nb, nh))
        self.T_out, self.he_out = np.full((n + 1, 2, nh), np.nan), np.full((n + 1, 2, nh), np.nan)
        self.T_in = np.full((n + 1, 2, nb, nh), np.nan)
        self.taken = np.zeros((n + 1, nh))                               # eV per H nucleus outside, since the front
        for i in range(n + 1):
            on = int(np.searchsorted(self.i_h, i, side="right"))         # dates that have passed
            j = int(np.searchsorted(self.i_he, i, side="right"))
            if j and self.i_he[j - 1] == i:                              # a new bubble
                Tb[:, j - 1] = self.heated(T, he, i)
            self.T_out[i, :, :on], self.he_out[i, :, :on], self.taken[i, :on] = T[:, :on], he[:, :on], taken[:on]
            self.T_in[i, :, :j, :on] = Tb[:, :j, :on]
            if i == n:
                break
            dt = step / self._H[2 * i + 1]
            if j:
                Tb[:, :j, :on], hb[:, :j, :on], _ = self._advance(Tb[:, :j, :on], hb[:, :j, :on], i, dt, "bubble")
            T[:, :on], he[:, :on], q = self._advance(T[:, :on], he[:, :on], i, dt, "outside")
            taken[:on] += q[0] * dt

    def heated(self, T, he, i):
        """T of patches whose helium the edge of a bubble has just passed, at node i."""
        f = self.fHe
        return (T * (2.0 + f * (3.0 - he)) + 2.0 / 3.0 * f * he * self._edge[2 * i] / K_EV) / (2.0 + 3.0 * f)

    # -- the mix ----------------------------------------------------------------------
    def shares(self, neutral):
        """The reionization of hydrogen for patches() and gas(): neutral itself, and the
        ionized share of space halfway between the dates."""
        x = self.x[self.i_h]
        edges = 0.5 * (x[1:] + x[:-1])
        return neutral, edges, np.array([1.0 - neutral(math.expm1(float(v))) for v in edges])

    def node(self, z):
        """The step that holds z, and how far into it."""
        x = math.log1p(z)
        i = min(int((self.x[0] - x) / (self.x[0] - self.x[1]) + 1e-9), self.n - 1)
        return i, (self.x[i] - x) / (self.x[i] - self.x[i + 1])

    def patches(self, z, w, outside):
        """(share, ln T0, gamma) of every patch at z, those outside the bubbles first. w is
        shares(neutral), and outside(z) the share of space that the bubbles have not reached."""
        x, (i, t) = math.log1p(z), self.node(z)
        on, j = (int(np.searchsorted(v, i, side="right")) for v in (self.i_h, self.i_he))
        neutral, middle, q = w
        w = np.maximum(np.diff(np.concatenate([[0.0], np.where(middle > x, q, 1.0 - neutral(z)), [1.0 - neutral(z)]])), 0.0)
        fresh, w = float(w[on:].sum() / w.sum()), w[:on] / w.sum()       # ionized since the last date

        def between(a, b):                                               # nodes i and i + 1
            a, b = np.log(a), np.log(b)
            g = [1.0 + (q[1] - q[0]) / s for q, s in zip((a, b), self.ln_density[i:i + 2])]
            return (1.0 - t) * a[0] + t * b[0], (1.0 - t) * g[0] + t * g[1]
        edges = 0.5 * (self.x[self.i_he][1:] + self.x[self.i_he][:-1])
        v = np.array([1.0] + [outside(math.expm1(float(e))) for e in edges[edges > x]] + [outside(z)])
        born = np.maximum(v[:-1] - v[1:], 0.0)                           # share of the bubbles of each date
        a, g = between(self.T_out[i, :, :on], self.T_out[i + 1, :, :on])
        new = min(on, len(self.front) - 1)
        s, ln, gamma = ([np.append(v[-1] * w, fresh)], [np.append(a, math.log(self.front[new]))],
                        [np.append(g, 1.0 + self.tilt[new])])
        k = min(j, len(born))
        if born[:k].sum() > 0.0:
            a, g = between(self.T_in[i, :, :k, :on], self.T_in[i + 1, :, :k, :on])
            s, ln, gamma = s + [(born[:k, None] * w).ravel()], ln + [a.ravel()], gamma + [g.ravel()]
        if born[k:].sum() > 0.0:                                         # bubbles younger than their date
            a, g = between(*(self.heated(self.T_out[q, :, :on], self.he_out[q, :, :on], q) for q in (i, i + 1)))
            s, ln, gamma = s + [born[k:].sum() * w], ln + [a], gamma + [g]
        return np.concatenate(s), np.concatenate(ln), np.concatenate(gamma)

    def gas(self, zs, w, outside, bubbles=False):
        """{z: (T0, gamma)}: means of ln T0 and gamma over space, or over the bubbles
        where there are any."""
        out = {}
        for z in zs:
            s, lt, g = self.patches(z, w, outside)
            n = int(np.searchsorted(self.i_h, self.node(z)[0], side="right")) + 1  # the first are outside
            if bubbles and s[n:].sum() > 0.0:
                s, lt, g = s[n:], lt[n:], g[n:]
            out[z] = (math.exp(float(s @ lt) / float(s.sum())), float(s @ g) / float(s.sum()))
        return out
