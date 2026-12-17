"""Check the nucleosynthesis solver against PRIMAT, PArthENoPE, PRyMordial and
the measured primordial abundances.

Comparisons, kept apart in the output:

  weak           lambda_0 and the end-of-annihilation ratios z = aT, z_nu and
                 N_eff against PRIMAT (Pitrou et al. 2018, Phys. Rep. 754, 1,
                 arXiv:1801.08023, Sect. 4, Tables 1 and 2)
  corrections    Y_p, D/H, 3He/H and 7Li/H for each weak-rate correction
                 against PRIMAT Table 5, with PRIMAT's inputs
  network        the same network run with PRIMAT's tabulated nuclear rates,
                 against PRIMAT Table 5 and PRyMordial (Burns, Tait & Valli
                 2024, arXiv:2307.07061, Fig. 3). The tables are read at run
                 time from the PRyMordial repository (GPL-3), checked by
                 SHA-256 and not stored here. Also the fourteen next reactions
                 among the same nuclides, to bound the size of the network.
  codes          the default rates against PArthENoPE 3.0 (the fits in Pisanti
                 et al. 2021, JCAP 04, 020, arXiv:2011.11537, App. B), the
                 PRIMAT 2024 and PArthENoPE 2017 tables shipped with CAMB,
                 CLASS's sBBN_2025 table (PArthENoPE 3.0) and PRyMordial's 2023
                 table (NACRE II rates)
  sensitivity    logarithmic derivatives against the scaling relations of
                 Pisanti et al. 2021 (Eqs. scalingD, scalingHe)
  data           Y_p (Aver et al. 2021), D/H (Cooke et al. 2018), 3He/H (Bania
                 et al. 2002) and 7Li/H (Sbordone et al. 2010) at the Planck
                 2018 baryon density, with the propagated uncertainties of
                 tau_n, omega_b and the four reactions that set D/H; and the
                 baryon density that the measured D/H implies
  recombination  z_*, r_*, theta_*, z_drag and r_drag with the computed helium,
                 against Planck 2018 and against the PArthENoPE-table helium

    python -m validation.bbn_check [--class-root ../scratch/class] [--offline]

CAMB (requirements-field.txt) supplies its BBN tables. Without --class-root
the CLASS row is left out; with --offline the PRIMAT-rate network and the
PRyMordial table are left out. Writes runs/bbn_check.json; takes about three
minutes.
"""
import argparse
import hashlib
import math
from pathlib import Path
import platform
import time
import urllib.request

import numpy as np

from immortalis import bbn as B
from immortalis.bbn import BBN, SOLVER_VERSION, lambda0
from immortalis.cosmology import Background
from immortalis.parameters import get_parameters
from immortalis.recombination import Recombination
from .qualification import write, read

PLANCK = "planck18_TTTEEE_lowE_lensing_BAO"
TAU_N_SIGMA = 0.5            # s, PDG 2024 (878.4 +- 0.5)
G_A_PRIMAT = 1.2723          # PRIMAT's g_A and f_WM, Table 10 of the paper
F_WM_PRIMAT = 1.853

# ---------------------------------------------------------------------------
# Published reference values
# ---------------------------------------------------------------------------
PRIMAT = dict(
    inputs=dict(omega_b=0.02225, tau_n=879.5, g_A=G_A_PRIMAT),
    # Sect. 4: the Born value, the value with radiative corrections and the
    # total; the finite-mass shifts are Table 2.
    lambda0=dict(born=1.63609, radiative=1.75838, fm_born=-3.3828e-3,
                 fm_radiative=-3.6201e-3, fm_wm_radiative=-3.6333e-3, total=1.75474),
    # Table 1, row "QED no, decoupling no" (incomplete decoupling, no QED)
    background=dict(z_end=1.39911, z_nu_end=1.00144, N_eff=3.0338),
    # Table 5: Y_P, D/H x 1e5, 3He/H x 1e5, 7Li/H x 1e10
    table5={
        "Born": (0.24262, 2.423, 1.069, 5.635),
        "Born+ID": (0.24274, 2.432, 1.070, 5.613),
        "Born+FM": (0.24374, 2.430, 1.070, 5.651),
        "Born+FM+WM": (0.24390, 2.430, 1.070, 5.654),
        "RC": (0.24577, 2.440, 1.071, 5.682),
        "RC+ID": (0.24588, 2.449, 1.073, 5.660),
        "RC+FM+WM": (0.24705, 2.447, 1.072, 5.701),
        "RC+FM+WM+ID": (0.24710, 2.456, 1.074, 5.678),
    },
)
LADDER = {"Born": (0, 0, 0, 0), "Born+ID": (0, 0, 0, 1), "Born+FM": (0, 1, 0, 0),
          "Born+FM+WM": (0, 1, 1, 0), "RC": (1, 0, 0, 0), "RC+ID": (1, 0, 0, 1),
          "RC+FM+WM": (1, 1, 1, 0), "RC+FM+WM+ID": (1, 1, 1, 1)}

# PRyMordial, Fig. 3 (blue, PRIMAT key rates): Monte Carlo means and standard
# deviations at omega_b = 0.02230, tau_n = 878.4 s, full 63-reaction network.
PRYM_FIG3 = dict(omega_b=0.02230, tau_n=878.4, Y_p_bbn=(0.24689, 0.00011),
                 D_H=(2.459e-5, 0.026e-5), He3_H=(1.042e-5, 0.013e-5),
                 Li7_H=(5.28e-10, 0.54e-10))

# Pisanti et al. 2021, App. B: D/H and Y_p = sum a_nm omega_b^(n-1) dN^(m-1),
# dN = N_eff - 3.045, tau_n = 879.4 s. Accuracy 0.1 % (D/H), 0.08 % (Y_p).
PISANTI_DH = (
    (7.4930781e-4, 1.1653472e-4, 6.290673e-6, -7.4481692e-7),
    (-0.17962147, -0.029246304, -2.0550163e-3, 3.4355779e-4),
    (21.264426, 3.5653547, 0.29138904, -0.063198045),
    (-1485.3582, -255.00941, -23.025325, 6.1447324),
    (64085.229, 11250.861, 1086.7839, -344.1985),
    (-1.6828042e6, -302010.18, -30515.713, 11173.375),
    (2.4702764e7, 4.5304844e6, 471076.15, -195500.17),
    (-1.5564167e8, -2.9152507e7, -3.0818069e6, 1.4274025e6),
)
PISANTI_YP = (
    (0.219017, 8.95576e-3, -5.16856e-3, 3.96732e-4),
    (2.59343, 1.55837, 1.58478, -0.110667),
    (-5.61747, -237.504, -254.63, 16.9548),
    (-12989., 20072.2, 22201.4, -1375.53),
    (1.00162e6, -1.00573e6, -1.13728e6, 63629.8),
    (-3.54918e7, 2.97276e7, 3.42807e7, -1.66343e6),
    (6.28119e8, -4.78915e8, -5.63747e8, 2.23671e7),
    (-4.48551e9, 3.24118e9, 3.90654e9, -1.15002e8),
)
PISANTI_TAU_N = 879.4
# Scaling relations, Pisanti et al. 2021 Eqs. (scalingD)/(scalingHe), at
# omega_b 0.02242, tau_n 879.4 s, N_eff 3.045; dN enters as (1 + dN/3.045).
PISANTI_SCALING = {
    "D_H": {"p(n,g)d": -0.20, "d(p,g)3He": -0.31, "d(d,n)3He": -0.51, "d(d,p)t": -0.42,
            "omega_b": -1.61, "tau_n": 0.43, "N_eff": 0.41},
    "Y_p_bbn": {"p(n,g)d": 0.005, "d(p,g)3He": 0.0002, "d(d,n)3He": 0.006, "d(d,p)t": 0.005,
                "omega_b": 0.04, "tau_n": 0.72, "N_eff": 0.16},
}
# Pisanti et al. 2021 Table 1: change of D/H (x 1e5) for a 1-sigma change of
# each rate alone, at D/H = 2.51e-5. Divided by the scaling exponent it gives
# the 1-sigma fractional rate uncertainty used below.
PISANTI_SIGMA_D = {"p(n,g)d": 0.002, "d(p,g)3He": 0.027, "d(d,n)3He": 0.018, "d(d,p)t": 0.013}
PISANTI_DH0 = 2.51

OBSERVED = {
    # Aver et al. 2021, JCAP 03, 027, arXiv:2010.04180 (abstract)
    "Y_p_bbn": dict(value=0.2453, sigma=0.0034, source="Aver et al. 2021, arXiv:2010.04180"),
    # Cooke, Pettini & Steidel 2018, ApJ 855, 102, arXiv:1710.11129 (abstract)
    "D_H": dict(value=2.527e-5, sigma=0.030e-5, source="Cooke et al. 2018, arXiv:1710.11129"),
    # as quoted in PRIMAT Table 8: Bania, Rood & Balser 2002 (upper bound) and
    # Sbordone et al. 2010 (Spite plateau)
    "He3_H": dict(value=1.1e-5, sigma=0.2e-5, upper_bound=True,
                  source="Bania et al. 2002 (Nature 415, 54), via PRIMAT Table 8"),
    "Li7_H": dict(value=1.58e-10, sigma_low=0.28e-10, sigma_high=0.35e-10,
                  source="Sbordone et al. 2010 (A&A 522, A26), via PRIMAT Table 8"),
}

# PRyMordial at commit 725d8a8 (vallima/PRyMordial on GitHub): PRIMAT key
# rates, the other rates of its 63-reaction network, and its 2023 table.
PRYM_COMMIT = "725d8a8db3ad5ea2630580d825c9d0d69ed76533"
PRYM_URL = f"https://raw.githubusercontent.com/vallima/PRyMordial/{PRYM_COMMIT}/"
PRIMAT_KEY_FILES = {   # our key -> (file, SHA-256)
    "npg": ("key_primat_rates/npdg", "257a9947ed9758e0d0f0a952313ba26c4b66c788f4c0104ddab760174cb1d9fd"),
    "dpg": ("key_primat_rates/dpHe3g", "286148ae9b9605e41083937dcc91c2395033b8fb6c9221abcf2f25f860eef347"),
    "ddn": ("key_primat_rates/ddHe3n", "4804d937668dfb8d9e5eedb8dfd46f39f48306771487625a77ebd26e6d30fbf4"),
    "ddp": ("key_primat_rates/ddtp", "516038fc7fb4e0b526c7a239efd20437bbeb2f3c5daf734d5d0478320d568790"),
    "tpg": ("key_primat_rates/tpag", "fb62c598a17297d3f150ade47c57fe5925f595515070b1040fff6dc4054e514f"),
    "tdn": ("key_primat_rates/tdan", "7509b062ad0817c8abb691facc9cb7294875bc7ab288a682ceab7d233bbbe244"),
    "tag": ("key_primat_rates/taLi7g", "25ea0e633c7b4cec10d562a8cfd4805e4b38a41cebe98e5a09af1e74f426617c"),
    "he3np": ("key_primat_rates/He3ntp", "c4fe99ef8d528f7ffa883809ec411ed169f3cab27b1fdc2c709bd1946afa7cef"),
    "he3dp": ("key_primat_rates/He3dap", "ec5784689cd3fbed9c35d84ba47a1bd16bda18b6a81600475d90c39f02272493"),
    "he3ag": ("key_primat_rates/He3aBe7g", "30465dd4802803c94da9ec3f141c512b09fdd496f00eceb575c0df9c6932f3de"),
    "be7np": ("key_primat_rates/Be7nLi7p", "6065652b3c3ccb08f646e7935bfa1912a91712bb5ec784481f6e747d29d95502"),
    "li7pa": ("key_primat_rates/Li7paa", "236793ed429e84cabdfb8021dce72a31e725e86a6f62fe606ba0c192e382ec39"),
    "be7na": ("other_nucl_rates/Be7naa", "8d9b21e53ea7f8ca38c220939f54e6e5e4809585b2fd6aad6673e54ddbcbe7b7"),
}
EXTRA_REACTIONS = {   # file -> (reactants, products, SHA-256); taken as irreversible
    "dntg": (("d", "n"), ("t",), "4422cb2ba7ba7ed9e4711bb05bb48d1bde2edefa5a3e5886b85ea00520388455"),
    "He3nag": (("He3", "n"), ("He4",), "fdc890bc36a473dc4b22f9e078eb7f877f4cee1fc9371eac77744abc6c337a32"),
    "ddag": (("d", "d"), ("He4",), "4fd6773e0c51234dbaab67b832666dcb5007abd8dd36dc6d308209168a5f9e3b"),
    "He3tad": (("He3", "t"), ("He4", "d"), "5eff9a65354071ec52df0aeeb58fc773cfb1aada133e9e3fc929fd4d8e0a80d2"),
    "He3tanp": (("He3", "t"), ("He4", "n", "p"), "2d3b982866e0c413b3e51d33ec44e4dd5eb64b9f212126cf4ac941caaf3d01e8"),
    "ttann": (("t", "t"), ("He4", "n", "n"), "ffb99a52d39d8edbc424945ae6361a533253152b7b7082027c9476720e8743b3"),
    "He3He3app": (("He3", "He3"), ("He4", "p", "p"), "50054c167519cf20433227684dc67c07d68484e3810f9666305fb61072b77479"),
    "Li7daan": (("Li7", "d"), ("He4", "He4", "n"), "c39e4b03a8518a5319726b7d9364f4fd366125f087127f96e8a84902dc56b5ed"),
    "Be7daap": (("Be7", "d"), ("He4", "He4", "p"), "65b36051bb9a23c140a4f3a067f0ca4c98f79cec22cc2b95ca5e8656815f4611"),
    "Li7paag": (("Li7", "p"), ("He4", "He4"), "5a1dfb3748956e995824f7abe83a87c49e6d5a5b4774c31edbdde719072b4eb0"),
    "Be7taanp": (("Be7", "t"), ("He4", "He4", "n", "p"), "0ac31465e80e9bdb31015ccfbafc50d6aee4f5666329e7b81048069e03ff3740"),
    "Li7taann": (("Li7", "t"), ("He4", "He4", "n", "n"), "a2c0e13b4c5352ca8ba865e9e06bc257a72f551463bd885ccdaf69abe8d17b56"),
    "Be7He3ppaa": (("Be7", "He3"), ("He4", "He4", "p", "p"), "51748ca68df78381b687eccb4ffea36140167313046b0e453a8cae7afae13c84"),
    "Li7He3aanp": (("Li7", "He3"), ("He4", "He4", "n", "p"), "2386b4036d633e0b824e866d5b54825c3846b13324f60d720f1d1f9ddec270b7"),
}
PRYM_TABLE = ("PRyM_Yp_DH_cosmoMC_2023.dat",
              "bf4d16855ec08ded5e1bc4ebfb298b772feb9a69effd26f457abe00d814dfc41")

ABUND = ("Y_p_bbn", "Y_p", "D_H", "He3_H", "Li7_H")


def abundances(b):
    return {k: getattr(b, k) for k in ABUND}


# ---------------------------------------------------------------------------
# PRyMordial files
# ---------------------------------------------------------------------------
def fetch(path, digest):
    data = urllib.request.urlopen(PRYM_URL + path, timeout=60).read()
    if hashlib.sha256(data).hexdigest() != digest:
        raise ValueError(f"SHA-256 mismatch for {path}")
    return data.decode("ascii")


def rate_table(text):
    """(ln T9, ln rate) columns of a PRyMordial rate file."""
    lx, ly = [], []
    for line in text.splitlines():
        if line.startswith("#") or not line.strip():
            continue
        t9, r = (float(v) for v in line.split()[:2])
        lx.append(math.log(t9))
        ly.append(math.log(max(r, 1e-300)))
    return lx, ly


def table_rate(tab, T9):
    lx, ly = tab
    x = math.log(min(max(T9, 1e-3), 10.0))
    i = min(max(np.searchsorted(lx, x) - 1, 0), len(lx) - 2)
    w = (x - lx[i]) / (lx[i + 1] - lx[i])
    return math.exp(ly[i] + w * (ly[i + 1] - ly[i]))


def tabulated_bbn(tables, extra=None):
    """A BBN class whose forward rates come from tables, optionally with
    extra irreversible reactions."""
    class Tabulated(BBN):
        def _build_nuclear(self):
            super()._build_nuclear()
            for name, (reac, prod, tab) in (extra or {}).items():
                self._react.append(dict(
                    label=name, r=[B._IDX[s] for s in reac], p=[B._IDX[s] for s in prod],
                    key=name, pref=0.0, Q=0.0, nphot=0, factor=1.0,
                    fr=math.prod(math.factorial(v) for v in B._multiplicity(reac).values()),
                    fp=math.prod(math.factorial(v) for v in B._multiplicity(prod).values())))

        def nuclear_rate(self, key, T9):
            if key in tables:
                return table_rate(tables[key], T9)
            return table_rate(extra[key][2], T9)
    return Tabulated


# ---------------------------------------------------------------------------
# Tables of other codes
# ---------------------------------------------------------------------------
def pisanti(a, omega_b, dN):
    return sum(a[n][m] * omega_b ** n * dN ** m for n in range(8) for m in range(4))


def column_table(rows, omega_b, cols):
    """Cubic interpolation in omega_b of a table at Delta N = 0."""
    from scipy.interpolate import CubicSpline
    rows = rows[np.isclose(rows[:, 2], 0.0)]
    rows = rows[np.argsort(rows[:, 0])]
    return {name: float(CubicSpline(rows[:, 0], rows[:, c])(omega_b)) for name, c in cols.items()}


def camb_tables(omega_b):
    import camb
    d = Path(camb.__file__).parent
    out = {}
    cols = dict(eta10=1, Y_p=3, Y_p_bbn=4, D_H=6)
    for name, tau, note in (
            ("PRIMAT_Yp_DH_ErrorMC_2024.dat", 878.4, "PRIMAT 2024 (LUNA d(p,g)), via CAMB"),
            ("PArthENoPE_880.2_standard.dat", 880.2, "PArthENoPE 2017, via CAMB")):
        rows = np.loadtxt(d / name)
        vals = column_table(rows, omega_b, cols)
        if "PRIMAT" in name:
            vals.update(column_table(rows, omega_b, dict(sigma_Y_p_bbn=5, sigma_D_H=7)))
        out[name] = dict(tau_n=tau, source=note, camb=camb.__version__, **vals)
    return out


def class_table(root, omega_b):
    from .class_build import REV
    path = Path(root) / "external" / "bbn" / "sBBN_2025.dat"
    rows = [line.split() for line in path.read_text().splitlines()
            if line.strip() and not line.startswith("#")]
    data = np.array([[float(v) for v in r] for r in rows[1:]])
    data = np.column_stack([data[:, 0], data[:, 2], data[:, 1]])   # ombh2, YHe, dN
    vals = column_table(data, omega_b, dict(Y_p=1))
    return dict(tau_n=878.4, source="CLASS external/bbn/sBBN_2025.dat (PArthENoPE 3.0)",
                class_revision=REV, sha256=hashlib.sha256(path.read_bytes()).hexdigest(), **vals)


def prym_table(text, omega_b):
    rows = np.loadtxt(text.splitlines())
    vals = column_table(rows, omega_b, dict(eta10=1, Y_p=3, Y_p_bbn=4, sigma_Y_p_bbn=5,
                                            D_H=6, sigma_D_H=7))
    return dict(tau_n=878.4, source=f"PRyMordial {PRYM_TABLE[0]} at {PRYM_COMMIT[:7]} "
                                    "(NACRE II key rates with LUNA d(p,g))", **vals)


# ---------------------------------------------------------------------------
def log_derivative(make, base, key, step):
    up, down = abundances(make(1 + step)), abundances(make(1 - step))
    return {k: math.log(up[k] / down[k]) / math.log((1 + step) / (1 - step)) for k in base}


def check(class_root=None, offline=False):
    import camb
    started = time.time()
    p = get_parameters(PLANCK)
    tau_n = B.K.value("tau_n")
    result = dict(solver=SOLVER_VERSION, parameter_set=p.name, tau_n_s=tau_n,
                  environment=dict(python=platform.python_version(), platform=platform.platform(),
                                   camb=camb.__version__, numpy=np.__version__))

    # --- weak rates and background against PRIMAT -----------------------
    lam = dict(born=lambda0(False, False, False, G_A_PRIMAT, F_WM_PRIMAT),
               radiative=lambda0(True, False, False, G_A_PRIMAT, F_WM_PRIMAT))
    lam["fm_born"] = lambda0(False, True, False, G_A_PRIMAT, F_WM_PRIMAT) - lam["born"]
    lam["fm_radiative"] = lambda0(True, True, False, G_A_PRIMAT, F_WM_PRIMAT) - lam["radiative"]
    lam["total"] = lambda0(True, True, True, G_A_PRIMAT, F_WM_PRIMAT)
    lam["fm_wm_radiative"] = lam["total"] - lam["radiative"]
    inp = PRIMAT["inputs"]
    full = BBN(inp["omega_b"], tau_n=inp["tau_n"], g_A=inp["g_A"])
    bgr = dict(z_end=full.z_end, z_nu_end=full.znu_end, N_eff=full.N_eff)
    result["weak"] = dict(
        lambda0={k: dict(ours=v, primat=PRIMAT["lambda0"][k],
                         relative=v / PRIMAT["lambda0"][k] - 1) for k, v in lam.items()},
        background={k: dict(ours=v, primat=PRIMAT["background"][k], difference=v - PRIMAT["background"][k])
                    for k, v in bgr.items()})

    # --- correction ladder against PRIMAT Table 5 -------------------------
    ladder, base = {}, None
    for name, (rc, fm, wm, idc) in LADDER.items():
        b = full if name == "RC+FM+WM+ID" else BBN(
            inp["omega_b"], tau_n=inp["tau_n"], g_A=inp["g_A"], radiative=bool(rc),
            finite_mass=bool(fm), weak_magnetism=bool(wm), incomplete_decoupling=bool(idc))
        ref = PRIMAT["table5"][name]
        if base is None:
            base = (b.Y_p_bbn, ref[0])
        ladder[name] = dict(
            ours=abundances(b), primat=dict(Y_p_bbn=ref[0], D_H=ref[1] * 1e-5,
                                            He3_H=ref[2] * 1e-5, Li7_H=ref[3] * 1e-10),
            shift_from_born=dict(ours=b.Y_p_bbn - base[0], primat=ref[0] - base[1]),
            Y_p_bbn_difference=b.Y_p_bbn - ref[0], D_H_relative=b.D_H / (ref[1] * 1e-5) - 1)
    result["corrections"] = ladder

    # --- network with PRIMAT's tabulated rates ----------------------------
    prym_text = None
    if not offline:
        tables = {k: rate_table(fetch(f"PRyMrates/nuclear/{f}.txt", h))
                  for k, (f, h) in PRIMAT_KEY_FILES.items()}
        extra = {name: (reac, prod, rate_table(fetch(f"PRyMrates/nuclear/other_nucl_rates/{name}.txt", h)))
                 for name, (reac, prod, h) in EXTRA_REACTIONS.items()}
        prym_text = fetch(*PRYM_TABLE)
        T13 = tabulated_bbn(tables)
        T27 = tabulated_bbn(tables, extra)
        ref = PRIMAT["table5"]["RC+FM+WM+ID"]
        a13 = abundances(T13(inp["omega_b"], tau_n=inp["tau_n"], g_A=inp["g_A"]))
        a27 = abundances(T27(inp["omega_b"], tau_n=inp["tau_n"], g_A=inp["g_A"]))
        f7 = PRYM_FIG3
        a_prym = abundances(T27(f7["omega_b"], tau_n=f7["tau_n"]))
        ref_d = dict(Y_p_bbn=ref[0], D_H=ref[1] * 1e-5, He3_H=ref[2] * 1e-5, Li7_H=ref[3] * 1e-10)
        swaps = {}
        for key in PRIMAT_KEY_FILES:
            mine = {key}

            class Swap(T13):
                def nuclear_rate(self, k, T9, _mine=mine):
                    if k in _mine:
                        return BBN.nuclear_rate(self, k, T9)
                    return T13.nuclear_rate(self, k, T9)
            s = abundances(Swap(inp["omega_b"], tau_n=inp["tau_n"], g_A=inp["g_A"]))
            swaps[key] = {k: s[k] / a13[k] - 1 for k in ("Y_p_bbn", "D_H", "He3_H", "Li7_H")}
        ratio_T9 = (0.03, 0.06, 0.1, 0.3, 1.0, 3.0)
        ratios = {k: {f"{t}": full.nuclear_rate(k, t) / table_rate(tables[k], t) for t in ratio_T9}
                  for k in PRIMAT_KEY_FILES}
        result["network"] = dict(
            source=f"PRyMordial {PRYM_COMMIT} PRyMrates/nuclear (PRIMAT compilation)",
            primat_table5=ref_d,
            ours_13_reactions=a13, ours_27_reactions=a27,
            relative_to_primat={k: a13[k] / ref_d[k] - 1 for k in ref_d},
            effect_of_14_more={k: a27[k] / a13[k] - 1 for k in ref_d},
            prymordial_fig3=dict(inputs=dict(omega_b=f7["omega_b"], tau_n=f7["tau_n"]),
                                 ours_27_reactions=a_prym,
                                 prymordial={k: f7[k] for k in ("Y_p_bbn", "D_H", "He3_H", "Li7_H")}),
            our_rate_in_primat_network=swaps,
            rate_ratio_ours_over_primat=ratios)

    # --- other codes, default rates ---------------------------------------
    codes = {}
    for wb in (0.02225, p.omega_b):
        row = {}
        b_pis = BBN(wb, tau_n=PISANTI_TAU_N)
        row["parthenope_3_fit"] = dict(
            tau_n=PISANTI_TAU_N, source="Pisanti et al. 2021 App. B fit",
            reference=dict(Y_p_bbn=pisanti(PISANTI_YP, wb, 0.0), D_H=pisanti(PISANTI_DH, wb, 0.0)),
            ours=abundances(b_pis))
        b_def = BBN(wb)
        ours_def = abundances(b_def)
        for name, ref in camb_tables(wb).items():
            b_t = b_def if ref["tau_n"] == tau_n else BBN(wb, tau_n=ref["tau_n"])
            row[name] = dict(reference=ref, ours=abundances(b_t))
        if class_root:
            row["class_sBBN_2025"] = dict(reference=class_table(class_root, wb), ours=ours_def)
        if prym_text is not None:
            row["prymordial_2023"] = dict(reference=prym_table(prym_text, wb), ours=ours_def)
        for r in row.values():
            r["difference"] = {k: r["ours"][k] - r["reference"][k] for k in ("Y_p_bbn", "Y_p")
                               if k in r["reference"]}
            if "D_H" in r["reference"]:
                r["D_H_relative"] = r["ours"]["D_H"] / r["reference"]["D_H"] - 1
        codes[f"{wb}"] = row
    # Extra radiation against the PArthENoPE 3.0 fit. Its Delta N counts extra
    # species on top of the standard N_eff = 3.045, which includes the QED
    # plasma correction that this solver leaves out; that correction does not
    # act like extra radiation (PRIMAT Table 5: Y_p unchanged), so the fit is
    # read at the same Delta N, not at our N_eff - 3.045.
    for dN in (-1.0, 1.0):
        b = BBN(p.omega_b, tau_n=PISANTI_TAU_N, delta_N=dN)
        ref = dict(Y_p_bbn=pisanti(PISANTI_YP, p.omega_b, dN), D_H=pisanti(PISANTI_DH, p.omega_b, dN))
        codes[f"delta_N_{dN:+.0f}"] = dict(
            N_eff=b.N_eff, ours=abundances(b), parthenope_3_fit=ref,
            Y_p_bbn_difference=b.Y_p_bbn - ref["Y_p_bbn"], D_H_relative=b.D_H / ref["D_H"] - 1)
    result["codes"] = codes

    # --- sensitivities against Pisanti's scaling relations ----------------
    wb0 = 0.02242
    base_run = BBN(wb0, tau_n=PISANTI_TAU_N)
    base = abundances(base_run)
    sens = {}
    for label in PISANTI_SIGMA_D:
        sens[label] = log_derivative(lambda f: BBN(wb0, tau_n=PISANTI_TAU_N, rate_factors={label: f}),
                                     base, label, 0.05)
    sens["omega_b"] = log_derivative(lambda f: BBN(wb0 * f, tau_n=PISANTI_TAU_N), base, "omega_b", 0.02)
    sens["tau_n"] = log_derivative(lambda f: BBN(wb0, tau_n=PISANTI_TAU_N * f), base, "tau_n", 0.01)
    neff0 = base_run.N_eff
    sens["N_eff"] = log_derivative(
        lambda f: BBN(wb0, tau_n=PISANTI_TAU_N, delta_N=(f - 1) * neff0), base, "N_eff", 0.1)
    result["sensitivity"] = dict(
        at=dict(omega_b=wb0, tau_n=PISANTI_TAU_N),
        ours={k: {q: v[q] for q in ABUND} for k, v in sens.items()},
        pisanti_2021=PISANTI_SCALING)

    # --- data: measured abundances at the Planck baryon density -----------
    default = BBN(p.omega_b)
    ab = abundances(default)
    rate_sigma = {k: v / (PISANTI_DH0 * abs(PISANTI_SCALING["D_H"][k])) for k, v in PISANTI_SIGMA_D.items()}
    sw = p.sigma["omega_b"] / p.omega_b
    st = TAU_N_SIGMA / tau_n
    data = {}
    for q in ("Y_p_bbn", "D_H", "He3_H", "Li7_H"):
        v = ab[q]
        rates = v * math.sqrt(sum((sens[k][q] * s) ** 2 for k, s in rate_sigma.items()))
        s_tau = abs(v * sens["tau_n"][q] * st)
        s_wb = abs(v * sens["omega_b"][q] * sw)
        obs = OBSERVED[q]
        row = dict(ours=v, sigma_tau_n=s_tau, sigma_d_rates=rates, sigma_omega_b=s_wb,
                   observed=obs)
        if "sigma" in obs and not obs.get("upper_bound"):
            tot = math.sqrt(obs["sigma"] ** 2 + rates ** 2 + s_tau ** 2 + s_wb ** 2)
            row["pull"] = (v - obs["value"]) / tot
        elif q == "Li7_H":
            row["ratio_to_observed"] = v / obs["value"]
            row["pull_observational_only"] = (v - obs["value"]) / obs["sigma_high"]
        else:
            row["below_upper_bound"] = v < obs["value"] + obs["sigma"]
        data[q] = row
    # baryon density from the measured deuterium
    a_w = sens["omega_b"]["D_H"]
    obs = OBSERVED["D_H"]
    wb_d = p.omega_b * (obs["value"] / ab["D_H"]) ** (1.0 / a_w)
    rel = math.sqrt((obs["sigma"] / obs["value"]) ** 2 + (data["D_H"]["sigma_d_rates"] / ab["D_H"]) ** 2
                    + (data["D_H"]["sigma_tau_n"] / ab["D_H"]) ** 2) / abs(a_w)
    data["omega_b_from_D_H"] = dict(value=wb_d, sigma=wb_d * rel, planck=p.omega_b,
                                    planck_sigma=p.sigma["omega_b"],
                                    pull=(wb_d - p.omega_b) / math.hypot(wb_d * rel, p.sigma["omega_b"]))
    data["rate_sigma_fraction"] = rate_sigma
    data["tau_n_sigma_s"] = TAU_N_SIGMA
    result["data"] = data

    # --- recombination with the computed helium ---------------------------
    rec = {}
    from camb import bbn as camb_bbn
    Y_table = float(camb_bbn.BBN_table_interpolator("PArthENoPE_880.2_standard.dat").Y_He(
        p.omega_b, p.N_eff - 3.046))
    for name, Y in (("computed", ab["Y_p"]), ("parthenope_table", Y_table)):
        a = Recombination(Background(p), helium_fraction=Y).acoustic_scales()
        rec[name] = dict(helium_mass_fraction=Y, values={
            k: dict(ours=a[k], planck=p.reference[k], sigma=p.reference_sigma[k],
                    pull=(a[k] - p.reference[k]) / p.reference_sigma[k])
            for k in ("z_star", "r_star_Mpc", "theta_star_100", "z_drag", "r_drag_Mpc")})
    rec["computed_minus_table"] = {k: rec["computed"]["values"][k]["ours"] - rec["parthenope_table"]["values"][k]["ours"]
                                   for k in rec["computed"]["values"]}
    result["recombination"] = rec

    # --- convergence -----------------------------------------------------
    conv = {}
    for rtol in (1e-6, 1e-7):
        b = BBN(p.omega_b, rtol=rtol)
        conv[f"{rtol:.0e}"] = dict(steps=b.n_steps, **{k: getattr(b, k) / ab[k] - 1 for k in ABUND})
    result["convergence_against_rtol_1e-5"] = conv

    # --- the default solution --------------------------------------------
    hist = []
    for T in (10.0, 3.0, 1.0, 0.7, 0.5, 0.3, 0.2, 0.1, 0.09, 0.08, 0.075, 0.07, 0.065,
              0.06, 0.05, 0.04, 0.03, 0.02, 0.01, 0.003, 0.001):
        y = default.abundances(T)
        hist.append(dict(T_MeV=T, t_s=default.time(T), T_nu_MeV=default.T_nu(T), **y))
    result["default_solution"] = dict(summary=default.summary(), history=hist)
    result["seconds"] = time.time() - started
    return result


def replay(out, rtol=1e-5):
    """Recompute the standard-library parts of the stored record (no CAMB,
    no download): the default solution, PRIMAT's inputs and lambda_0.

    Tolerance 1e-5, the integrator's: another platform may take a slightly
    different step sequence. The history is interpolated between steps, so
    it is compared at 1e-3, and only where the abundances vary smoothly.
    """
    rec = read(Path(out) / "bbn_check.json")

    def close(a, b, where, tol=rtol):
        if not math.isclose(a, b, rel_tol=tol, abs_tol=1e-30):
            raise ValueError(f"BBN mismatch at {where} ({a} vs {b})")
    default = BBN(get_parameters(rec["parameter_set"]).omega_b)
    stored = rec["default_solution"]
    for k in ABUND:
        close(getattr(default, k), stored["summary"][k], "default/" + k)
    for row in stored["history"]:
        y = default.abundances(row["T_MeV"])
        for s in ("p", "He4") if row["T_MeV"] < 0.1 else ("n", "p"):
            close(y[s], row[s], f"default/T={row['T_MeV']}/{s}", 1e-3)
        close(default.time(row["T_MeV"]), row["t_s"], f"default/T={row['T_MeV']}/t")
    inp = PRIMAT["inputs"]
    full = BBN(inp["omega_b"], tau_n=inp["tau_n"], g_A=inp["g_A"])
    for k, v in rec["corrections"]["RC+FM+WM+ID"]["ours"].items():
        close(getattr(full, k), v, "primat_inputs/" + k)
    close(lambda0(True, True, True, G_A_PRIMAT, F_WM_PRIMAT),
          rec["weak"]["lambda0"]["total"]["ours"], "lambda0")
    if abs(rec["weak"]["lambda0"]["total"]["relative"]) > 1e-4:
        raise ValueError("lambda_0 departs from PRIMAT by more than 1e-4")
    for name, row in rec["corrections"].items():
        if abs(row["shift_from_born"]["ours"] - row["shift_from_born"]["primat"]) > 2e-5:
            raise ValueError(f"Correction {name} departs from PRIMAT Table 5")
    return rec


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--class-root", type=Path)
    ap.add_argument("--offline", action="store_true")
    ap.add_argument("--out", type=Path, default=Path("runs"))
    args = ap.parse_args()
    res = check(args.class_root, args.offline)
    write(args.out / "bbn_check.json", res)
    d = res["data"]
    for q in ("Y_p_bbn", "D_H", "He3_H", "Li7_H"):
        row = d[q]
        print(f"{q:8s} ours {row['ours']:.5g}  observed {row['observed']['value']:.5g}"
              + (f"  pull {row['pull']:+.2f}" if "pull" in row else ""))
    w = d["omega_b_from_D_H"]
    print(f"omega_b from D/H {w['value']:.5f} +/- {w['sigma']:.5f} (Planck {w['planck']} +/- "
          f"{w['planck_sigma']}, pull {w['pull']:+.2f})")
    print(f"{res['seconds']:.0f} s")
