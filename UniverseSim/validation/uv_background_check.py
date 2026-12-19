"""Check the ultraviolet background against Puchwein et al.'s own
calculation and against measured photoionization rates, mean free paths and
gas temperatures.

Puchwein, Haardt, Haehnelt & Madau 2019 (P19), MNRAS 485, 47,
doi:10.1093/mnras/stz222, arXiv:1801.04931.

Four kinds of comparison, kept apart in the output:

  same_model     P19's sources (their Eqs. 12, 14 and 16 and their Fig. 3
                 curves), absorbers (their Table 1) and ionized fractions
                 (their Fig. 5) put through this solver, against the rates of
                 their Table D1 and the mean free paths of their Fig. 2; the
                 absorber integral alone against Fig. 2 for P19 and HM12
  data           the measured galaxies and quasars of ionizing_sources_check
                 (the Robertson et al. 2015 escape fraction, and the escape
                 fraction fitted there to tau, two emissivity sets and the
                 neutral fractions): H I photoionization rates measured from
                 the Lyman-alpha forest (Becker & Bolton 2013, Gaikwad et al.
                 2023), mean free paths measured in quasar spectra (Worseck
                 et al. 2014, Becker et al. 2021) and from the forest
                 (Gaikwad et al. 2023), and the gas temperatures of igm_check
                 with igm.py driven by this background
  sensitivity    galaxy spectral index, recombination emission, absorber
                 numbers, HM12 absorbers, helium in absorbers
  numerics       a transparent universe against direct quadrature, halved
                 and doubled steps, more absorber nodes, a tighter iteration

    python -m validation.uv_background_check

Needs numpy, scipy and camb (for the helium fraction, as the other checks).
Writes runs/uv_background_check.json; takes about five minutes.
"""
import argparse
import math
from pathlib import Path
import platform
import time

import numpy as np

from immortalis.cosmology import Background
from immortalis.igm import IntergalacticGas, UVB_PUCHWEIN2019, thermal_state
from immortalis.ionizing_sources import IonizingSources
from immortalis.parameters import get_parameters
from immortalis.recombination import Recombination
from immortalis.uv_background import (E_HEII, E_HI, SOLVER_VERSION, UVBackground,
                                      absorber_distribution, cross_section, from_sources)
from .igm_check import T0_DATA, compare_slopes, data_redshifts, slope_check, temperature_data
from .ionizing_sources_check import FIDUCIAL, FIDUCIAL_SOURCE
from .qualification import read, write
from .recombination_check import BBN_TABLE, bbn_helium

PARAMETER_SET = "planck18_TTTEEE_lowE_lensing_BAO"
Z_TABLE = (0.0, 0.5, 1.0, 1.5, 2.0, 2.4, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0,
           8.0, 10.0, 12.0, 15.0)

_C_KM = 299792.458
_H_ERG = 6.62607015e-27
_MPC_CM = 3.0856775814913673e24

# ---------------------------------------------------------------------------
# P19 curves, digitized on 18 December 2026 from the vector paths of the
# figure PDFs in the arXiv source of 1801.04931 (v1) with PyMuPDF, each axis
# calibrated on its tick marks: Q_HII and Q_HeIII (dashed curves of the
# ionization panel of Fig. 5), log10 of the galaxy 912 A emissivity (erg/s/Hz
# per comoving Mpc^3, Fig. 3), log10 of the H I-ionizing photons emitted per
# second per hydrogen atom (Fig. 4, upper left), and log10 of the proper mean
# free path in Mpc at 912 A (fiducial, in neutral gas, and for HM12) and at
# 228 A (fiducial) (Fig. 2). Checks of the digitization: the quasar curve of
# Fig. 3 follows P19 Eq. 16 to 0.002 dex, the neutral-gas mean free path
# follows (1 + z)^-3 to 1e-4 dex, and Gamma_HI at z = 0 read from Fig. 4
# equals Table D1 (6.06e-14 s^-1). Rows are (z, value).
P19_Q_HII = (
    (0.001, 0.99985), (0.050, 0.99985), (0.102, 0.99985), (0.156, 0.99985),
    (0.213, 0.99985), (0.272, 0.99985), (0.335, 0.99985), (0.400, 0.99985),
    (0.469, 0.99985), (0.541, 0.99985), (0.616, 0.99985), (0.696, 0.99985),
    (0.779, 0.99985), (0.866, 0.99985), (0.958, 0.99985), (1.054, 0.99985),
    (1.155, 0.99985), (1.260, 0.99985), (1.371, 0.99985), (1.488, 0.99985),
    (1.610, 0.99985), (1.738, 0.99985), (1.873, 0.99985), (2.014, 0.99985),
    (2.162, 0.99985), (2.317, 0.99985), (2.479, 0.99985), (2.650, 0.99985),
    (2.830, 0.99985), (3.018, 0.99985), (3.215, 0.99985), (3.422, 0.99985),
    (3.639, 0.99985), (3.867, 0.99985), (4.106, 0.99985), (4.356, 0.99985),
    (4.619, 0.99985), (4.895, 0.99985), (5.185, 0.99985), (5.489, 0.99985),
    (5.807, 0.99985), (6.141, 0.99985), (6.492, 0.92147), (6.860, 0.76503),
    (7.246, 0.63353), (7.651, 0.52372), (8.076, 0.43048), (8.521, 0.35455),
    (8.989, 0.29010), (9.479, 0.23653), (9.994, 0.19132), (10.534, 0.15347),
    (11.100, 0.12173), (11.695, 0.09652), (12.318, 0.07576), (12.972, 0.05795),
    (13.658, 0.04273), (14.378, 0.03126), (15.133, 0.02058), (15.926, 0.01219),
)
P19_Q_HEIII = (
    (0.001, 0.99985), (0.050, 0.99985), (0.102, 0.99985), (0.156, 0.99985),
    (0.213, 0.99985), (0.272, 0.99985), (0.335, 0.99985), (0.400, 0.99985),
    (0.469, 0.99985), (0.541, 0.99985), (0.616, 0.99985), (0.696, 0.99985),
    (0.779, 0.99985), (0.866, 0.99985), (0.958, 0.99985), (1.054, 0.99985),
    (1.155, 0.99985), (1.260, 0.99985), (1.371, 0.99985), (1.488, 0.99985),
    (1.610, 0.99985), (1.738, 0.99985), (1.873, 0.99985), (2.014, 0.99985),
    (2.162, 0.99985), (2.317, 0.99985), (2.479, 0.99985), (2.650, 0.99985),
    (2.830, 0.99985), (3.018, 0.94340), (3.215, 0.73565), (3.422, 0.56405),
    (3.639, 0.42548), (3.867, 0.31549), (4.106, 0.23023), (4.356, 0.16428),
    (4.619, 0.11543), (4.895, 0.08077), (5.185, 0.05651), (5.489, 0.03900),
    (5.807, 0.02616), (6.141, 0.01496), (6.492, 0.00754), (6.860, 0.00419),
    (7.246, 0.00243), (7.651, 0.00147), (8.076, 0.00094), (8.521, 0.00065),
    (8.989, 0.00049), (9.479, 0.00041), (9.994, 0.00037), (10.534, 0.00034),
    (11.100, 0.00032), (11.695, 0.00031), (12.318, 0.00030), (12.972, 0.00029),
    (13.658, 0.00029), (14.378, 0.00028), (15.133, 0.00029), (15.926, 0.00029),
)
P19_LOG_EPS912_GALAXIES = (
    (0.828, 23.000), (0.861, 23.049), (0.955, 23.182), (1.053, 23.313), (1.152, 23.443),
    (1.256, 23.569), (1.366, 23.693), (1.487, 23.812), (1.607, 23.927), (1.733, 24.036),
    (1.871, 24.139), (2.013, 24.233), (2.156, 24.319), (2.315, 24.400), (2.479, 24.473),
    (2.650, 24.540), (2.825, 24.601), (3.017, 24.658), (3.215, 24.708), (3.417, 24.756),
    (3.637, 24.799), (3.867, 24.841), (4.103, 24.881), (4.356, 24.920), (4.619, 24.956),
    (4.893, 24.992), (5.184, 25.026), (5.486, 25.059), (5.804, 25.092), (6.138, 25.124),
    (6.489, 25.157), (6.857, 25.133), (7.246, 25.078), (7.647, 25.023), (8.075, 24.969),
    (8.519, 24.916), (8.991, 24.862), (9.479, 24.807), (9.995, 24.753), (10.000, 24.753),
)
P19_LOG_NDOT_HI_PER_H = (
    (0.000, -17.041), (0.049, -16.964), (0.101, -16.889), (0.155, -16.814),
    (0.211, -16.741), (0.271, -16.668), (0.333, -16.597), (0.399, -16.527),
    (0.467, -16.459), (0.539, -16.393), (0.615, -16.329), (0.694, -16.267),
    (0.778, -16.208), (0.865, -16.152), (0.957, -16.098), (1.053, -16.049),
    (1.154, -16.003), (1.259, -15.962), (1.370, -15.926), (1.487, -15.895),
    (1.609, -15.869), (1.737, -15.849), (1.871, -15.835), (2.013, -15.828),
    (2.160, -15.827), (2.316, -15.832), (2.479, -15.842), (2.649, -15.858),
    (2.829, -15.878), (3.017, -15.900), (3.214, -15.925), (3.421, -15.950),
    (3.638, -15.972), (3.866, -15.991), (4.105, -16.004), (4.356, -16.010),
    (4.619, -16.009), (4.895, -16.002), (5.184, -15.987), (5.488, -15.965),
    (5.807, -15.938), (6.141, -15.907), (6.492, -15.926), (6.859, -15.972),
    (7.246, -16.018), (7.650, -16.063), (8.075, -16.109), (8.521, -16.155),
    (8.989, -16.202), (9.479, -16.250), (9.994, -16.299), (10.530, -16.349),
    (11.100, -16.401), (11.690, -16.457),
)
P19_LOG_MFP912_NEUTRAL = (
    (0.000, -0.5667), (0.049, -0.6291), (0.101, -0.6915), (0.155, -0.7541),
    (0.211, -0.8165), (0.271, -0.8790), (0.333, -0.9414), (0.399, -1.0039),
    (0.468, -1.0664), (0.540, -1.1289), (0.615, -1.1913), (0.695, -1.2538),
    (0.778, -1.3163), (0.865, -1.3788), (0.957, -1.4412), (1.053, -1.5038),
    (1.154, -1.5664), (1.259, -1.6284), (1.370, -1.6909), (1.487, -1.7537),
    (1.609, -1.8161), (1.737, -1.8785), (1.871, -1.9408), (2.013, -2.0037),
    (2.160, -2.0657), (2.316, -2.1285), (2.479, -2.1910), (2.649, -2.2532),
    (2.829, -2.3159), (3.017, -2.3784), (3.214, -2.4407), (3.421, -2.5032),
    (3.638, -2.5657), (3.866, -2.6282), (4.105, -2.6907), (4.356, -2.7532),
    (4.619, -2.8156), (4.895, -2.8781), (5.184, -2.9405), (5.488, -3.0030),
    (5.807, -3.0655), (6.141, -3.1279), (6.492, -3.1904), (6.859, -3.2528),
    (7.246, -3.3154), (7.650, -3.3777), (8.075, -3.4402), (8.521, -3.5027),
    (8.989, -3.5652), (9.479, -3.6276), (9.994, -3.6901), (10.530, -3.7521),
    (11.100, -3.8150), (11.690, -3.8770), (12.320, -3.9402), (12.970, -4.0023),
    (13.660, -4.0651), (14.380, -4.1275), (15.130, -4.1896), (15.930, -4.2526),
)
P19_LOG_MFP912 = (
    (0.000, 3.7552), (0.049, 3.7212), (0.101, 3.6862), (0.155, 3.6502), (0.211, 3.6130),
    (0.271, 3.5748), (0.333, 3.5355), (0.399, 3.4950), (0.468, 3.4535), (0.540, 3.4108),
    (0.615, 3.3670), (0.695, 3.3222), (0.778, 3.2764), (0.865, 3.2299), (0.957, 3.1824),
    (1.053, 3.1338), (1.154, 3.0849), (1.259, 3.0350), (1.370, 2.9846), (1.487, 2.9336),
    (1.609, 2.8418), (1.737, 2.7490), (1.871, 2.6553), (2.013, 2.5607), (2.160, 2.4652),
    (2.316, 2.3688), (2.479, 2.2718), (2.649, 2.1740), (2.829, 2.0755), (3.017, 1.9762),
    (3.214, 1.8764), (3.421, 1.7760), (3.638, 1.6749), (3.866, 1.5734), (4.105, 1.4713),
    (4.356, 1.3686), (4.619, 1.2657), (4.895, 1.1623), (5.184, 1.0580), (5.488, 0.9539),
    (5.807, 0.8492), (6.141, 0.7440), (6.492, -2.0875), (6.859, -2.6260), (7.246, -2.8814),
    (7.650, -3.0578), (8.075, -3.1979), (8.521, -3.3147), (8.989, -3.4185),
    (9.479, -3.5126), (9.994, -3.6000), (10.530, -3.6824), (11.100, -3.7607),
    (11.690, -3.8357), (12.320, -3.9080), (12.970, -3.9788), (13.660, -4.0481),
    (14.380, -4.1157), (15.130, -4.1829), (15.930, -4.2491),
)
P19_LOG_MFP228 = (
    (0.000, 3.3731), (0.049, 3.3312), (0.101, 3.2889), (0.155, 3.2460), (0.211, 3.2025),
    (0.271, 3.1587), (0.333, 3.1140), (0.399, 3.0682), (0.468, 3.0220), (0.540, 2.9747),
    (0.615, 2.9265), (0.695, 2.8772), (0.778, 2.8268), (0.865, 2.7752), (0.957, 2.7222),
    (1.053, 2.6677), (1.154, 2.6113), (1.259, 2.5524), (1.370, 2.4903), (1.487, 2.4229),
    (1.609, 2.3004), (1.737, 2.1735), (1.871, 2.0418), (2.013, 1.9035), (2.160, 1.7566),
    (2.316, 1.5962), (2.479, 1.4115), (2.649, 1.1755), (2.829, 0.8302), (3.017, 0.2289),
    (3.214, -0.2823), (3.421, -0.5214), (3.638, -0.6845), (3.866, -0.8114),
    (4.105, -0.9172), (4.356, -1.0098), (4.619, -1.0933), (4.895, -1.1699),
    (5.184, -1.2418), (5.488, -1.3109), (5.807, -1.3777), (6.141, -1.4428),
    (6.492, -1.5374), (6.859, -1.6537), (7.246, -1.7562), (7.650, -1.8496),
    (8.075, -1.9363), (8.521, -2.0177), (8.989, -2.0955), (9.479, -2.1704),
    (9.994, -2.2430), (10.530, -2.3138), (11.100, -2.3831), (11.690, -2.4510),
    (12.320, -2.5178), (12.970, -2.5840), (13.660, -2.6496), (14.380, -2.7144),
    (15.130, -2.7791), (15.930, -2.8432),
)
P19_LOG_MFP912_HM12 = (
    (0.000, 3.6636), (0.049, 3.6296), (0.101, 3.5946), (0.155, 3.5586), (0.211, 3.5214),
    (0.271, 3.4831), (0.333, 3.4439), (0.399, 3.4034), (0.468, 3.3619), (0.540, 3.3191),
    (0.615, 3.2755), (0.695, 3.2307), (0.778, 3.1850), (0.865, 3.1383), (0.957, 3.0906),
    (1.053, 3.0422), (1.154, 2.9932), (1.259, 2.9434), (1.370, 2.8930), (1.487, 2.8420),
    (1.609, 2.7559), (1.737, 2.6687), (1.871, 2.5806), (2.013, 2.4915), (2.160, 2.4015),
    (2.316, 2.3107), (2.479, 2.2188), (2.649, 2.1264), (2.829, 2.0330), (3.017, 1.9385),
    (3.214, 1.8435), (3.421, 1.7476), (3.638, 1.6511), (3.866, 1.5537), (4.105, 1.4556),
    (4.356, 1.3568), (4.619, 1.2574), (4.895, 1.1571), (5.184, 1.0565), (5.488, 0.9548),
    (5.807, 0.7521), (6.141, 0.5368), (6.492, 0.3111), (6.859, 0.0774), (7.246, -0.1628),
    (7.650, -0.4075), (8.075, -0.6556), (8.521, -0.9062), (8.989, -1.1587),
    (9.479, -1.4124), (9.994, -1.6672), (10.530, -1.9226), (11.100, -2.1785),
    (11.690, -2.4349), (12.320, -2.6915), (12.970, -2.9485), (13.660, -3.2054),
    (14.380, -3.4627), (15.130, -3.7208), (15.930, -3.9792),
)

# P19 Eqs. 12, 14 and 16: star formation rate density (M_sun/yr/Mpc^3), escape
# fraction, quasar emissivity at 912 A (erg/s/Hz per comoving Mpc^3).
def p19_sfrd(z):
    return 0.01 * (1.0 + z) ** 2.7 / (1.0 + ((1.0 + z) / 3.0) ** 5.35)


def p19_fesc(z):
    return min(6.9e-5 * (1.0 + z) ** 3.97, 0.18)


def p19_eps_quasars(z):
    return 10.0 ** 24.6 * (1.0 + z) ** 4.2 * math.exp(-0.3 * z) / (math.exp(1.5 * z) + 6.0)


P19_QUASAR_ALPHA = 1.7          # P19 Table 2 (fiducial), cut at 1 keV (App. B)

# Becker & Bolton 2013, MNRAS 436, 1023, arXiv:1307.2259, Table 3: log10
# Gamma_HI / 10^-12 s^-1 (gamma = 1.4) and the total error (+, -).
BB13_GAMMA = (
    (2.40, 0.015, 0.132, 0.146), (2.80, -0.066, 0.129, 0.131), (3.20, -0.103, 0.130, 0.121),
    (3.60, -0.097, 0.131, 0.118), (4.00, -0.072, 0.135, 0.117), (4.40, -0.019, 0.140, 0.122),
    (4.75, -0.029, 0.156, 0.147))
# Gaikwad et al. 2023, MNRAS 525, 4093, arXiv:2304.02038, Table 3: Gamma_HI in
# 10^-12 s^-1 and mean free path in h^-1 comoving Mpc (h = 0.678, Omega_m =
# 0.308), each with its total 1 sigma error (+, -).
GAIKWAD2023 = (
    (4.9, (0.501, 0.275, 0.232), (50.119, 33.058, 19.919)),
    (5.0, (0.557, 0.376, 0.218), (57.412, 38.088, 21.104)),
    (5.1, (0.508, 0.324, 0.192), (46.452, 31.173, 18.909)),
    (5.2, (0.502, 0.292, 0.193), (40.832, 22.264, 15.713)),
    (5.3, (0.404, 0.272, 0.147), (34.041, 18.440, 12.163)),
    (5.4, (0.372, 0.217, 0.126), (29.242, 15.427, 10.187)),
    (5.5, (0.344, 0.219, 0.130), (28.907, 10.904, 11.124)),
    (5.6, (0.319, 0.194, 0.120), (22.961, 11.712, 7.826)),
    (5.7, (0.224, 0.223, 0.112), (16.596, 9.707, 7.476)),
    (5.8, (0.178, 0.194, 0.078), (13.183, 9.205, 5.769)),
    (5.9, (0.151, 0.151, 0.079), (10.471, 9.027, 4.976)),
    (6.0, (0.145, 0.157, 0.087), (8.318, 7.531, 4.052)))
GAIKWAD2023_COSMOLOGY = dict(h=0.678, omega_m=0.308)
# Direct mean free paths at 912 A in h70^-1 proper Mpc, (Omega_m, Omega_L, H0)
# = (0.3, 0.7, 70): Worseck et al. 2014, MNRAS 445, 1745, arXiv:1402.4154,
# Table 3 (O'Meara et al. 2013, Fumagalli et al. 2013, Prochaska et al. 2009
# and their own), as (z, lambda, sigma); Becker et al. 2021, MNRAS 508, 1853,
# arXiv:2103.16610, Sect. 4, as (z, lambda, +, -).
WORSECK2014_MFP = (
    (2.44, 235.8, 40.3), (3.00, 110.0, 34.0), (3.73, 52.8, 5.7), (3.78, 45.0, 4.2),
    (3.83, 44.3, 4.8), (3.88, 46.5, 4.8), (3.96, 38.9, 3.7), (4.07, 33.0, 3.5),
    (4.22, 28.1, 2.9), (4.56, 22.2, 2.3), (4.86, 15.1, 1.8), (5.16, 10.3, 1.6))
BECKER2021_MFP = ((5.1, 9.09, 1.62, 1.28), (6.0, 0.75, 0.65, 0.45))
REF_COSMOLOGY = dict(h=0.70, omega_m=0.30)


def _interp(x, rows):
    r = np.asarray(rows, dtype=float)
    return float(np.interp(x, r[:, 0], r[:, 1]))


def _pull(model, value, plus, minus):
    return (model - value) / (plus if model > value else minus)


def _h_ratio(bg, z, ref):
    """H_ref(z) / H_ours(z) for a flat reference cosmology: a distance measured
    as a redshift interval scales by this factor."""
    h_ref = 100.0 * ref["h"] * math.sqrt(ref["omega_m"] * (1.0 + z) ** 3 + 1.0 - ref["omega_m"])
    return h_ref / bg.H_km_s_Mpc(1.0 / (1.0 + z))


# ---------------------------------------------------------------------------
# same model
# ---------------------------------------------------------------------------
def p19_galaxy_alpha(n_h0):
    """The galaxy spectral index P19's curves imply: N_gal h / eps_912 =
    (1 - 4^-alpha) / alpha, with N_gal the Fig. 4 photon rate times n_H less
    the quasars' photons (Eq. 16, alpha 1.7, cut at 1 keV)."""
    from scipy.optimize import brentq
    out = []
    for z in (4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0):
        n_all = 10.0 ** _interp(z, P19_LOG_NDOT_HI_PER_H) * n_h0 * _MPC_CM ** 3
        a = P19_QUASAR_ALPHA
        n_q = p19_eps_quasars(z) / (_H_ERG * a) * (1.0 - (1000.0 / E_HI) ** (-a))
        r = (n_all - n_q) * _H_ERG / 10.0 ** _interp(z, P19_LOG_EPS912_GALAXIES)
        out.append(dict(z=z, alpha=brentq(lambda x: (1.0 - 4.0 ** (-x)) / x - r, 0.1, 10.0),
                        quasar_share=n_q / n_all))
    return out


def p19_n_h0():
    """Comoving hydrogen density P19 used: their neutral-gas mean free path is
    1 / (n_H0 (1 + z)^3 sigma_912)."""
    s912 = cross_section("HI", E_HI)
    vals = [1.0 / (10.0 ** l * _MPC_CM * (1.0 + z) ** 3 * s912) for z, l in P19_LOG_MFP912_NEUTRAL]
    return float(np.median(vals)), float(np.std(vals) / np.median(vals))


def p19_inputs(alpha):
    zg, lg = P19_LOG_EPS912_GALAXIES[0], P19_LOG_EPS912_GALAXIES[-1]
    k_lo = zg[1] - math.log10(p19_sfrd(zg[0]) * p19_fesc(zg[0]))
    k_hi = lg[1] - math.log10(p19_sfrd(lg[0]) * p19_fesc(lg[0]))

    def eps_gal(z):
        if z < zg[0]:
            return 10.0 ** (k_lo + math.log10(p19_sfrd(z) * p19_fesc(z)))
        if z > lg[0]:
            return 10.0 ** (k_hi + math.log10(p19_sfrd(z) * p19_fesc(z)))
        return 10.0 ** _interp(z, P19_LOG_EPS912_GALAXIES)

    def emissivity(z):
        return [(eps_gal(z), alpha, E_HEII), (p19_eps_quasars(z), P19_QUASAR_ALPHA, 1000.0)]

    def q(rows, z):
        if z > rows[-1][0]:
            (z1, v1), (z2, v2) = rows[-2], rows[-1]
            return math.exp(math.log(v2) + (math.log(v2) - math.log(v1)) / (z2 - z1) * (z - z2))
        v = _interp(z, rows)
        return 1.0 if v > 0.9997 else v     # the curves sit at 1 to the digitization

    def filling(z):
        return q(P19_Q_HII, z), q(P19_Q_HEIII, z)
    return emissivity, filling, dict(log_K_low_z=k_lo, log_K_high_z=k_hi)


def _regime_stats(rows, key, lo, hi):
    sel = [r[key] for r in rows if lo <= r["z"] <= hi and r[key] is not None]
    return dict(min=min(sel), max=max(sel), n=len(sel)) if sel else None


def _crossing(rows, key, level):
    """Lowest z (scanning down from the top) where log rate rises through level."""
    prev = None
    for z, v in sorted(((r[0], r[key]) for r in rows), reverse=True):
        if prev is not None and prev[1] < level <= v:
            lz0, lz1 = math.log10(max(prev[1], 1e-300)), math.log10(v)
            return prev[0] + (z - prev[0]) * (math.log10(level) - lz0) / (lz1 - lz0)
        prev = (z, v)
    return None


def same_model(p, Y):
    n_h0, n_scatter = p19_n_h0()
    alphas = p19_galaxy_alpha(n_h0)
    alpha = round(sum(a["alpha"] for a in alphas) / len(alphas), 2)
    emissivity, filling, ks = p19_inputs(alpha)
    # omega_b scaled so that n_H0 is P19's (they do not state their cosmology)
    probe = UVBackground(lambda z: [], None, Background(p), helium_fraction=Y, z_max=1.0)
    bg = Background(p.variant(omega_b=p.omega_b * n_h0 / probe.n_H0))
    t0 = time.time()
    u = UVBackground(emissivity, filling, bg, helium_fraction=Y)
    seconds = time.time() - t0
    keys = ("Gamma_HI", "heat_HI", "Gamma_HeI", "heat_HeI", "Gamma_HeII", "heat_HeII")
    rows = []
    ours_rows, p19_rows = [], []
    for r in UVB_PUCHWEIN2019:
        z = r[0]
        if z > 15.0:
            continue
        o = u.rates(z)
        row = dict(z=z)
        for i, k in enumerate(keys):
            row[k] = dict(p19=r[i + 1], ours=o[k], ratio=o[k] / r[i + 1] if r[i + 1] > 0 else None)
        rows.append(row)
        ours_rows.append((z,) + tuple(o[k] for k in keys))
        p19_rows.append(tuple(r))
    regimes = {"z<=2.3 (helium ionized)": (0.0, 2.3), "3.0<=z<=5.5 (hydrogen ionized)": (3.0, 5.5),
               "8<=z<=15 (before overlap)": (8.0, 15.0)}
    flat = [dict(z=r["z"], **{k: r[k]["ratio"] for k in keys}) for r in rows]
    summary = {name: {k: _regime_stats(flat, k, lo, hi) for k in keys}
               for name, (lo, hi) in regimes.items()}
    cross = {}
    for k, idx, levels in (("Gamma_HI", 1, (1e-14, 1e-13)), ("Gamma_HeII", 5, (1e-16, 1e-15, 1e-14))):
        for lev in levels:
            cross[f"{k}={lev:g}"] = dict(p19=_crossing(p19_rows, idx, lev),
                                         ours=_crossing(ours_rows, idx, lev))
    mfp = []
    for (z, l912), (_, l228) in zip(P19_LOG_MFP912, P19_LOG_MFP228):
        if z > 5.5:
            continue
        m = u.mean_free_path(z)
        mfp.append(dict(z=z, p19_912=10.0 ** l912, ours_912=m["912"], ratio_912=m["912"] / 10.0 ** l912,
                        p19_228=10.0 ** l228, ours_228=m["228"], ratio_228=m["228"] / 10.0 ** l228))
    mfp_summary = {}
    for name, (lo, hi) in (("z<1.56", (0.0, 1.55)), ("1.56<=z<=2.3", (1.56, 2.3)),
                           ("3.0<=z<=5.5", (3.0, 5.5))):
        mfp_summary[name] = {k: _regime_stats(mfp, k, lo, hi) for k in ("ratio_912", "ratio_228")}
    return dict(
        inputs=dict(galaxy_alpha=alpha, galaxy_alpha_by_z=alphas, n_H0_cm3=n_h0,
                    n_H0_scatter=n_scatter, omega_b=bg.params.omega_b, **ks,
                    note=("Galaxy 912 A emissivity from P19 Fig. 3, scaled with their Eqs. 12 and 14 "
                          "outside 0.83 < z < 10; quasars P19 Eq. 16; Q_HII and Q_HeIII from P19 "
                          "Fig. 5; P19 Table 1 absorbers. The galaxy index is the mean of those "
                          "implied by P19's Fig. 4 photon rate.")),
        seconds=seconds, summary=u.summary(), rates=rows, rate_ratio_ranges=summary,
        crossings=cross, mean_free_path=mfp, mean_free_path_ratio_ranges=mfp_summary,
        absorbers_only=absorber_mfp(bg))


def absorber_mfp(bg):
    """912 A mean free path of the absorber distributions alone (fully ionized
    gas) against P19's Fig. 2 curves for their model and HM12."""
    s912 = cross_section("HI", E_HI)
    out = {}
    for name, curve in (("puchwein2019", P19_LOG_MFP912), ("haardt_madau2012", P19_LOG_MFP912_HM12)):
        ab = absorber_distribution(name)
        rows = []
        for z, l in curve:
            if z > 5.5:
                continue
            dtdz = sum(w * -math.expm1(-n * s912) for w, n in zip(ab.nf_nodes(z), ab.n))
            H = bg.H(1.0 / (1.0 + z))
            lam = 2.99792458e10 / (H * (1.0 + z) * dtdz) / _MPC_CM
            rows.append(dict(z=z, published=10.0 ** l, ours=lam, ratio=lam / 10.0 ** l))
        out[name] = dict(rows=rows, ranges={
            "z<1.56": _regime_stats(rows, "ratio", 0.0, 1.55),
            "1.56<=z<=5.5": _regime_stats(rows, "ratio", 1.56, 5.5)})
    return out


# ---------------------------------------------------------------------------
# data
# ---------------------------------------------------------------------------
def rate_data(u, bg):
    bb = []
    for z, lg, plus, minus in BB13_GAMMA:
        m = math.log10(u.rates(z)["Gamma_HI"] / 1e-12)
        bb.append(dict(z=z, log_gamma12=lg, plus=plus, minus=minus, model=m,
                       pull=_pull(m, lg, plus, minus)))
    ga, gl = [], []
    for z, (g, gp, gm), (l, lp, lm) in GAIKWAD2023:
        m = u.rates(z)["Gamma_HI"] / 1e-12
        ga.append(dict(z=z, gamma12=g, plus=gp, minus=gm, model=m, pull=_pull(m, g, gp, gm)))
        f = _h_ratio(bg, z, GAIKWAD2023_COSMOLOGY) / (GAIKWAD2023_COSMOLOGY["h"] * (1.0 + z))
        mm = u.mean_free_path(z)["912"]
        gl.append(dict(z=z, mfp_pmpc=l * f, plus=lp * f, minus=lm * f, model=mm,
                       pull=_pull(mm, l * f, lp * f, lm * f)))
    wl = []
    for z, l, s in WORSECK2014_MFP:
        f = _h_ratio(bg, z, REF_COSMOLOGY)          # h70 = 1 in their cosmology
        mm = u.mean_free_path(z)["912"]
        wl.append(dict(z=z, mfp_pmpc=l * f, sigma=s * f, model=mm, pull=(mm - l * f) / (s * f)))
    bl = []
    for z, l, lp, lm in BECKER2021_MFP:
        f = _h_ratio(bg, z, REF_COSMOLOGY)
        mm = u.mean_free_path(z)["912"]
        bl.append(dict(z=z, mfp_pmpc=l * f, plus=lp * f, minus=lm * f, model=mm,
                       pull=_pull(mm, l * f, lp * f, lm * f)))

    def pack(rows, source, logkey=None):
        out = dict(source=source, rows=rows, n=len(rows),
                   chi2=sum(r["pull"] ** 2 for r in rows))
        if logkey:
            out["mean_log10_ratio"] = sum(math.log10(r["model"] / r[logkey]) for r in rows) / len(rows)
        return out
    return dict(
        Gamma_HI={"BeckerBolton2013": dict(pack(bb, "Becker & Bolton 2013, Table 3"),
                                           mean_log10_ratio=sum(r["model"] - r["log_gamma12"] for r in bb) / len(bb)),
                  "Gaikwad2023": pack(ga, "Gaikwad et al. 2023, Table 3", "gamma12")},
        mean_free_path={"Worseck2014": pack(wl, "Worseck et al. 2014, Table 3 (direct)", "mfp_pmpc"),
                        "Becker2021": pack(bl, "Becker et al. 2021, Sect. 4", "mfp_pmpc"),
                        "Gaikwad2023": pack(gl, "Gaikwad et al. 2023, Table 3 (forest model)", "mfp_pmpc")},
        note=("Mean free paths measured as redshift intervals in another cosmology are scaled by "
              "H_ref(z) / H(z); Gaikwad et al.'s comoving h^-1 Mpc are also divided by h (1 + z)."))


def gas_record(u, bg, Y, rec, p):
    rows = u.uvb_table()
    ts = thermal_state(bg, redshifts=data_redshifts(), helium_fraction=Y, recombination=rec,
                       uvb=rows)
    gas = ts["mean"]
    s = gas.summary()
    td = temperature_data(ts["rows"])
    rei = u.reionization
    parcels = [dict(z=z, x_HII=gas.state(z)["x_HII"], Q_HII=rei.Q_HII(z),
                    x_HeIII=gas.state(z)["x_HeIII"], Q_HeIII=rei.Q_HeIII(z))
               for z in (3.0, 4.0, 5.0, 6.0, 7.0, 8.0)]
    tau = gas.optical_depth()
    return dict(
        summary={k: s[k] for k in ("z_HII_half", "z_HII_0p99", "z_HeIII_half", "z_HeIII_0p99",
                                   "T_peak_hydrogen", "T_peak_helium", "tau_to_z_start")},
        T0={str(z): gas.T(z) for z in (0.0, 2.0, 3.0, 4.0, 5.0, 6.0)},
        thermal_state=ts["rows"],
        slope=slope_check(gas, data_redshifts(), ts["rows"]),
        temperature_data={k: {kk: v[kk] for kk in ("source", "n", "chi2_T0", "chi2_gamma",
                                                   "mean_ratio_T0")} for k, v in td.items()},
        parcel_vs_filling=parcels,
        planck2018=dict(tau=tau, planck=p.tau_reio, sigma=p.sigma["tau_reio"],
                        pull=(tau - p.tau_reio) / p.sigma["tau_reio"]))


def model_record(src, Y, p, rec, label, **kw):
    t0 = time.time()
    u = from_sources(src, helium_fraction=Y, **kw)
    sec = time.time() - t0
    bg = src.bg
    table = []
    for z in Z_TABLE:
        r = u.rates(z)
        m = u.mean_free_path(z)
        table.append(dict(z=z, **r, mfp912_pmpc=m["912"], mfp228_pmpc=m["228"],
                          Q_HII=u.reionization.Q_HII(z), Q_HeIII=u.reionization.Q_HeIII(z)))
    return u, dict(label=label, seconds=sec, summary=u.summary(), table=table,
                   data=rate_data(u, bg), gas=gas_record(u, bg, Y, rec, p))


def headline(u):
    r24, r5 = u.rates(2.4), u.rates(5.0)
    m24, m5 = u.mean_free_path(2.4), u.mean_free_path(5.0)
    return dict(Gamma_HI_2p4=r24["Gamma_HI"], Gamma_HI_5=r5["Gamma_HI"],
                Gamma_HeII_2p4=r24["Gamma_HeII"], heat_HeII_2p4=r24["heat_HeII"],
                mfp912_2p4=m24["912"], mfp912_5=m5["912"], mfp228_2p4=m24["228"])


def sensitivity(src, Y, rec, base_u):
    base = headline(base_u)
    out = {}
    cases = (("galaxy alpha 1", dict(galaxy_alpha=1.0)),
             ("galaxy alpha 3", dict(galaxy_alpha=3.0)),
             ("no recombination emission", dict(recombination_emission=False)),
             ("absorbers x 0.75", dict(absorber_scale=0.75)),
             ("absorbers x 1.25", dict(absorber_scale=1.25)),
             ("HM12 absorbers", dict(absorbers="haardt_madau2012")),
             ("no helium in absorbers", dict(absorber_helium=False)))
    for name, kw in cases:
        u = from_sources(src, helium_fraction=Y, reionization=base_u.reionization, **kw)
        h = headline(u)
        gas = IntergalacticGas(src.bg, helium_fraction=Y, recombination=rec, uvb=u.uvb_table())
        out[name] = dict(settings=kw, **{k: v / base[k] - 1.0 for k, v in h.items()},
                         T0_z2=gas.T(2.0), T0_z3=gas.T(3.0), T0_z5=gas.T(5.0))
    return dict(relative_to_fiducial=out, fiducial=base)


# ---------------------------------------------------------------------------
# numerics
# ---------------------------------------------------------------------------
def transparent(bg, Y):
    """No absorbers, everything ionized, constant comoving emissivity: Gamma_HI
    against a direct double quadrature of the same transfer equation."""
    eps0, alpha, z_max, e_cut = 1e24, 1.5, 6.0, 1000.0
    u = UVBackground(lambda z: [(eps0, alpha, e_cut)], None, bg, helium_fraction=Y,
                     absorber_scale=0.0, z_max=z_max, e_max_ev=e_cut)
    x_top = u.K * u.dx
    lnE = np.linspace(0.0, math.log(e_cut / E_HI), 6001)
    E = E_HI * np.exp(lnE)
    sig = np.array([cross_section("HI", e) for e in E])
    out = []
    for z in (0.0, 1.0, 3.0, 5.0):
        x = math.log1p(z)
        xs = np.linspace(x, x_top, 4001)
        H = np.array([bg.H(math.exp(-xx)) for xx in xs])
        # I(nu, x) = int c eps(nu e^(x'-x)) / (4 pi H(x')) dx', per Mpc^3 -> cm^3
        shift = np.exp(np.subtract.outer(xs, x))[:, None] * (E / E_HI)[None, :]
        integrand = np.where(shift < e_cut / E_HI, shift ** (-alpha), 0.0) / H[:, None]
        I = 2.99792458e10 * eps0 / (4.0 * math.pi * _MPC_CM ** 3) * np.trapezoid(integrand, xs, axis=0)
        J = I * (1.0 + z) ** 3
        g = 4.0 * math.pi / _H_ERG * float(np.trapezoid(J * sig, lnE))
        g_ours = u.rates(z)["Gamma_HI"]
        out.append(dict(z=z, quadrature=g, ours=g_ours, relative=g_ours / g - 1.0))
    return dict(rows=out, worst=max(abs(r["relative"]) for r in out),
                setup=dict(eps_912=eps0, alpha=alpha, z_max=z_max, e_cut=e_cut))


def numerics(src, Y, base_u):
    base = headline(base_u)
    out = dict(transparent=transparent(src.bg, Y))
    for name, kw in (("resolution 70", dict(resolution=70)),
                     ("resolution 280", dict(resolution=280)),
                     ("absorber nodes 12 per decade", dict(per_decade=12)),
                     ("tolerance 1e-9", dict(tol=1e-9, max_iter=60))):
        t0 = time.time()
        u = from_sources(src, helium_fraction=Y, reionization=base_u.reionization, **kw)
        out[name] = dict(seconds=time.time() - t0, max_iterations=max(u.iterations),
                         **{k: v / base[k] - 1.0 for k, v in headline(u).items()})
    out["iterations"] = dict(mean=sum(base_u.iterations) / len(base_u.iterations),
                             max=max(base_u.iterations))
    return out


# ---------------------------------------------------------------------------
def joint_sources(base):
    f = read(Path(__file__).resolve().parents[1] / "runs" / "ionizing_sources_check.json")
    fit = f["fit_evolving_joint"]["fit"]
    return base.replace(escape_fraction=fit["f6"], escape_slope=fit["kappa"]), fit


def check():
    import camb
    import scipy
    p = get_parameters(PARAMETER_SET)
    bg = Background(p)
    Y = bbn_helium(p)
    rec = Recombination(bg, helium_fraction=Y)
    res = dict(solver=SOLVER_VERSION, parameter_set=p.name, helium_mass_fraction=Y,
               helium_source=f"CAMB {camb.__version__} bbn table {BBN_TABLE}",
               environment=dict(python=platform.python_version(), platform=platform.platform(),
                                camb=camb.__version__, numpy=np.__version__,
                                scipy=scipy.__version__))
    res["same_model"] = same_model(p, Y)
    base = IonizingSources(bg, **FIDUCIAL)
    u, res["fiducial"] = model_record(base, Y, p, rec, "fiducial")
    res["fiducial"]["source"] = FIDUCIAL_SOURCE
    joint, fit = joint_sources(base)
    _, res["fit_evolving_joint"] = model_record(joint, Y, p, rec, "joint f_esc(z) fit")
    res["fit_evolving_joint"]["fit"] = dict(f6=fit["f6"], kappa=fit["kappa"],
                                           fitted_to=fit["fitted_to"])
    res["sensitivity"] = sensitivity(base, Y, rec, u)
    res["numerics"] = numerics(base, Y, u)
    return res


def replay(out, rtol=1e-6):
    """Recompute the same-model run and the fiducial model and compare."""
    rec_json = read(Path(out) / "uv_background_check.json")

    def close(a, b, where):
        if a is None or b is None:
            if a is not b:
                raise ValueError(f"UV background mismatch at {where} ({a} vs {b})")
            return
        if not math.isclose(a, b, rel_tol=rtol, abs_tol=1e-300):
            raise ValueError(f"UV background mismatch at {where} ({a} vs {b})")
    p = get_parameters(rec_json["parameter_set"])
    Y = rec_json["helium_mass_fraction"]
    sm = same_model(p, Y)
    for new, old in zip(sm["rates"], rec_json["same_model"]["rates"]):
        for k, v in old.items():
            if k != "z":
                close(new[k]["ours"], v["ours"], f"same_model/z={old['z']}/{k}")
    g = sm["rate_ratio_ranges"]["3.0<=z<=5.5 (hydrogen ionized)"]["Gamma_HI"]
    if g["min"] < 0.9 or g["max"] > 1.1:
        raise ValueError("same-model run departs from Puchwein et al.'s Gamma_HI by over 10%")
    bg = Background(p)
    base = IonizingSources(bg, **FIDUCIAL)
    u = from_sources(base, helium_fraction=Y)
    for row in rec_json["fiducial"]["table"]:
        r, m = u.rates(row["z"]), u.mean_free_path(row["z"])
        for k, v in r.items():
            close(v, row[k], f"fiducial/z={row['z']}/{k}")
        close(m["912"], row["mfp912_pmpc"], f"fiducial/z={row['z']}/mfp912")
    rec = Recombination(bg, helium_fraction=Y)
    joint, _ = joint_sources(base)
    for label, uv in (("fiducial", u), ("fit_evolving_joint", from_sources(joint, helium_fraction=Y))):
        gas = rec_json[label]["gas"]
        ts = thermal_state(bg, redshifts=data_redshifts(), helium_fraction=Y,
                           recombination=rec, uvb=uv.uvb_table())
        compare_slopes(ts["rows"], gas["thermal_state"], gas["slope"], close)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", type=Path, default=Path("runs"))
    args = ap.parse_args()
    t0 = time.time()
    res = check()
    write(args.out / "uv_background_check.json", res)
    sm = res["same_model"]
    print("same model, galaxy alpha", sm["inputs"]["galaxy_alpha"], "n_H0", f"{sm['inputs']['n_H0_cm3']:.4e}")
    for name, rng in sm["rate_ratio_ranges"].items():
        print("  ", name, {k: (round(v["min"], 3), round(v["max"], 3)) for k, v in rng.items() if v})
    print("   crossings", {k: (round(v["p19"], 2) if v["p19"] else None, round(v["ours"], 2) if v["ours"] else None)
                           for k, v in sm["crossings"].items()})
    print("   mfp", {k: {kk: (round(vv["min"], 3), round(vv["max"], 3)) for kk, vv in v.items() if vv}
                     for k, v in sm["mean_free_path_ratio_ranges"].items()})
    for k, v in sm["absorbers_only"].items():
        print("   absorbers only", k, {kk: (round(vv["min"], 3), round(vv["max"], 3)) for kk, vv in v["ranges"].items()})
    for label in ("fiducial", "fit_evolving_joint"):
        r = res[label]
        d = r["data"]
        print(label, f"{r['seconds']:.1f} s",
              {k: (round(v["chi2"], 1), v["n"], round(v["mean_log10_ratio"], 3)) for k, v in d["Gamma_HI"].items()},
              {k: (round(v["chi2"], 1), v["n"], round(v["mean_log10_ratio"], 3)) for k, v in d["mean_free_path"].items()})
        g = r["gas"]
        print("   T0", {k: round(v) for k, v in g["T0"].items()}, "tau", round(g["planck2018"]["tau"], 4),
              {k: (round(v["chi2_T0"], 1), round(v["mean_ratio_T0"], 3)) for k, v in g["temperature_data"].items()})
    for k, v in res["sensitivity"]["relative_to_fiducial"].items():
        print("  ", k, {kk: round(vv, 3) for kk, vv in v.items() if kk != "settings"})
    n = res["numerics"]
    print("transparent worst", n["transparent"]["worst"])
    for k, v in n.items():
        if k.startswith(("resolution", "absorber", "tolerance")):
            print("  ", k, {kk: (round(vv, 5) if isinstance(vv, float) else vv) for kk, vv in v.items()})
    print(f"{time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
