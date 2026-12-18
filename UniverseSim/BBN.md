# Primordial nucleosynthesis: helium, deuterium and lithium

[See it drawn](runs/EarlyUniverse.html) · [Plain-language guide](../GUIDE.md#what-the-early-universe-results-mean) · [Data files](runs/early_universe/README.md)

Until 17 December 2026 the engine read the primordial helium mass fraction from a table computed by another code. [immortalis/bbn.py](immortalis/bbn.py) now computes it, together with deuterium, helium-3 and lithium-7, from the baryon density and the neutron lifetime. Like the background and recombination solvers it uses only the Python standard library. The comparisons below are recorded in [runs/bbn_check.json](runs/bbn_check.json).

## What is computed

The solver follows the first three hours, from a plasma temperature of 10 MeV (0.007 s) to 1 keV (15 days):

- **Expansion.** Photons, electron–positron pairs with exact Fermi–Dirac thermodynamics, three neutrino species and the baryons. Electron–positron annihilation heats the plasma and, slightly, the neutrinos, which had nearly decoupled (incomplete decoupling). The heating uses the fit of PArthENoPE ([Pisanti et al. 2008](https://arxiv.org/abs/0705.0290), App. A), applied as in PRIMAT ([Pitrou et al. 2018](https://arxiv.org/abs/1801.08023), Sect. 2). The result is N_eff = 3.0336. An extra radiation density ΔN_eff can be added.
- **Neutron–proton conversion.** The weak rates are integrated over the electron and neutrino distributions and normalized to the measured neutron lifetime (878.4 s, PDG 2024). They include the Coulomb correction with the relativistic Fermi function, the radiative corrections of Sirlin and of [Czarnecki, Marciano and Sirlin (2004)](https://arxiv.org/abs/hep-ph/0406324), and the finite nucleon mass with weak magnetism, all following PRIMAT Sect. 3 and App. B. The axial coupling is g_A = 1.2754 (PDG 2024).
- **Nuclear network.** Neutrons, protons, d, t, ³He, ⁴He, ⁷Li and ⁷Be with the twelve key reactions and ⁷Be(n,α)⁴He. Reverse rates follow from detailed balance with [AME2020](https://doi.org/10.1088/1674-1137/abddaf) masses. The three reactions that burn deuterium, d(p,γ)³He, d(d,n)³He and d(d,p)t, use the S-factors of [Pisanti et al. 2021](https://arxiv.org/abs/2011.11537), which include the LUNA d(p,γ)³He data, integrated over the thermal distribution here. ³He(α,γ)⁷Be uses [Cyburt and Davids (2008)](https://arxiv.org/abs/0809.3240). The rest use the fits of [Serpico et al. (2004)](https://arxiv.org/abs/astro-ph/0408076), held inside the temperature range they were fitted on.
- **Integration.** An implicit Rosenbrock method in ln T with an analytic Jacobian: 7,850 steps and about 2 s in CPython 3.13 at the default tolerance.

At the Planck 2018 baryon density, ω_b = 0.02242:

| Quantity | Value | Uncertainty from the inputs |
|---|---:|---:|
| Helium, Y_p = 4 n(⁴He)/n_b | 0.24685 | ± 0.00012 |
| Helium mass fraction with atomic masses (CMB codes' Y_He) | 0.24552 | ± 0.00012 |
| D/H | 2.497 × 10⁻⁵ | ± 0.046 × 10⁻⁵ |
| ³He/H | 1.034 × 10⁻⁵ | ± 0.015 × 10⁻⁵ |
| ⁷Li/H | 5.31 × 10⁻¹⁰ | ± 0.14 × 10⁻¹⁰ (incomplete, see Limits) |
| Baryon-to-photon ratio η₁₀ | 6.1374 | |

The uncertainty column combines the neutron lifetime (± 0.5 s), Planck's ± 0.00014 in ω_b, and the four rates that set D/H. Those four rate uncertainties come from Pisanti et al. 2021, Table 1, divided by their sensitivities. Helium is limited by the neutron lifetime (± 0.00010), and deuterium by the d(p,γ)³He rate.

The record also has the history. At 1 MeV (0.74 s) the neutron fraction is 0.258. It falls to 0.143 by 0.1 MeV (119 s), mostly through neutron decay. Deuterium then builds up, and almost all neutrons go into helium between 0.075 and 0.065 MeV (230–310 s). By 0.05 MeV (530 s) Y_p is within 0.03% of its final value. The neutrino temperature ends at 0.7158 of the photon temperature, slightly above (4/11)^{1/3} = 0.7138 because the neutrinos took a little of the annihilation heat.

## Against measurements

| Quantity | This solver | Measured | Difference |
|---|---:|---:|---:|
| Y_p | 0.24685 ± 0.00012 | 0.2453 ± 0.0034 ([Aver et al. 2021](https://arxiv.org/abs/2010.04180)) | +0.46 σ |
| D/H | (2.497 ± 0.046) × 10⁻⁵ | (2.527 ± 0.030) × 10⁻⁵ ([Cooke et al. 2018](https://arxiv.org/abs/1710.11129)) | −0.55 σ |
| ³He/H | 1.034 × 10⁻⁵ | < (1.1 ± 0.2) × 10⁻⁵ (Bania et al. 2002) | below the bound |
| ⁷Li/H | 5.31 × 10⁻¹⁰ | 1.58 (+0.35 −0.28) × 10⁻¹⁰ (Sbordone et al. 2010) | 3.4 times too high |

The σ combine the measured error with the solver's uncertainty column. The ³He and ⁷Li observations are quoted from PRIMAT Table 8.

Turned around, the measured deuterium gives the baryon density through BBN alone: ω_b = 0.02226 ± 0.00026, against 0.02242 ± 0.00014 from the CMB (−0.55 σ). The two numbers come from independent observations of the universe at about three minutes and at 380,000 years. Their agreement tests the solver's whole chain from the neutron lifetime to the network.

Lithium fails. The prediction is 3.4 times the abundance measured in old halo stars, the long-standing cosmological lithium problem. PRIMAT 2018 (5.7 × 10⁻¹⁰) and PRyMordial (5.3 × 10⁻¹⁰) predict about the same. Standard BBN with known nuclear physics does not explain it, and this solver does not either. The failure is kept in the record and in the tests.

## Against other codes

**Weak rates and expansion, against PRIMAT** with PRIMAT's inputs (ω_b = 0.02225, τ_n = 879.5 s, g_A = 1.2723):

| Quantity | This solver | PRIMAT |
|---|---:|---:|
| λ₀, Born | 1.636099 | 1.63609 |
| λ₀ with radiative corrections | 1.758386 | 1.75838 |
| λ₀, all corrections | 1.754755 | 1.75474 |
| aT after annihilation | 1.399131 | 1.39911 |
| aT_ν after annihilation | 1.001436 | 1.00144 |
| N_eff | 3.03359 | 3.0338 |

Each correction moves Y_p by the same amount as in PRIMAT's Table 5, to 1 × 10⁻⁵:

| Corrections | Shift of Y_p from Born, this solver | PRIMAT | Y_p, this solver | PRIMAT |
|---|---:|---:|---:|---:|
| Born | 0 | 0 | 0.24252 | 0.24262 |
| + incomplete decoupling | +0.00012 | +0.00012 | 0.24264 | 0.24274 |
| + finite mass | +0.00111 | +0.00112 | 0.24363 | 0.24374 |
| + finite mass and weak magnetism | +0.00128 | +0.00128 | 0.24380 | 0.24390 |
| radiative | +0.00315 | +0.00315 | 0.24567 | 0.24577 |
| radiative + decoupling | +0.00326 | +0.00326 | 0.24578 | 0.24588 |
| radiative + finite mass + weak magnetism | +0.00443 | +0.00443 | 0.24695 | 0.24705 |
| all | +0.00449 | +0.00448 | 0.24700 | 0.24710 |

The constant 1.0 × 10⁻⁴ offset in Y_p comes from the nuclear rates, not from the weak rates. Run with PRIMAT's own tabulated nuclear rates, the solver gives Y_p = 0.24711 against PRIMAT's 0.24710. Putting this solver's d(d,n)³He and d(d,p)t rates back, one at a time, lowers it by 0.4 × 10⁻⁴ and 0.7 × 10⁻⁴.

**The network with PRIMAT's rates.** The same comparison tests the network solver apart from the choice of rates. PRIMAT's rate tables are not stored here; they are read at run time from the PRyMordial repository (GPL-3) and checked by SHA-256.

| | Y_p | D/H (10⁻⁵) | ³He/H (10⁻⁵) | ⁷Li/H (10⁻¹⁰) |
|---|---:|---:|---:|---:|
| This solver, PRIMAT rates, ω_b = 0.02225 | 0.24711 | 2.467 | 1.043 | 5.46 |
| PRIMAT 2018, Table 5 | 0.24710 | 2.456 | 1.074 | 5.68 |
| This solver, PRIMAT rates, ω_b = 0.02230, τ_n = 878.4 s | 0.24691 | 2.457 | 1.042 | 5.43 |
| PRyMordial, same rates and inputs ([Burns et al. 2024](https://arxiv.org/abs/2307.07061), Fig. 3) | 0.24689 ± 0.00011 | 2.459 ± 0.026 | 1.042 ± 0.013 | 5.28 ± 0.54 |

Against PRyMordial every abundance agrees within its Monte Carlo error. Against PRIMAT, ³He is 2.9% and ⁷Li 3.8% lower, and PRyMordial shows the same gap. PRIMAT follows 424 reactions. Adding the fourteen next reactions among the same nuclides changes ³He by −0.02% and ⁷Li by −0.9% here, so the gap is not explained by network size. Its cause was not found. D/H is 0.4% higher than PRIMAT's.

**Default rates against published tables** at ω_b = 0.02242, each at that code's neutron lifetime:

| Code and rates | τ_n (s) | Y_p | This solver − code | D/H (10⁻⁵) | This solver / code − 1 |
|---|---:|---:|---:|---:|---:|
| PArthENoPE 3.0, same deuterium rates (fit in Pisanti et al. 2021, App. B) | 879.4 | 0.24698 | +0.7 × 10⁻⁴ | 2.510 | −0.50% |
| PRyMordial 2023 table, NACRE II rates | 878.4 | 0.24685 | +0.04 × 10⁻⁴ | 2.506 | −0.36% |
| PRIMAT 2024 table, shipped with CAMB 2.0.5 | 878.4 | 0.24701 | −1.6 × 10⁻⁴ | 2.437 | +2.4% |
| CLASS `sBBN_2025.dat` (PArthENoPE 3.0), mass fraction | 878.4 | 0.24532 | +2.0 × 10⁻⁴ | | |
| PArthENoPE 2017 table used by Planck 2018, shipped with CAMB | 880.2 | 0.24674 | +4.7 × 10⁻⁴ | 2.576 | −3.0% |

The current codes do not agree with each other more closely than this solver agrees with them. PRIMAT 2024 and PRyMordial, at the same lifetime, differ by 1.6 × 10⁻⁴ in Y_p and 2.8% in D/H. The D/H spread comes mainly from the d+d rates, which PRIMAT and PArthENoPE fit differently (Pisanti et al. 2021, Sect. 4). With the same deuterium rates as PArthENoPE 3.0, this solver gives 0.5% less deuterium. That is inside PArthENoPE's quoted rate uncertainty of ± 0.06 × 10⁻⁵ (2.4%), but its cause was not found. With ΔN_eff = ±1 the differences from the PArthENoPE 3.0 fit stay at +1.3 and +2.0 × 10⁻⁴ in Y_p and −0.5% in D/H. The CLASS table and the published fit both come from PArthENoPE 3.0, and this solver is run at each one's lifetime, yet the differences are +2.0 and +0.75 × 10⁻⁴. So the two PArthENoPE products differ from each other by about 1.2 × 10⁻⁴. Why was not traced. The CLASS value is a mass fraction converted with atomic masses, and that table assumes N_eff = 3.044 with QED plasma effects. The 2017 table predates the LUNA rate and the current treatment of the weak rates.

**Sensitivities.** Logarithmic derivatives at ω_b = 0.02242 and τ_n = 879.4 s, against the scaling relations of Pisanti et al. 2021:

| Parameter | d ln(D/H), this solver | Pisanti | d ln Y_p, this solver | Pisanti |
|---|---:|---:|---:|---:|
| p(n,γ)d rate | −0.198 | −0.20 | 0.0046 | 0.005 |
| d(p,γ)³He rate | −0.347 | −0.31 | 0.0002 | 0.0002 |
| d(d,n)³He rate | −0.547 | −0.51 | 0.0061 | 0.006 |
| d(d,p)t rate | −0.452 | −0.42 | 0.0051 | 0.005 |
| ω_b | −1.637 | −1.61 | 0.039 | 0.04 |
| τ_n | 0.419 | 0.43 | 0.732 | 0.72 |
| N_eff | 0.409 | 0.41 | 0.165 | 0.16 |

## Recombination with the computed helium

[Recombination](RECOMBINATION.md) used Y_He = 0.24541 from the PArthENoPE 2017 table, as Planck did. With the computed 0.24552, z\* moves by +0.004 and 100 θ\* by −2.8 × 10⁻⁶ (0.01 σ). All five Planck 2018 quantities stay within 0.03 σ. The engine now goes from the neutron lifetime and baryon density to the acoustic scale of the CMB without reading another code's table.

## Convergence

Against tolerances of 10⁻⁶ and 10⁻⁷ (19,840 and 48,798 steps), the default 10⁻⁵ run differs by at most 5 × 10⁻⁶ in every abundance.

## Limits

- QED corrections to the plasma are left out. PRIMAT finds that they leave Y_p unchanged and raise D/H by 0.12%. Finite-temperature radiative corrections and bremsstrahlung are left out too; together they change Y_p by less than 10⁻⁵ (PRIMAT Table 5).
- Most rates are the 2004 fits of Serpico et al. ⁷Be(n,α)⁴He is Wagoner's 1969 estimate. The n_TOF measurement ([Barbagallo et al. 2016](https://arxiv.org/abs/1606.09420)) puts it about ten times lower, which would raise ⁷Li by 1.2%.
- The uncertainties include only the neutron lifetime, ω_b and the four rates that set D/H. Pisanti et al. 2021 vary the three deuterium-burning rates together in PArthENoPE and get ± 0.06 × 10⁻⁵ on D/H. That is larger than the ± 0.038 × 10⁻⁵ found here by adding their one-at-a-time values (their Table 1) in quadrature, so the rate part of the D/H uncertainty here is likely too small. The ⁷Li uncertainty leaves out ³He(α,γ)⁷Be (7%) and ⁷Be(n,p)⁷Li.
- ³He and ⁷Li fall 3–4% below PRIMAT's values even with PRIMAT's rates, for a reason not found.
- Standard BBN only: no neutrino chemical potential, no decaying or annihilating particles; extra radiation only as ΔN_eff.
- The validation ran on Linux; the Windows run is listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt), and with CLASS fetched as in [REPRODUCE.md](REPRODUCE.md) for its table:

    python -m validation.bbn_check --class-root ../scratch/class
    python -m unittest tests.test_bbn

The check takes about three and a half minutes and downloads 28 small files from GitHub, at a pinned commit and checked by SHA-256, for the PRIMAT-rate network and the PRyMordial table. `--offline` leaves those two out, and without `--class-root` the CLASS row is left out. `python -m validation.verify_release` recomputes the default solution and the PRIMAT-input run offline.
