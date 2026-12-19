# Recombination and the starting gas temperature

[See it drawn](runs/EarlyUniverse.html) · [Plain-language guide](../GUIDE.md#what-the-early-universe-results-mean) · [Data files](runs/early_universe/README.md)

Until 17 December 2026 the engine took two numbers about the early universe from outside: the redshift of last scattering, z\*, and the end of baryon drag, z_drag, came from Planck, and the gas temperature and electron fraction that start the volume runs at redshift 19 came from CAMB. [immortalis/recombination.py](immortalis/recombination.py) now computes them. It uses only the Python standard library, like the background solver, and takes the expansion rate from that solver.

## What is computed

The solver follows hydrogen, helium and the gas temperature from redshift 10,000 to today:

- Helium II, helium I and hydrogen in Saha equilibrium while it holds, as RECFAST does.
- After helium I leaves equilibrium (x_He = 0.99, at z = 2813), the effective three-level atom of RECFAST for hydrogen and helium I and the Compton equation for the gas temperature, integrated together with an implicit Rosenbrock method. Hydrogen is never switched to Saha, and the gas temperature is never switched to a tightly coupled shortcut.
- The Thomson optical depth without reionization, z\* where it reaches one, z_drag where the baryon drag depth reaches one, the sound horizons r\* and r_drag at those redshifts, the distance D_M(z\*) and the acoustic angle 100 θ\* = 100 r\*/D_M.

The model is RECFAST 1.5.2: [Seager, Sasselov and Scott (1999)](https://arxiv.org/abs/astro-ph/9909275) and [(2000)](https://arxiv.org/abs/astro-ph/9912182) for the three-level atom, [Wong, Moss and Scott (2008)](https://arxiv.org/abs/0711.1357) for the helium I escape probabilities and the hydrogen continuum opacity, and [Rubiño-Martín et al. (2010)](https://arxiv.org/abs/0910.4383) for the hydrogen fudge factor 1.125 with its two-Gaussian correction. The atomic data, fitted rate coefficients and fudge parameters were read from CAMB 2.0.5's `fortran/recfast.f90` on 17 December 2026; the code here was written from the equations and copies none of it. Two parameter sets are available: `planck`, the RECFAST 1.5.2 values behind the Planck 2018 tables, and `cosmorec`, CAMB 2.0.5's 2026 refit to CosmoRec, which also scales the helium rate between z = 1500 and 3000. "Hydrogen" includes deuterium at the measured D/H = 2.527 × 10⁻⁵ ([Cooke, Pettini and Steidel 2018](https://doi.org/10.3847/1538-4357/aaab53)), with [AME2020](https://doi.org/10.1088/1674-1137/abddaf) atomic masses. The Thomson cross section comes from the CODATA 2022 fine-structure constant and Bohr radius in the constants registry and matches CODATA's tabulated value to 2 × 10⁻⁹.

The helium mass fraction is an input, not a prediction. The comparisons use the value Planck 2018 used, from the PArthENoPE nucleosynthesis table with a neutron lifetime of 880.2 s (Y_He = 0.24541 at ω_b = 0.02242), read through CAMB's copy of that table. Since the same day, [BBN.md](BBN.md) computes the helium fraction too: 0.24552 at ω_b = 0.02242 with τ_n = 878.4 s. Passed in as `helium_fraction`, it moves z\* by +0.004 and 100 θ\* by −2.8 × 10⁻⁶ (0.01 σ), and all five Planck quantities below stay within 0.03 σ ([record](runs/bbn_check.json)). The default stays at the table value so that the stored records do not change.

## Against Planck 2018

Planck measured the acoustic angle directly from the peak spacing of the CMB spectra; z\*, r\* and the drag quantities are inferred from the same data within ΛCDM. The table compares the solver, run at the published mean parameters, with [Planck 2018 VI, Table 2](https://arxiv.org/abs/1807.06209). The reference values were checked against the arXiv source of the table.

| Quantity | This solver | Planck 2018, TT,TE,EE+lowE+lensing+BAO | Difference |
|---|---:|---:|---:|
| z\* | 1089.800 | 1089.80 ± 0.21 | +0.00 σ |
| r\* (Mpc) | 144.567 | 144.57 ± 0.22 | −0.01 σ |
| 100 θ\* | 1.041188 | 1.04119 ± 0.00029 | −0.01 σ |
| z_drag | 1060.003 | 1060.01 ± 0.29 | −0.02 σ |
| r_drag (Mpc) | 147.214 | 147.21 ± 0.23 | +0.02 σ |

The CMB-only column (TT,TE,EE+lowE+lensing) agrees as closely: z\* 1089.921 against 1089.92 ± 0.25, 100 θ\* 1.041122 against 1.04110 ± 0.00031 (+0.07 σ), z_drag 1059.935 against 1059.94 ± 0.30 and r_drag 147.093 against 147.09 ± 0.26. Planck's table gives posterior means, so exact agreement is not expected; CAMB at the same inputs lands within 0.002 of this solver on every row ([record](runs/recombination_check.json)).

This is a check of the whole chain from the background to the CMB acoustic scale against a measurement. It is not independent of Planck's own modelling: Planck's analysis used RECFAST with the same fudge parameters, so a shared error in the RECFAST fit would not show here. The comparison with HyRec below measures that.

## Against other codes

**The same model.** CAMB 2.0.5's Fortran RECFAST and CLASS's C reimplementation (RecfastCLASS, at the pinned CLASS commit) were run with the same parameters and helium fraction and no reionization.

| Comparison | z\* | z_drag | 100 θ\* | x_e, worst over 20 ≤ z ≤ 2900 | Gas temperature, worst |
|---|---:|---:|---:|---:|---:|
| CAMB, default path | +0.0012 | +0.0014 | +2.0 × 10⁻⁶ | 4.4 × 10⁻⁵ at z = 1550 | 3.5 × 10⁻⁶ |
| CLASS RecfastCLASS | +0.0019 | +0.0020 | −1 × 10⁻⁶ | 3.3 × 10⁻⁴ at z = 1533 | 1.0 × 10⁻⁵ at z = 20 |

The x_e columns are relative differences. Outside 1300 < z < 1700 the agreement with both codes is within 3.1 × 10⁻⁵ in x_e. Inside that range each code changes method and this solver does not: CLASS keeps hydrogen in Saha equilibrium until x_H = 0.995, and CAMB hands hydrogen from a loose-tolerance Rosenbrock stage to a Runge–Kutta stage at x_H = 0.976. CAMB's older path (`use_rosenbrock` off), which keeps hydrogen in Saha equilibrium until x_H = 0.99, differs from this solver by up to 5.6 × 10⁻⁴ in x_e between z = 1300 and 2000 and by 0.001 in z\*. CLASS prints 100 θ\* to six decimals, so its row is only good to 10⁻⁶.

**A different model.** CLASS with HyRec 2020 solves an effective multilevel atom with radiative transfer in the Lyman lines, which RECFAST's fudge factors are fitted to imitate.

| Range of z | x_e, this solver minus HyRec | Gas temperature |
|---|---:|---:|
| 1700–2900 (helium) | down to −0.32% at z = 1805 | < 1 × 10⁻⁶ |
| 1300–1700 | +0.03% | < 1 × 10⁻⁶ |
| 800–1300 (last scattering) | down to −0.11% at z = 1177 | < 1 × 10⁻⁶ |
| 200–800 | down to −0.26% at z = 200 | −0.02% |
| 20–200 | up to +0.58% at z = 20 | −0.08% at z = 59 |

The resulting z\* is 0.030 higher than HyRec's (0.14 σ of Planck's error), z_drag 0.017 higher and 100 θ\* 2 × 10⁻⁵ lower (0.07 σ). This is the size of the model error of the RECFAST fit, as opposed to the integration error. The `cosmorec` refit moves z\* by −0.023 and z_drag by −0.010, toward HyRec.

## The gas temperature at redshift 19

The volume runs start the gas with an entropy set by [runs/thermal_start.json](runs/thermal_start.json): 8.457057 K and x_e = 2.1010 × 10⁻⁴, taken from CAMB 2.0.5 with its default recombination model and Y_He = 0.24570. With the same helium fraction and the `cosmorec` parameters this solver gives 8.457072 K (+1.8 × 10⁻⁶) and x_e = 2.1010 × 10⁻⁴ (−1.7 × 10⁻⁵). The mean mass per particle agrees to 3 × 10⁻⁹. The starting entropy of the runs is therefore reproduced from first principles. The runs themselves are unchanged, and RESULTS.md still applies: the gas pressure in the volume is not validated, so this does not make the later gas temperature physical.

HyRec's freeze-out is 0.6% higher in x_e at z = 20 and 0.08% different in temperature near z = 60, which gives an idea of how well the starting temperature is known from atomic physics alone. Reionization, structure formation and heating are not modelled and dominate the gas temperature after z ≈ 15. The solver's values at z = 0 (x_e = 1.7 × 10⁻⁴, T = 0.02 K) describe a universe that never reionized and are not predictions.

## Sensitivity and convergence

- Changing Y_He by ±0.003 moves z\* by ±0.12, z_drag by ±0.10 and 100 θ\* by ∓7.8 × 10⁻⁵, about a quarter of Planck's error on θ\*. The helium fraction therefore matters at the level Planck measures. The value computed in [BBN.md](BBN.md) is uncertain by ± 0.00012, which moves 100 θ\* by only 3 × 10⁻⁶.
- At the default relative tolerance of 10⁻⁷ the integrator takes about 26,000 steps (1.5 s in CPython). Against a 10⁻⁹ run, x_e changes by at most 6.8 × 10⁻⁶, the gas temperature by 1.4 × 10⁻⁶, z\* by 4.6 × 10⁻⁴ and 100 θ\* by 3 × 10⁻⁷ relative.

## Limits

- The [direct HYREC-2 calculation](HYREC.md) gives a difference of 0.02656 in z\* and up to 0.83% in electron fraction for the default fit. The largest difference occurs at z = 20, where the reference through CLASS gives 0.58%. Direct CosmoRec remains open.
- The default helium mass fraction is still the nucleosynthesis table's. The engine's own value ([BBN.md](BBN.md)) has to be passed in.
- No reionization, energy injection, heating by structure or Lyman-alpha coupling. x_e and the gas temperature below z ≈ 15 are those of a universe that never formed stars.
- Only the default parameter sets were tested. The CLASS comparison ran on Linux; the Windows runs of the other checks are listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt), and with CLASS built as in [REPRODUCE.md](REPRODUCE.md):

    python -m validation.recombination_check --class-root ../scratch/class
    python -m unittest tests.test_recombination

Without `--class-root` the CLASS rows are left out of the new record. `python -m validation.verify_release` recomputes the standard-library parts of [the stored record](runs/recombination_check.json) and checks the Planck pulls, without CAMB.
