# UniverseSim changes

## 8.5.0-dev · 18 December 2026

- Added [reionization by measured galaxies and quasars](IONIZING_SOURCES.md): a standard-library solver that turns the Bouwens et al. 2021 galaxy luminosity function and the Kulkarni et al. 2019 quasar emissivity into ionized volume fractions of hydrogen and helium and the optical depth, with the reionization equations of Madau & Haardt. It reproduces Madau & Haardt 2015's quasar-only results (z = 5.69 against ≃ 5.7, τ = 0.0552 against ≃ 0.056). With Robertson et al. 2015's escape fraction it gives τ within 0.6 σ of Planck and fits the measured neutral fractions and the emissivity measured at z = 4.9–6. It is compared with three sets of measured ionizing emissivity, and escape fractions are fitted to them. Added `validation/ionizing_sources_check.py`, 19 tests and an offline replay in `verify_release`. Existing runs are unchanged.
- Added [the gas temperature after reionization](IGM.md): a standard-library solver for one parcel of intergalactic gas from z = 20 to today, with H II, He II, He III and the temperature out of ionization equilibrium, driven by the Puchwein et al. 2019 ultraviolet background, with the slope of the temperature–density relation from linear growth. Checked against the authors' own one-cell curves (T₀ within 1.9% below z = 6, ionized fractions within 0.007), five sets of measured Lyman-alpha forest temperatures (two agree; three are 20–44% cooler), measured neutral fractions, Planck's optical depth (+0.93 σ) and scipy's Radau integrator (8 × 10⁻⁶). Added `validation/igm_check.py`, 22 tests and an offline replay in `verify_release`. Existing runs are unchanged.

## 8.5.0-dev · 17 December 2026

- Added [reionization](REIONIZATION.md): a standard-library tanh ionization history after recombination (hydrogen with the first electron of helium, then helium's second electron at z = 3.5) and its Thomson optical depth, with z_re solved from τ. Checked against Planck 2018 (z_re within 0.03 σ; best-fit point 7.6795 against 7.68), CAMB 2.0.5 (z_re within 1.2 × 10⁻⁵), CLASS (τ within 1.2 × 10⁻⁶) and eight measured neutral fractions at z = 5.6–7.54, which the tanh at Planck's τ misses at z ≈ 7. Added Planck's z_re to the reference values (parameter hash unchanged), `validation/reionization_check.py`, 18 tests and an offline replay in `verify_release`. Existing runs are unchanged.
- Added [recombination](RECOMBINATION.md): a standard-library RECFAST 1.5.2 solver for hydrogen, helium and the gas temperature, with an implicit Rosenbrock integrator, the optical depth, z\*, z_drag, r\*, r_drag and θ\*. Checked against Planck 2018 (all pulls below 0.1 σ), CAMB 2.0.5 and CLASS with RecfastCLASS and HyRec. It reproduces the stored starting gas temperature at z = 19. Added Planck's 100 θ\* to the reference values, `validation/recombination_check.py`, 16 tests, and an offline replay in `verify_release`. Existing runs are unchanged.
- Added [primordial nucleosynthesis](BBN.md): a standard-library solver for the expansion, the neutron–proton weak rates (radiative, finite-mass and weak-magnetism corrections, incomplete neutrino decoupling) and a 13-reaction network, giving Y_p, D/H, ³He/H and ⁷Li/H. Checked against measured helium and deuterium (−0.55 to +0.46 σ), PRIMAT's correction ladder (1 × 10⁻⁵ in Y_p), PRIMAT's own rate tables, PRyMordial, PArthENoPE 3.0 and the CAMB and CLASS tables. The computed helium was run through recombination (Δ100 θ\* = −2.8 × 10⁻⁶). Lithium-7 is 3.4 times the measured value, as in other codes. Added `validation/bbn_check.py`, 23 tests and an offline replay in `verify_release`. The default helium fraction and existing runs are unchanged.

## 8.5.0-dev · 14 December 2026

This is a research snapshot. The [results](RESULTS.md) and [independent checks](CROSSCHECK.md) define its scope.

- Added distinct cold and baryon transfer calculations with CAMB and CLASS comparisons. Extended 2LPT checks to a pressureless matter-plus-Λ growth solution and an optional shared-coefficient sensitivity test.
- Added matched RAMSES experiments, a coupled smooth-wave pilot, three-seed comparisons through 128³ and a separate full-background refinement to 192³ for seed 42. Retained the failing 20–40 Mpc band.
- Measured [sampling and mesh effects](REFINEMENT.md) separately across the three matched seeds, replayed a fixed-particle projection and compared finite-volume cell averages with RAMSES.
- Added optional [doubled force resolution](FORCE_STUDY.md), a gas self-gravity correction, matching RAMSES readouts and [64 gas transport controls](TRANSPORT.md). The default integration is unchanged.
- Renamed source templates to `.html.in` and linked the built pages from [START_HERE.html](../START_HERE.html).
- Added adaptive step bisection, conservative flux retries, optional C++ kernels with NumPy comparisons, particle tracking and a cosmological energy diagnostic.
- Added experimental gas entropy updates, boosted impact and shear tests, plane collapse, a separate moving-layer reference and cold-pressure controls. Total energy remains the default. The cold-pressure comparison failed.
- Added a [25-epoch offline replay](runs/Immortalis.html), [numerical verification](REPRODUCE.md) and an optional metadata export for the independent WorldSim project.

The [8.4 changelog](history/8.4/CHANGELOG.md) contains earlier revisions.
