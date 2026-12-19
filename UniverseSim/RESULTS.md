# Numerical results · 8.5 development

## How far the comparisons reach

The main experiment has fixed initial bandwidth and phases at each refinement, separate cold and baryon transfers, and a periodic 160 Mpc box. Within each Fourier band the error is the Euclidean norm of the difference in complex coefficients divided by the norm of the second calculation. The homogeneous mode is excluded. Density uses gas and cold fields. The velocity diagnostic uses gas velocity and cloud-in-cell deposited cold momentum density. Each entry below is the worst fractional difference over the corresponding two fields, two epochs and seeds 42, 43 and 44.

| Comoving wavelength | Engines, 128³ density | Engines, 128³ velocity diagnostic | Local 64→128 density | RAMSES 64→128 density | Combined decision |
|---|---:|---:|---:|---:|---|
| 80–160 Mpc | 0.298% | 0.115% | 1.055% | 0.750% | Within limits |
| 40–80 Mpc | 0.585% | 0.302% | 2.344% | 2.196% | Within limits |
| 20–40 Mpc | 1.786% | 1.123% | 8.131% | 7.115% | Fails refinement |

[The seed comparison](runs/extended_128.json) uses a matched matter-plus-Λ background for both engines. It checks density at 3% and the velocity diagnostic at 5% for the paired 128³ runs and both refinement comparisons. At 20–40 Mpc the velocity changes also exceed 5% under refinement. [The original seed-42 checks](runs/volume_check.json) additionally test time steps and improvement over the previous spatial refinement. Limits are internal numerical criteria for this problem. They do not represent observational error bars.

[The follow-up experiment](REFINEMENT.md) uses an extra 64³ mesh run with 128³ particles for each seed. It separates the effects of changing particle count and mesh resolution and checks the effect of measuring the same particles on different grids. The original decisions above are unchanged.

[Force-grid and limiter controls](FORCE_STUDY.md) now cross two gravity grids with two gas reconstruction methods on all three seeds. At z = 2 in the shortest band the corrected finer force reduced cold density disagreement by 2.96–3.16 percentage points. Changing the limiter to MC reduced gas density disagreement by 4.53–5.12 points. Pressure disagreement increased under MC on seed 43. [Prescribed and unforced waves](TRANSPORT.md) and [angled shear waves](OBLIQUE.md) isolate pressure errors in transport. The original validation decisions stand.

## Higher resolution and time control

In the separate full-background seed-42 volume, the grid spacing fell from 1.25 to 0.8333 comoving Mpc. The finer 192³ run used 288 requested steps. The 128³ run had 192 requests, 3 bisections and 195 accepted substeps. It reached a maximum summed Courant number of 0.44655. A previous fixed-step matched attempt exceeded the 0.45 limit. Adaptive runs roll back a rejected step before bisecting.

| Wavelength | Gas density at z = 2, 128→192 | Cold density | Pressure perturbation |
|---|---:|---:|---:|
| 80–160 Mpc | 0.170% | 0.081% | 9.70% |
| 40–80 Mpc | 0.444% | 0.318% | 12.44% |
| 20–40 Mpc | 1.718% | 1.249% | 16.21% |

At 128³, switching from the adaptive schedule to 384 fixed steps changed final density by less than 0.0028% and pressure perturbations by less than 0.046% across those bands. Spatial pressure sensitivity is much larger. [The energy diagnostic](runs/energy.json) measures a normalized residual of the cosmological work relation. For the full background it decreased from 0.342% through 0.250% to 0.167% as the grid increased from 32³ to 64³ to 128³. The diagnostic uses a finite set of density samples and has its own quadrature error.

[Particle tracking](runs/tracks.json) matched 2,097,152 particles in the 128³ common-background test. At the endpoint the RMS position separation was about 0.0114 cells. Its ratio to the reference RMS displacement was 0.269%. The velocity-vector difference was 0.926% of the reference RMS speed. These statistics concern this matched calculation.

## Initial conditions

[The second-order growth comparison](runs/lpt_check.json) tests a matter-plus-Λ correction to the shared quadratic coefficient. In the pressureless pmwd case at scale factor 0.5, relative differences in the isolated second-order displacement and velocity were 3.42 × 10⁻¹¹ and 5.00 × 10⁻¹¹. The Einstein–de Sitter coefficient in that test differed by about 0.173% and 0.437%. Mixed-species production calculations retain a shared approximation. The optional flat-ratio calculation varies this coefficient only. [The sensitivity series](runs/sensitivity.json) separates displacement order, gas mapping, starting epoch, limiter, initial bandwidth and common transfers. [Sampling controls](runs/sampling.json) vary particle sampling and long modes.

## Recombination and the acoustic scale

[The recombination solver](RECOMBINATION.md) follows hydrogen, helium and the gas temperature from redshift 10,000 with the RECFAST 1.5.2 model, using the background expansion of this engine. At the Planck 2018 mean parameters it gives z\* = 1089.800, 100 θ\* = 1.041188, z_drag = 1060.003 and r_drag = 147.214 Mpc, within 0.02 σ of Planck's TT,TE,EE+lowE+lensing+BAO values and within 0.07 σ of the CMB-only values. CAMB and CLASS running the same model agree to 0.002 in z\* and z_drag. CLASS with HyRec, a different atomic model, puts z\* 0.030 lower and x_e up to 0.6% different at z = 20. [Direct HYREC-2](HYREC.md) gives a smaller z\* difference of 0.02656 but a larger low-redshift electron fraction difference of 0.83%. With CAMB's default parameters and helium fraction the solver reproduces the stored starting gas temperature at z = 19 to 1.8 × 10⁻⁶ and x_e to 1.7 × 10⁻⁵ ([record](runs/recombination_check.json)). Nothing here validates the gas temperature inside the volume runs.

## Primordial nucleosynthesis

[The nucleosynthesis solver](BBN.md) computes helium, deuterium, helium-3 and lithium-7 from the baryon density and the neutron lifetime. At ω_b = 0.02242 and τ_n = 878.4 s it gives Y_p = 0.24685 ± 0.00012 and D/H = (2.497 ± 0.046) × 10⁻⁵, which differ from the measured Y_p = 0.2453 ± 0.0034 (Aver et al. 2021) by +0.46 σ and from D/H = (2.527 ± 0.030) × 10⁻⁵ (Cooke et al. 2018) by −0.55 σ. The measured deuterium alone gives ω_b = 0.02226 ± 0.00026, 0.55 σ from Planck's CMB value. Lithium-7 comes out 3.4 times the abundance measured in old stars, the known lithium problem, which PRIMAT and PRyMordial share. With PRIMAT's inputs each correction to the weak rates shifts Y_p as in PRIMAT to 1 × 10⁻⁵, and with PRIMAT's nuclear rates the network gives Y_p = 0.24711 against 0.24710. Against PArthENoPE 3.0, PRIMAT 2024 and PRyMordial at the same lifetime, Y_p differs by +0.75, −1.6 and +0.04 × 10⁻⁴ and D/H by −0.5%, +2.4% and −0.4%. The computed helium mass fraction, 0.24552, moves 100 θ\* by −2.8 × 10⁻⁶ from the table value ([record](runs/bbn_check.json)).

## Reionization

[The reionization solver](REIONIZATION.md) builds the ionization history after recombination from Planck's optical depth, in the tanh form that Planck and CAMB use. For τ = 0.0561 it gives z_re = 7.841, against Planck's 7.82 ± 0.71 (+0.03 σ); at Planck's best-fit point it gives 7.6795 against the quoted 7.68. CAMB maps τ to z_re within 1.2 × 10⁻⁵ for τ from 0.02 to 0.15, and CLASS's τ at the same z_re agrees within 1.2 × 10⁻⁶, about one unit in its last printed decimal, once both count the electrons left from recombination. At Planck's τ the history is 96% ionized at z = 7, while quasar damping wings and the Lyman-alpha emission of galaxies find 40–70% of hydrogen still neutral there (up to 3.7 σ). At τ − 1σ the model reaches 39% neutral. Fitted alone in the same shape, those measurements imply τ = 0.0475 ± 0.0012 to 0.056 ± 0.006, within 1.2 σ of Planck ([record](runs/reionization_check.json)).

## Gas temperature after reionization

[The intergalactic gas solver](IGM.md) follows one parcel of mean-density gas from z = 20 to today under the ultraviolet background of Puchwein et al. (2019), with hydrogen and helium out of ionization equilibrium. Hydrogen is 99% ionized at z = 6.10 and helium doubly ionized at z = 2.73. The temperature peaks at 12,229 K at z = 6.18 and at 16,537 K at z = 2.94 during helium reionization, and falls to 3,764 K today. Against the authors' own one-cell curves, T₀ differs by at most 1.9% below z = 6 and the ionized fractions by at most 0.007. Against measured Lyman-alpha forest temperatures, the model agrees with Hiss et al. 2018 and Gaikwad et al. 2020 (mean ratio 0.97 and 0.98) and is 20%, 34% and 44% hotter than Gaikwad et al. 2021, Boera et al. 2019 and Walther et al. 2019. The groups disagree with each other: at z = 2.8 they find 10,000 to 20,036 K, and the model gives 16,194 K. The slope γ of the temperature–density relation (1.47 at z = 2, 1.15 at z = 5.8) agrees with every set except Walther et al. The model leaves 31% of hydrogen neutral at z = 7 and fits the measured neutral fractions with χ² 7.0 and 8.6 for six points, against 27 and 25 for the tanh at Planck's τ. Its optical depth to z = 20, 0.0627, is 0.93 σ above Planck's. Choices left open in the published rate network move T₀ by up to 1.6% ([record](runs/igm_check.json)).

## Reionization by galaxies and quasars

[The source-driven solver](IONIZING_SOURCES.md) turns the measured ultraviolet luminosity function of galaxies (Bouwens et al. 2021) and the quasar emissivity (Kulkarni et al. 2019) into ionized volume fractions of hydrogen and helium. Run with Madau & Haardt's quasar-only inputs, it reproduces their quoted results: hydrogen fully ionized at z = 5.69 (≃ 5.7), helium at 4.28 (≃ 4.2), τ = 0.0552 (≃ 0.056) and helium's 13% share of τ. With Robertson et al.'s escape fraction of 0.2, photon production 10^25.2 Hz/erg and galaxies down to M = −13, the measured sources give τ = 0.0518 (−0.60 σ from Planck) and end reionization at z = 5.96. They fit the neutral fractions of set A with χ² 1.0 for six points (27.3 for the tanh) and the ionizing emissivity measured at z = 4.9–6 by Gaikwad et al. 2023 with χ² 11.2 for 12 points. At z = 2.4–4.75 they give 2.6 times the emissivity measured by Becker & Bolton 2013, within its 0.4 dex errors. An escape fraction fitted to Planck's τ alone, 0.28, reionizes too early for the neutral fractions (χ² 5.4) and overproduces the emissivity at z ≈ 5 (χ² 29.8). Fitted to τ, two emissivity sets and the neutral fractions together, the escape fraction rises from 0.12 at z = 3 to 0.21 at z = 8. The faint-end limit dominates the uncertainty: M_lim = −17 or −10 gives τ = 0.044 or 0.072 ([record](runs/ionizing_sources_check.json)).

The [JWST sensitivity calculation](JWST_SOURCES.md) substitutes the brighter galaxy contribution in two redshift bins. The optical depth decreases from 0.05182 to 0.05018. Changing the assumed faint population as well brings it to 0.04591–0.04614. These scenarios leave the original fit unchanged.

## Ultraviolet background

[The background solver](UV_BACKGROUND.md) follows the light of the measured galaxies and quasars through intergalactic absorbers and, before reionization ends, neutral gas, and gives the photoionization and heating rates of H I, He I and He II. Run with Puchwein et al. 2019's sources, absorbers and ionized fractions, it reproduces their tabulated rates within 4–7% after helium reionization and their H I rate within 10% at z = 3–15. With the measured sources and P19's absorbers the 912 Å mean free path matches the direct measurements at z = 2.4–5.2 within 20%, but the H I photoionization rate is 0.51 dex above Becker & Bolton 2013's forest measurements at z = 2.4–4.75 (χ² 115 for seven points) and 2–3 times Gaikwad et al. 2023's at z = 4.9–5.9. The escape fraction fitted to τ, two emissivity sets and the neutral fractions lowers this to 0.39 dex. So the sources at z = 2.4–5 are 2–3 times too bright for the forest. At z = 6 the mean free path is ten times shorter than Becker et al. 2021 measure, because the remaining neutral gas is treated as a uniform fog. Driving [the gas temperature](IGM.md) with this background gives T₀ = 10,739 K at z = 2 (12,003 K with P19's) and τ = 0.0526 ([record](runs/uv_background_check.json)).

## Why cold pressure remains open

The ordinary production closure transports total energy. Two optional entropy transports record their signed and absolute energy changes. They can preserve a cold phase by construction. That makes it important to check their heating, shock width, entropy changes and corrections independently.

- [Smooth coupled pilot](runs/qualification.json) passed 28 of 28 checks on the chosen smooth cases.
- [Plane collapse](runs/layer_check.json) compared the 2,048-cell symmetry reduction with a separately implemented 4,096-layer reference after crossing. Mean pressure differed by 0.280% for total energy and 0.157% for the incoming-flow switch. The reference itself changed by 0.137% from 2,048 to 4,096 layers. Its pressure half-width containing 90% of the integral was 0.4330 Mpc. At 128³ the external RAMSES comparison gave about 0.0703 Mpc for that width. Large pre-crossing pressure errors remain in some runs.
- [RAMSES plane controls](runs/plane_controls.json) varied its pressure correction at fixed initial data. At 64³ mean pressure spanned a factor of about 968. With the correction disabled both 32³ and 64³ outputs included negative pressures. These comparisons were rejected.
- [Late cold-volume tests](runs/cold_volume_64.json) start with a CAMB-derived sound speed near 0.3081 km/s at redshift 19. At 64³ halving the RAMSES Courant factor from 0.15 to 0.075 changed the final mean pressure by a factor of 62.74. Varying its correction coefficient across 0.001, 0.01 and 0.1 spanned about 746,000-fold. The default reference and the local incoming-flow experiment differed by about 116-fold. These tests omit reionization, radiative cooling and feedback.
- [The rarefaction failure](runs/impact_failure_before_fix.json) records the original representability problem in a boosted impact. The optional switch now retains or retries the conservative flux when the proposed internal energy would be lost to rounding. [Repeated impact and shear cases](runs/incoming_lines.json) record the intervention. No artificial pressure floor is added.

Use the gas fields to study these numerical tests. Neither the fine pressure nor the cold thermal history is qualified for physical predictions.
