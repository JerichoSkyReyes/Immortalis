# Gas temperature after reionization

[See it drawn](runs/EarlyUniverse.html) · [Plain-language guide](../GUIDE.md#what-the-early-universe-results-mean) · [Data files](runs/early_universe/README.md)

Until 18 December 2026 the engine followed the gas temperature only through recombination, where scattering on the CMB is the only heating, and treated reionization as a tanh shape with no temperature ([REIONIZATION.md](REIONIZATION.md)). [immortalis/igm.py](immortalis/igm.py) now follows one parcel of intergalactic gas from z = 20 to today while starlight and quasar light ionize and heat it. It gives the hydrogen and helium ionization states and the temperature at mean density, T₀, and the slope γ of the temperature–density relation T = T₀ Δ^(γ−1). These are the quantities that Lyman-alpha forest measurements report. Like the other early-universe solvers it uses only the Python standard library. The comparisons below are recorded in [runs/igm_check.json](runs/igm_check.json).

## What is computed

- **Ultraviolet background.** The ionization and heating rates per ion (H I, He I, He II) are those of the fiducial background of [Puchwein, Haardt, Haehnelt & Madau 2019](https://doi.org/10.1093/mnras/stz222) (P19), Table D1 (59 rows, z = 0 to 15.1). The table was read on 18 December 2026 and matches the paper's ancillary file. The rates are interpolated linearly in ln(rate) against ln(1 + z), as Gadget and Grackle do, and are zero above z = 15.1. P19 built this background for codes that follow ionization out of equilibrium, as this one does.
- **Atomic rates.** The network is the one [Puchwein et al. 2015](https://doi.org/10.1093/mnras/stv773) (Sect. 2.2) and the Sherwood simulations ([Bolton et al. 2017](https://doi.org/10.1093/mnras/stw2397)) list:
  - case A recombination from [Verner & Ferland 1996](https://doi.org/10.1086/192284), Table 1;
  - helium dielectronic recombination (Aldrovandi & Péquignot 1973);
  - collisional excitation cooling (Cen 1992), recombination cooling (Black 1981) and bremsstrahlung, all three as tabulated in [Theuns et al. 1998](https://arxiv.org/abs/astro-ph/9805119), Appendix B;
  - collisional ionization from Voronov 1997. That paper could not be read here, so its coefficients were taken from MP-Gadget's `libgadget/cooling_rates.c`, read on 18 December 2026;
  - Compton cooling on the CMB with the engine's T_cmb.
- **Equations.** The H II, He II and He III fractions follow from ionization and recombination. They are not assumed to be in equilibrium. The temperature changes through adiabatic expansion, through heating minus cooling, and through the change in particle number as electrons are freed.
- **Starting point.** The parcel starts at z = 20 from the [recombination](RECOMBINATION.md) solution (x_e and T_m).
- **Integrator.** The system is stiff, so it is integrated with the same L-stable Rosenbrock 2(3) method as the recombination solver. Every step lands exactly on a node of the rate table.
- **γ.** It comes from two more parcels at linear overdensities δ₀ = ±10⁻³, which grow with the engine's growth factor ([Hui & Gnedin 1997](https://arxiv.org/abs/astro-ph/9612232)). The growth rate is f = 0.9992 at z = 21. Photons and relativistic neutrinos are left out of the expansion rate used for the growth factor, because the integral formula for D does not hold with radiation.

All results below use the parameter set TT,TE,EE+lowE+lensing+BAO and the helium fraction from CAMB's BBN table (Y = 0.24541), as in the other checks.

| Quantity | Value |
|---|---:|
| Half of hydrogen ionized | z = 7.72 |
| 99% and 99.9% ionized | z = 6.10 and 6.00 |
| Half of helium doubly ionized | z = 3.58 |
| 99% doubly ionized | z = 2.73 |
| Temperature peak at the end of hydrogen reionization | 12,229 K at z = 6.18 |
| Temperature peak during helium reionization | 16,537 K at z = 2.94 |
| T₀ at z = 2, 4, 6 | 12,003 K, 11,288 K, 12,037 K |
| T₀ today | 3,764 K |
| γ at z = 2, 3, 5, 5.8 | 1.47, 1.33, 1.26, 1.15 |
| Thomson optical depth, every free electron from today to z = 20 | 0.0627 |

One solution takes about half a second.

## Against Puchwein et al.'s own calculation

P19 ran the same background and rate network in their one-cell code. Their temperature, H II and He III curves (Fig. 5, blue solid lines) were read from the vector paths in the figure's PDF, with the axes calibrated on the tick marks. One PDF point is about 0.08 in z, 0.009 in ionized fraction and 112 K in temperature. The calibration is written out in [validation/igm_check.py](validation/igm_check.py).

| Curve | Largest difference |
|---|---:|
| T₀, z < 6 | 1.9% (at z = 0) |
| T₀, 6 ≤ z < 12 | 1.7% |
| T₀, 12 ≤ z < 14.5 | 2.6% (T₀ below 1,000 K) |
| H II fraction | 0.0069 |
| He III fraction | 0.0048 |

| z | T₀, P19 (K) | T₀, this solver (K) | Difference |
|---:|---:|---:|---:|
| 1.04 | 7,872 | 7,920 | +0.6% |
| 2.00 | 11,918 | 12,022 | +0.9% |
| 2.94 | 16,346 | 16,537 | +1.2% |
| 4.50 | 10,045 | 10,019 | −0.3% |
| 6.19 | 12,143 | 12,228 | +0.7% |
| 9.36 | 7,100 | 7,057 | −0.6% |
| 12.35 | 2,556 | 2,509 | −1.8% |

The values P19 quote in the text agree too:

- They say hydrogen reionization completes at z ≃ 6.2, and here the temperature peaks at 6.18 and 99% is ionized at 6.10.
- They say helium reionization completes at z ≃ 2.8, and here 99% of helium is doubly ionized at 2.73 and the temperature peaks at 2.94.
- They give a peak of about 1.2 × 10⁴ K and about 10⁴ K at z ≈ 4.5. Here the values are 12,229 K and 10,019 K.
- They give an optical depth of 0.065. Here it is 0.0627, but P19 do not state the cosmology they used for it.

The differences are about the size of the digitizing error and of the choices the published network leaves open (see Sensitivity). This checks the implementation against its authors' calculation. It is not an independent test of the physics.

## Against measured temperatures

Five groups measured T₀ and γ from the Lyman-alpha forest with different methods. The values come from the tables named below, read on 18 December 2026. The model was compared with each set at the measured redshifts, using the error on the side of the model.

| Data set | Method | z | Points | χ² of T₀ | Model ÷ data, mean | χ² of γ |
|---|---|---|---:|---:|---:|---:|
| [Hiss et al. 2018](https://doi.org/10.3847/1538-4357/aada86), table of measured values | Lower cutoff of line widths | 2.0–3.4 | 8 | 11.7 | 0.97 | 8.6 |
| [Walther et al. 2019](https://doi.org/10.3847/1538-4357/aafad1), Table 3, flat prior on mean flux | Flux power spectrum | 1.8–5.4 | 16 | 169.5 | 1.44 | 113.1 |
| [Gaikwad et al. 2021](https://doi.org/10.1093/mnras/stab2017), Table 2 | Four statistics combined | 2.0–3.8 | 10 | 43.7 | 1.20 | 8.5 |
| [Boera et al. 2019](https://doi.org/10.3847/1538-4357/aafee4), Table 5 | Flux power spectrum | 4.2–5.0 | 3 | 9.5 | 1.34 | 0.2 |
| [Gaikwad et al. 2020](https://doi.org/10.1093/mnras/staa907), Table 3, optically thin | Transmission spikes | 5.4–5.8 | 3 | 0.2 | 0.98 | 0.5 |

The model's temperatures agree with Hiss et al. and with Gaikwad et al. 2020. They are 20–44% hotter than Gaikwad et al. 2021, Boera et al. 2019 and Walther et al. 2019. Walther et al. say their errors are statistical only and expect systematic errors of 0.5–1 σ. The slope γ agrees with every set except Walther et al., who find γ ≈ 2 at z = 2–2.8, where the model gives 1.37–1.47.

The data sets also disagree with one another, often by more than they differ from the model:

- At z = 2.8, Hiss et al. find 20,036 K, Gaikwad et al. 2021 find 14,750 K and Walther et al. find 10,000 K. The model gives 16,194 K.
- At z = 5.4, Gaikwad et al. 2020 find 11,000 ± 1,600 K and Walther et al. find 5,970 K. The model gives 10,439 K.

P19 compared this background with earlier curvature measurements ([Becker et al. 2011](https://arxiv.org/abs/1008.2622); Boera et al. 2014). They found "excellent agreement" at z ≲ 4 and temperatures "slightly high" above that, and noted that some published measurements are "formally inconsistent with each other" (P19, Sect. 3). The newer power-spectrum measurements are cooler. So either the heating in this background is too strong, or a systematic separates the methods. The comparison cannot tell which. The disagreement is listed in [OPEN_QUESTIONS.md](OPEN_QUESTIONS.md).

## Against measured neutral fractions

The same neutral-fraction measurements as in [REIONIZATION.md](REIONIZATION.md) were compared with this model's 1 − x_HII.

| z | Measured x_HI | This model | tanh at Planck's τ |
|---:|---:|---:|---:|
| 5.6 | ≤ 0.04 + 0.05 | 0.000 | 0.000 |
| 5.9 | ≤ 0.06 + 0.05 | 0.000 | 0.001 |
| 7.0 | 0.59 +0.11 −0.15 (Mason) | 0.312 | 0.036 |
| 7.0 | 0.70 +0.20 −0.23 (Wang) | 0.312 | 0.036 |
| 7.09 | 0.48 ± 0.26 (Davies) | 0.339 | 0.050 |
| 7.08 | 0.40 +0.21 −0.19 (Greig) | 0.336 | 0.048 |
| 7.54 | 0.60 +0.20 −0.23 (Davies) | 0.459 | 0.232 |
| 7.54 | 0.21 +0.17 −0.19 (Greig) | 0.459 | 0.232 |

Over the six points of each set, χ² is 6.96 (set A) and 8.56 (set B) for this model, against 27.3 and 25.4 for the tanh at Planck's τ. P19's history ends reionization late, near z ≈ 6, and leaves 31% of hydrogen neutral at z = 7. That matches the quasar and galaxy measurements much better than Planck's tanh. Both models respect the dark-pixel limits at z = 5.6 and 5.9. The model is still less neutral than Mason et al. at z = 7.0, by 1.9 σ.

## Against Planck's optical depth

The model's optical depth, 0.0627, counts every free electron from today to z = 20. Planck's 0.0561 ± 0.0071 is 0.93 σ lower. The background starts ionizing hydrogen at z = 15: 7% is ionized at z = 12 and 19% at z = 10, where Planck's tanh history has almost none. That long early tail adds optical depth even though reionization ends late.

## Sensitivity

| Change | Effect on T₀ at z = 2–6 | Optical depth |
|---|---|---:|
| Recombination cooling 0.75 k_B T per recombination (MP-Gadget's Sherwood option) instead of Black 1981 | +0.3% to +0.8% | 0.06271 |
| Excitation cooling factor with T = 5 × 10⁷ K instead of Cen's 10⁵ K | −0.06% at z = 2 to −1.6% at z = 6 | 0.06270 |
| Parameter set TT,TE,EE+lowE+lensing | −0.13% to +0.02% | 0.06243 |
| Start at z = 30 instead of 20 | below 10⁻⁸ | 0.06274 |
| Integrator tolerance 10⁻⁸ instead of 10⁻⁶ | below 10⁻⁶ | 0.06271 |

The choices the published network leaves open move T₀ by up to 1.6%. That is about the size of the difference from P19's own curves, and much smaller than the spread between the measurements. The starting redshift and the tolerance do not matter at this precision. A start at z = 30 changes the optical depth only because τ is integrated out to the starting redshift.

## Numerics

- **scipy.** scipy's Radau method at a relative tolerance of 10⁻¹⁰, run segment by segment between the table nodes, agrees with the Rosenbrock solution to 8.2 × 10⁻⁶ in temperature and 3.2 × 10⁻⁵ in neutral hydrogen fraction, at 118 points.
- **Join to the recombination solution.** Above the top of the rate table, only recombination, Compton scattering and expansion act. At z = 15.15 this solver's temperature matches the recombination solver's to 9.7 × 10⁻⁶ and its electron fraction to 1.4 × 10⁻⁴. The small drift in x_e comes from using case A rates instead of RECFAST's effective three-level atom.

### Temperature–density slope on 19 December 2026

The slope divides a small temperature difference by a small density difference. In version 1.0 the two perturbed parcels could accept different steps. At z = 3 the Windows run and the [earlier Linux record](https://github.com/JerichoSkyReyes/Immortalis/blob/3f2fc426ef9f7907e725062a77f9a77339e89c40/UniverseSim/runs/igm_check.json) differed by 5.28 × 10⁻⁵ in γ. Against the same Radau reference the largest absolute errors were 1.99 × 10⁻⁵ on Windows and 3.29 × 10⁻⁵ in the stored Linux calculation. The mean-density temperatures differed by less than 6 × 10⁻⁹ in relative terms.

Version 1.1 accepts a step only when both perturbed parcels meet their individual tolerances. Each has its own state and derivatives. The mean-density calculation still runs separately. The logarithmic ratios use `log1p`. The [independent stepper](validation/igm_check.py) integrates each perturbation on its own grid with SciPy Radau, relative tolerance 10⁻¹⁰, stopping at the same radiation table boundaries. It shares the physical equations, growth factors and initial values with the main solver. All three rows use δ₀ = ±0.001 and the same 18 measured redshifts from 1.8 to 5.8.

| Radiation model | Largest absolute γ difference from Radau | Redshift |
|---|---:|---:|
| [Puchwein et al. table](runs/igm_check.json) | 1.747 × 10⁻⁷ | 5.8 |
| [Galaxy and quasar model](runs/uv_background_check.json) | 9.375 × 10⁻⁸ | 4.6 |
| Same sources with the fitted escape fraction | 1.403 × 10⁻⁷ | 5.8 |

The revised calculations ran on Windows 11 with Python 3.15.2 and SciPy 1.18.1. The release replay requires a difference below 10⁻⁶ at each of the 54 points. This supersedes the former 10⁻⁴ relative tolerance for comparing γ across platforms. A new Linux run is still needed. The numerical check cannot resolve the spread among measured forest temperatures or the pressure errors in the 3D volume.

## Limits

- The ultraviolet background is an input taken from P19, not a prediction of this engine. A different background, such as one with more quasar light or an earlier end of reionization, would give a different thermal history. [UV_BACKGROUND.md](UV_BACKGROUND.md) computes a background from measured sources that can replace it; driven by that background the gas is 11% cooler at z = 2.
- There is one homogeneous parcel. In reality reionization was patchy, and during it the temperature varied from place to place. Before z ≈ 6 the model's ionized fraction and temperature are averages at best. P19, Appendix A, find that the mean temperature after hydrogen reionization is close to that of a patchy model.
- Shock heating, which matters well above the mean density, is not included. γ is the linear-theory slope near the mean density.
- The measured temperatures depend on simulations used to calibrate each method. Their errors are those quoted by the authors.
- The volume runs (z = 19 to 2) do not use this thermal history. They contain no photoheating, cooling or feedback, and UniverseSim still does not support gas temperatures in its volume runs.
- A cross-check against Grackle was not run, because building external codes was blocked in this session.
- The first implementation ran on Linux. [HANDOFF.md](../HANDOFF.md) records the Windows update.

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.igm_check
    python -m unittest tests.test_igm

Run `python -m validation.uv_background_check` to regenerate the two source-driven comparisons as well. `python -m validation.verify_release` recomputes the default solution, the comparison with P19's curves, the temperature–density relation and the χ² of each data set offline.
