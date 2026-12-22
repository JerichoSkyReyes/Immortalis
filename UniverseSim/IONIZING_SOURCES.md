# Reionization by measured galaxies and quasars

[See it drawn](runs/EarlyUniverse.html) · [Plain-language guide](../GUIDE.md#what-the-early-universe-results-mean) · [Data files](runs/early_universe/README.md)

[REIONIZATION.md](REIONIZATION.md) fixes the ionization history to a tanh shape through Planck's optical depth. [IGM.md](IGM.md) takes the ionizing background from a published model. Since 18 December 2026 [immortalis/ionizing_sources.py](immortalis/ionizing_sources.py) also computes reionization from the measured ultraviolet light of galaxies and quasars. The ionized fractions of hydrogen and helium and the optical depth follow from that light. Like the other early-universe solvers it uses only the Python standard library. The comparisons below are recorded in [runs/ionizing_sources_check.json](runs/ionizing_sources_check.json).

## What is computed

- **Galaxies.** The rest-frame ultraviolet luminosity function of [Bouwens et al. 2021](https://doi.org/10.3847/1538-3881/abf83e), in the smooth form they fit to their measurements at z = 2–10 (Sect. 4.2). It is integrated down to a faint limit M_lim to give the luminosity density ρ_UV. The rate of ionizing photons that escape into intergalactic space is f_esc ξ_ion ρ_UV. The defaults are those of [Robertson et al. 2015](https://doi.org/10.1088/2041-8205/802/2/L19): an escape fraction f_esc = 0.2, a photon production log₁₀ ξ_ion = 25.2 (Hz/erg) and M_lim = −13. The escape fraction may change with redshift as f_esc(z) = f₆ [(1 + z)/7]^κ, capped at 1. Only the product f_esc ξ_ion matters.
- **Quasars.** The 912 Å emissivity of quasars brighter than M₁₄₅₀ = −18 fitted by [Kulkarni et al. 2019](https://doi.org/10.1093/mnras/stz1493) (Sect. 5.1), with all ionizing photons escaping and a spectrum f_ν ∝ ν^−1.70 above 1 Ry. Photons above 4 Ry, which only quasars make here, ionize helium a second time. The option `quasar_scale` multiplies this emissivity (default 1); [SOURCE_FIT.md](SOURCE_FIT.md) fits it.
- **Cosmology.** Both luminosity functions were measured for a flat universe with Ω_m = 0.3 and H₀ = 70 km/s/Mpc. A luminosity density per comoving volume scales as (1 + z)² H(z), so it is multiplied by the ratio of the engine's H(z) to theirs. For galaxies the characteristic magnitude also moves by 5 log₁₀ of the ratio of comoving distances, so that M_lim keeps its meaning. The correction is −1.7% at z = 2 and +0.2% at z = 10.
- **Equations.** The ionized volume fractions Q_HII and Q_HeIII follow the reionization equations of Madau, Haardt & Rees (1999), in the form of [Madau & Haardt 2015](https://doi.org/10.1088/2041-8205/813/1/L8):
  - each fraction grows with the photons per atom and falls by recombination;
  - recombination uses the case B coefficient at T = 20,000 K (Pequignot et al. 1991, as in the recombination solver) and a clumping factor C = 3 (Robertson et al. 2015);
  - Shull et al. (2012) and Finlator et al. (2012) clumping are options;
  - a fraction is held at 1 for as long as the photons outnumber the recombinations;
  - helium loses its first electron with hydrogen.
- **Optical depth.** τ counts the electrons of the ionized volume and leaves out those left from recombination, as Planck and the tanh model do.
- **Integrator.** Classical fourth-order Runge–Kutta with a step of 0.01 in redshift from z = 20. The step in which a fraction reaches 1 is split at that point.

The first solution takes about 1.3 s, most of it for the luminosity integrals. Later solutions with the same galaxies take about 0.1 s, because those integrals are cached.

## Against Madau & Haardt's own calculation

Madau & Haardt 2015 solved the same equations for quasars alone. They used their own emissivity (their Eq. 1) in their cosmology (Ω_m = 0.3, Ω_b = 0.045, H₀ = 70), with the Shull et al. clumping, T = 20,000 K and a spectral slope of 1.7. Run with those inputs, this solver gives:

| Quantity | Madau & Haardt 2015 | This solver |
|---|---:|---:|
| Hydrogen fully ionized | z ≃ 5.7 | 5.688 |
| Helium fully doubly ionized | z ≃ 4.2 | 4.284 |
| Optical depth τ | ≃ 0.056 | 0.0552 |
| Helium's share of τ | about 13% | 13.0% |
| He III fraction when hydrogen is fully ionized | 50% | 52% |

Madau & Haardt do not say which fit of the recombination coefficient they used. This checks the equations, the photon bands and the optical depth against their authors' calculation. It does not test the physics.

## The luminosity function fit

At each redshift where Bouwens et al. give Schechter parameters, ρ_UV from their smooth fit was compared with ρ_UV from those parameters. Down to M = −17 the two agree within 0.91–1.21 times at z = 2.1–8.9. Down to M = −13 they agree within 0.72–1.23 times, because the fit's faint-end slope differs from the table's at z ≈ 8. At z = 10.2, the Oesch et al. (2018) row, the fit gives 1.6–1.7 times the tabulated value. The fit is used everywhere, extrapolated below z = 2 and above z = 10.

## Against measurements

Three settings of the escape fraction are compared. Planck's τ = 0.0561 ± 0.0071 (TT,TE,EE+lowE+lensing+BAO), the neutral fractions of [REIONIZATION.md](REIONIZATION.md) (sets A and B, six points each) and three sets of measured ionizing emissivity were used.

**Measured ionizing emissivity.** These are comoving rates of ionizing photons, inferred from the hydrogen photoionization rate in the Lyman-alpha forest and the mean free path of ionizing photons. Values were read on 18 December 2026.

| Set | z | Points | Value (10⁵¹ photons s⁻¹ Mpc⁻³) |
|---|---|---:|---|
| [Becker & Bolton 2013](https://doi.org/10.1093/mnras/stt1610), table of results and error budget, total errors | 2.4–4.75 | 4 | 0.62–0.97, errors +0.45/−0.36 dex |
| [Becker et al. 2021](https://doi.org/10.1093/mnras/stab2696), Sect. "Ionizing emissivity", 68% intervals | 5.1, 6.0 | 2 | 1.00 +0.16/−0.17 dex; 3.5 +0.43/−0.31 dex |
| [Gaikwad et al. 2023](https://arxiv.org/abs/2304.02038), table of measurements, total 1σ | 4.9–6.0 | 12 | 0.56–0.70, errors about ±40% |

**Results.**

| Model | f_esc | τ (pull) | Q_HII = 0.5 / 1 | Neutral χ², A / B | Emissivity χ²: Becker & Bolton / Becker / Gaikwad |
|---|---|---:|---|---:|---:|
| Fiducial (Robertson et al. 2015) | 0.2 | 0.0518 (−0.60 σ) | z = 6.93 / 5.96 | 1.0 / 8.9 | 4.1 / 4.4 / 11.2 |
| Constant, fitted to τ alone | 0.278 (0.16–0.47 for τ ± 1σ) | 0.0561 (0.00) | 7.38 / 6.42 | 5.4 / 9.3 | 5.9 / 3.9 / 29.8 |
| f_esc(z), fitted to τ and two emissivity sets | 0.094 at z = 3, 0.22 at 6, 0.33 at 8 | 0.0606 (+0.63) | 7.78 / 6.56 | 11.9 / 12.8 | 2.0 / 3.7 / 9.4 |
| f_esc(z), fitted to τ, two emissivity sets and neutral set A | 0.12 at z = 3, 0.18 at 6, 0.21 at 8 | 0.0529 (−0.45) | 7.01 / 5.92 | 1.25 / 8.1 | 2.4 / 5.1 / 4.5 |

Point counts: 4, 2 and 12 for the emissivity sets, 6 for each neutral set. Gaikwad et al. 2023 was never fitted, and neutral set B was never fitted. Helium is fully doubly ionized at z = 3.63 in every row, because only quasars ionize it.

What this shows:

- **Measured galaxies, extended to faint magnitudes, are enough.** Galaxies as measured by Bouwens et al., extended to M = −13 with Robertson et al.'s escape fraction and photon production, plus the measured quasars, give τ within 0.6 σ of Planck. They give neutral fractions at z = 7–7.5 that match set A (χ² 1.0 for six points). They match the emissivity measured at z = 4.9–6 by Gaikwad et al. (χ² 11.2 for 12 points). In this model reionization ends at z = 5.96.
- **The tanh history cannot do this.** At Planck's τ the tanh gives χ² 27.3 and 25.4 for the neutral fractions.
- **Planck's τ alone pulls the other way.** An escape fraction fitted only to τ (0.28) ends reionization at z = 6.42. It leaves 34% of hydrogen neutral at z = 7, against 59% measured by Mason et al. It also overproduces the emissivity at z ≈ 5 (χ² 29.8 for 12 points).
- **The emissivity at z = 2.4–4.75 is lower than these sources give.** The fiducial model gives 2.6 times Becker & Bolton's values. That is within their 0.4 dex errors (χ² 4.1 for 4 points). Quasars alone give 1.0–1.3 × 10⁵¹ at z = 2.4–3.2, more than the measured 0.6–0.9 × 10⁵¹. This is the result Becker & Bolton reported: the escape fraction from galaxies must rise with redshift.
- **The measurements fix that rise only loosely.** Fitted to τ and two emissivity sets, the 68% region (Δχ² ≤ 2.30 on the grid) allows κ from 0.5 to 12 and f_esc at z = 6 from 0.15 to 1. With the neutral fractions added it narrows to κ = 0–1.5, with f_esc between 0.07 and 0.21 at z = 3 and between 0.15 and 0.21 at z = 6. The grid steps are 0.075 in log₁₀ f₆ and 0.5 in κ, so these ranges are coarse.
- **Measured emissivities disagree.** Becker et al. 2021 find 3.5 × 10⁵¹ at z = 6.0, five times Gaikwad et al.'s 0.70 × 10⁵¹ at the same redshift, though the errors overlap. Greig et al. 2019 find 21% neutral at z = 7.54, which every model here exceeds (pulls +1.3 to +2.8).

## Sensitivity

Each change is applied to the model with a constant escape fraction fitted to τ (f_esc = 0.278, τ = 0.0561).

| Change | τ | Q_HII = 0.5 / 1 |
|---|---:|---|
| None | 0.0561 | z = 7.38 / 6.42 |
| M_lim = −17 | 0.0435 | 6.15 / 5.41 |
| M_lim = −15 | 0.0494 | 6.75 / 5.92 |
| M_lim = −10 | 0.0723 | 8.83 / 7.49 |
| Shull et al. 2012 clumping | 0.0574 | 7.51 / 6.53 |
| Finlator et al. 2012 clumping | 0.0570 | 7.46 / 6.47 |
| C = 5 | 0.0542 | 7.19 / 6.23 |
| T = 10,000 K | 0.0539 | 7.15 / 6.19 |
| Quasars brighter than −21 only | 0.0559 | 7.38 / 6.42 |
| No quasars | 0.0544 | 7.38 / 6.42 |
| No galaxies above z = 10 | 0.0536 | 7.29 / 6.38 |
| Start at z = 30 | 0.0561 | 7.38 / 6.42 |

The faint limit matters most. The faint end of the luminosity function between M = −17 and −13, which is extrapolated, adds 0.0126 to τ, about a fifth of it. f_esc and M_lim are close to degenerate. Without quasars, helium is never doubly ionized, which removes 0.0017 from τ. Galaxies above z = 10, which are extrapolated, add 0.0025.

## Numerics

- **scipy.** Each equation was solved with scipy's LSODA at a relative tolerance of 10⁻¹⁰, up to the moment its fraction reaches 1. The ionized fractions agree to 7 × 10⁻¹⁰ and the redshifts of full ionization to 2 × 10⁻⁹.
- **Step size.** Halving the step changes τ by 1 × 10⁻⁶ (relative) and the fractions by 3 × 10⁻¹².
- **Optical depth.** scipy's adaptive quadrature agrees with τ to 4 × 10⁻⁸.
- **Exact solution.** For constant sources and recombination in an Einstein–de Sitter universe, the solver matches the closed-form Q(t) to 10⁻⁸ and the moment Q reaches 1 to 10⁻⁷ in z (unit test).
- **Incomplete gamma function.** The luminosity integral needs Γ(α + 2, x) with α + 2 as low as −0.6. It matches scipy to 8 × 10⁻¹² for orders from −0.6 to 2.5.

## Limits

- The faint galaxies that dominate the photon budget are extrapolated below the measured luminosity functions. f_esc and ξ_ion are not measured for them. The escape fraction here is a fitted number, not a prediction.
- The equations describe the volume filled with ionized gas on average. They do not model patchy reionization, the mean free path or self-shielded gas. They hold Q at 1 instead of letting it exceed 1.
- The thermal history in [IGM.md](IGM.md) uses the Puchwein et al. 2019 background, which ends reionization at z ≈ 6.1, close to the fiducial model here. [UV_BACKGROUND.md](UV_BACKGROUND.md) computes the background of these sources and the temperature it gives; their H I photoionization rate at z = 2.4–5 is 2–3 times the forest measurements. [SOURCE_FIT.md](SOURCE_FIT.md) refits the escape fraction and the quasar light to those measurements.
- The emissivity measurements assume a source spectrum (α_s = 2) and models of the absorbers. Their errors are those quoted by the authors. They were not converted to the engine's cosmology, because their cosmologies (Ω_m = 0.308) are close to it.
- The volume runs (z = 19 to 2) do not use this history.
- The validation ran on Linux. The Windows run is listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.ionizing_sources_check
    python -m unittest tests.test_ionizing_sources

The check takes about a minute and a half, most of it for the grid fits. The tests take two seconds. `python -m validation.verify_release` recomputes the Madau & Haardt run, the four models and their χ² against the emissivity data offline.
