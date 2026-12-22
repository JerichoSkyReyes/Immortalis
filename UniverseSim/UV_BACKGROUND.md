# The ultraviolet background from measured galaxies and quasars

[See it drawn](runs/EarlyUniverse.html) · [Plain-language guide](../GUIDE.md#what-the-early-universe-results-mean) · [Data files](runs/early_universe/README.md)

[IONIZING_SOURCES.md](IONIZING_SOURCES.md) counts the ionizing photons of the measured galaxies and quasars and follows the volume they ionize. [IGM.md](IGM.md) heats the gas with photoionization rates taken from a published model, Puchwein et al. 2019 (P19). Since 18 December 2026 [immortalis/uv_background.py](immortalis/uv_background.py) computes those rates from the sources instead. It follows their light through a universe that holds intergalactic absorbers and, before reionization ends, neutral gas, and gives the spectrum of the ultraviolet background, the photoionization and photoheating rates of H I, He I and He II, and the mean free paths of ionizing photons. Those rates can drive igm.py in place of P19's table. Like the other early-universe solvers it uses only the Python standard library. The comparisons below are recorded in [runs/uv_background_check.json](runs/uv_background_check.json).

## What is computed

The space-averaged intensity J_ν obeys the cosmological transfer equation of Haardt & Madau 1996 (P19 Eqs. 1–2). The solver writes it for I = J / (1 + z)³ along the path of a photon whose frequency falls with the expansion, on a frequency grid with the same logarithmic step as the redshift grid (ln(54.42 / 13.60) / 140 = 0.0099), so each step moves a photon down exactly one node. Each step is exact for a transparent universe (trapezoid rule) and for one that absorbs on the spot (I = S / a).

- **Opacity.** P19 Eqs. 7–10: the volume with He III holds absorbers with H I, He I and He II. The volume with H II but He II holds absorbers with H I and a uniform He II fog. The neutral volume is a uniform fog of H I and He I, or, with the option `island_radius_cmpc`, spheres of one comoving radius ([SOURCE_FIT.md](SOURCE_FIT.md#neutral-islands-before-overlap)). The option `helium_island_radius_cmpc` does the same for the He II fog. The ionized fractions Q_HII and Q_HeIII come from [the source-driven reionization](IONIZING_SOURCES.md).
- **Absorbers.** The column density distribution f(N_HI, z) of P19 Table 1 by default, or that of Haardt & Madau 2012 (HM12, Sect. 3), integrated on Gauss–Legendre nodes in ln N_HI. The He II and He I columns of each absorber follow HM12 Sect. 4 (the Fardal et al. 1998 equation with the local ionization rates), so each redshift step is iterated until Γ_HI and Γ_HeII change by less than 10⁻⁶.
- **Sources.** Galaxies emit N_gal photons per second between 1 and 4 Ry with f_ν ∝ ν^−α, α = 2 (the nominal index of Becker & Bolton 2013, who discuss 1–3). Quasars emit their 912 Å emissivity with ν^−1.70, cut at 1 keV as in P19 Appendix B.
- **Re-emission.** H I and He II Lyman-continuum recombinations in absorbers (HM12 Sect. 5, with the free-bound profile of Faucher-Giguère et al. 2009 Eq. 10 and the case A and B coefficients of Hui & Gnedin 1997). Helium Balmer, Lyman-α, two-photon and He I recombination radiation and the Lyman-series sawtooth are left out.
- **Cross sections.** Verner et al. 1996, Table 1.

## Against P19's own calculation

P19's sources, absorbers and ionized fractions were put through this solver and compared with the rates of their Table D1 and the mean free paths of their Fig. 2. Their galaxy emissivity (Fig. 3), photon rate (Fig. 4) and ionized fractions (Fig. 5) were digitized from the vector paths of the figure files in their arXiv source. Their quasar emissivity is their Eq. 16 (the digitized curve follows it to 0.002 dex). P19 do not state the galaxy spectrum they used between 1 and 4 Ry. Their Fig. 4 photon rate and Fig. 3 emissivity imply an index of 3.0–3.5 at z = 4–10, mean 3.19, which the run uses. Their mean free path in neutral gas implies n_H = 1.8827 × 10⁻⁷ cm⁻³ today, so ω_b was scaled to give it (they do not state their cosmology).

| Ratio to P19 Table D1 | Γ_HI | H_HI | Γ_HeI | Γ_HeII | H_HeII |
|---|---|---|---|---|---|
| z ≤ 2.3, helium ionized | 0.96–1.00 | 0.96–0.98 | 0.93–0.95 | 0.94–1.01 | 0.96–1.01 |
| z = 3.0–5.5, hydrogen ionized | 1.03–1.08 | 0.87–0.98 | 0.66–0.96 | 0.73–1.56 | 0.84–1.22 |
| z = 8–15, before overlap | 0.95–1.10 | 0.69–0.83 | 0.51–0.63 | 0.002–0.79 | 0.007–0.89 |

- After helium reionization the rates agree within 4–7%. While He II is being ionized the He II rates differ by up to a factor 1.6. They depend on the digitized Q_HeIII near 1 and on how the He II opacity of the partly ionized volume is shared out. Before overlap the hydrogen rates agree within 10%. Γ_HeII falls far below P19 at z > 10 because the galaxies here emit nothing above 4 Ry, while P19's do not say.
- Γ_HI reaches 10⁻¹⁴ and 10⁻¹³ s⁻¹ at z = 6.31 and 6.08, against P19's 6.07 and 5.92. Γ_HeII reaches 10⁻¹⁵ and 10⁻¹⁴ s⁻¹ at z = 2.95 and 2.04, against 2.86 and 2.05.
- The 912 Å mean free path is 0.97–0.99 of P19's below z = 1.56 and 1.020–1.026 above. The absorber integral alone gives the same ratios, and the HM12 distribution against P19's HM12 curve gives 0.98–1.00 and 1.02–1.03. Both published curves step by about 5% at z = 1.56, where the printed parameters are continuous, so the 2–3% is in the figure or in how the published curves were computed, not in the transfer. The 228 Å mean free path is 0.94–0.95 below z = 1.56 and 0.96–1.07 at z = 3–5.5.

## Against measurements

The measured galaxies and quasars of [IONIZING_SOURCES.md](IONIZING_SOURCES.md) were run twice: with Robertson et al. 2015's escape fraction of 0.2 (fiducial), and with the escape fraction fitted there to τ, two emissivity sets and the neutral fractions (0.12 at z = 3 rising to 0.21 at z = 8). Distances measured in another cosmology were scaled by H_ref(z) / H(z).

| | Fiducial | Joint fit |
|---|---|---|
| Γ_HI, Becker & Bolton 2013, z = 2.4–4.75 (7 points) | χ² 115, model 0.51 dex high | χ² 72, 0.39 dex high |
| Γ_HI, Gaikwad et al. 2023, z = 4.9–6.0 (12) | χ² 74, 0.30 dex high | χ² 42, 0.18 dex high |
| λ_912, Worseck et al. 2014 compilation, z = 2.44–5.16 (12) | χ² 14.1, 0.04 dex short | same |
| λ_912, Becker et al. 2021, z = 5.1 and 6.0 | χ² 6.2 | χ² 6.6 |
| λ_912, Gaikwad et al. 2023 forest model (12) | χ² 21.6, 0.06 dex long | χ² 21.5 |
| τ (Planck 0.0561 ± 0.0071) | 0.0526 (−0.49 σ) | 0.0539 (−0.31 σ) |

- **Mean free path.** With P19's absorbers the 912 Å mean free path matches the direct measurements from z = 2.4 to 5.2 within about 20% (202 Mpc at z = 2.44 against 240 ± 41, 13.6 at z = 5 against 9–15). At z = 6 it is 0.076 Mpc (fiducial) against 0.76 measured by Becker et al.: with 2.5% of the volume still neutral, a uniform fog of neutral gas is ten times too opaque. Real neutral islands are clumped, so photons travel further between them. *(22 December 2026: this comparison used the local mean free path, c/(H a) at 912 Å. The measurements from stacked quasar spectra give the distance at which the optical depth reaches one, for light that starts above 912 Å and passes through gas that thins out with time. In this model that distance is longer by 1.13 times at z = 4.5, 1.4 at z = 3.2 and 2.5 at z = 2.44, so part of the agreement was accidental. Seven of the twelve points in the list (z = 3.73–4.22, Prochaska et al. 2009) do use the local definition. Compared like for like with [DESI's 2025 measurements](RATE_SHAPE.md), P19's paths are 1.06–1.45 times too long.)*
- **Ionization rate.** The fiducial rate is 1.7–4.9 times Becker & Bolton's at z = 2.4–4.75 (mean 0.51 dex) and 2–3 times Gaikwad et al.'s at z = 4.9–5.9. The joint fit is 1.3–3.6 times and 1.6–2.7 times. At z = 6 both fall far below Gaikwad et al.'s 1.45 × 10⁻¹³ s⁻¹, because of the neutral fog above. Since the mean free path matches, the excess comes from the sources. They emit 1.3–4 times the emissivity Becker & Bolton infer at these redshifts (0.12–0.62 dex), which those 0.4 dex emissivity errors allowed, but Becker & Bolton's ±0.13 dex errors on Γ do not. Quasars give 44% of the photons at z = 2.4 in the fiducial model and 61% in the joint fit.
- **Gas temperature.** igm.py driven by this background, from z = 20 with the same rate network as [IGM.md](IGM.md), gives T₀ = 10,739 K at z = 2 (12,003 K with P19's background), a He II peak of 16,317 K at z = 3.57 and 4,214 K today. Against the five measured sets the mean ratios model / data are 0.88 (Hiss et al. 2018), 1.10 (Gaikwad et al. 2020), 1.17 (Gaikwad et al. 2021), 1.52 (Boera et al. 2019) and 1.45 (Walther et al. 2019), against 0.97, 0.98, 1.20, 1.34 and 1.44 with P19's background. The cooler gas at z = 2 comes from helium reionization ending earlier (He III 99% at z = 3.13, against 2.73 with P19), which leaves the gas longer to cool. The gas parcel's ionized fraction follows the sources' Q_HII within 0.02 (0.493 against 0.475 at z = 7).

## Sensitivity

Changes against the fiducial run, at z = 2.4 unless stated:

| Change | Γ_HI | Γ_HI at z = 5 | Γ_HeII | λ_912 | λ_228 | T₀ at z = 2 |
|---|---|---|---|---|---|---|
| Galaxy index 1 | −7% | −14% | +9% | 0 | +11% | 11,130 K |
| Galaxy index 3 | +4% | +10% | −5% | 0 | −6% | 10,448 K |
| No recombination emission | −8% | −20% | −21% | 0 | −8% | 11,643 K |
| Absorbers × 0.75 | +13% | +21% | +41% | +33% | +52% | 10,663 K |
| Absorbers × 1.25 | −10% | −15% | −24% | −20% | −28% | 10,808 K |
| HM12 absorbers | −11% | −9% | +23% | −12% | +19% | 10,766 K |
| No helium in absorbers | +1% | 0 | ×7.7 | 0 | ×37 | 10,420 K |

The fiducial T₀ at z = 2 is 10,739 K. None of these choices removes the excess in Γ_HI, which is 0.5 dex on average. Helium in the absorbers is essential: without it the He II opacity after reionization almost vanishes.

## Numerics

- A transparent universe with constant emissivity matches a direct double quadrature of the transfer equation within 2.1 × 10⁻⁴ in Γ_HI.
- Halving the step changes Γ_HI by +0.06% at z = 2.4 and +0.5% at z = 5, and Γ_HeII by +2.2%. Halving it again from the default changes them by −0.01%, −0.14% and −0.7%.
- Doubling the absorber nodes and tightening the iteration to 10⁻⁹ change no reported number by more than 10⁻⁵.
- Each redshift step takes 3.9 iterations on average (22 at most). One run takes about 10 seconds.

## Limits

- The absorber distribution is fitted to observations at z < 6 and extrapolated beyond. Before overlap the neutral gas is treated as a uniform fog by default, which makes the mean free path at z = 6 ten times shorter than measured. [SOURCE_FIT.md](SOURCE_FIT.md#neutral-islands-before-overlap) gathers it into islands and fits their radius (1.2 comoving Mpc). The fog also makes the rates just after overlap jump by about 30% when the end of reionization crosses a redshift node, so it is not suitable for fitting.
- The background is uniform. Before reionization ends the rates are averages over ionized and neutral regions, as in P19.
- Source spectra are power laws. Galaxies emit nothing above 4 Ry.
- The excess in Γ_HI says the measured sources at z = 2.4–5 are 2–3 times too bright for the forest, but it does not say whether quasars or galaxies are at fault. [SOURCE_FIT.md](SOURCE_FIT.md) fits the escape fraction and a quasar factor to Γ_HI directly (χ² 8.4 for 27 points). The fit wants a fifth of the quasar light, which ends helium reionization later than the He II forest allows. [HELIUM_FIT.md](HELIUM_FIT.md) fits that forest too, with a harder quasar spectrum.
- The validation ran on Linux. The Windows run is listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.uv_background_check
    python -m unittest tests.test_uv_background

On Windows 11 the check took 338 seconds, including [independent integrations of the temperature–density slope](IGM.md) for both source histories. `python -m validation.verify_release` recomputes the same-model rates, fiducial background and slopes for both histories, then compares the slopes with the saved Radau results offline.

## Sources

- Puchwein, Haardt, Haehnelt & Madau 2019, MNRAS 485, 47, doi:10.1093/mnras/stz222, arXiv:1801.04931: transfer equation, opacity, absorbers (Table 1), sources (Eqs. 12, 14, 16), rates (Table D1), figures digitized for the same-model run.
- Haardt & Madau 2012, ApJ 746, 125, arXiv:1105.2039: absorber distribution, absorber helium columns, recombination emission.
- Faucher-Giguère, Lidz, Hernquist & Zaldarriaga 2009, ApJ 703, 1416, arXiv:0901.4554: free-bound profile.
- Verner, Ferland, Korista & Yakovlev 1996, ApJ 465, 487, arXiv:astro-ph/9601009: cross sections.
- Hui & Gnedin 1997, MNRAS 292, 27, arXiv:astro-ph/9612232: recombination coefficients.
- Becker & Bolton 2013, MNRAS 436, 1023, arXiv:1307.2259, Table 3: Γ_HI.
- Gaikwad et al. 2023, MNRAS 525, 4093, arXiv:2304.02038, Table 3: Γ_HI and λ.
- Worseck et al. 2014, MNRAS 445, 1745, arXiv:1402.4154, Table 3: λ_912.
- Becker et al. 2021, MNRAS 508, 1853, arXiv:2103.16610, Sect. 4: λ_912.
