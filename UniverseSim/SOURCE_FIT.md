# Fitting the sources to the measured ionization rate

[Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Record](runs/source_fit_check.json)

[UV_BACKGROUND.md](UV_BACKGROUND.md) found that the ultraviolet background of the measured galaxies and quasars ionizes hydrogen 0.51 dex more strongly than the Lyman-alpha forest measurements at z = 2.4–4.75, although its mean free path matches. The escape fraction in [IONIZING_SOURCES.md](IONIZING_SOURCES.md) had been fitted to emissivities that other authors derived from those rates with their own mean free path and spectrum. Since 19 December 2026 [validation/source_fit_check.py](validation/source_fit_check.py) fits the sources to the rates themselves: for each trial set of sources it solves the reionization history and the background again. It then gathers the last neutral gas before overlap into spheres instead of a uniform fog, and compares the mean free path at z = 6 with Becker et al. 2021. The results are recorded in [runs/source_fit_check.json](runs/source_fit_check.json).

## What is fitted

Three parameters:

- **f₆**, the escape fraction of galaxies at z = 6.
- **κ**, its evolution: f_esc(z) = f₆ [(1 + z) / 7]^κ, capped at 1.
- **s_q**, a factor on the quasar emissivity of Kulkarni et al. 2019 (quasars brighter than M = −18). It is a new option of `IonizingSources` (`quasar_scale`, default 1).

The fitted data are 21 points:

- Planck 2018's τ = 0.0561 ± 0.0071.
- The six neutral fractions of set A in [REIONIZATION.md](REIONIZATION.md). The two upper limits count only when the model exceeds them.
- Γ_HI from Becker & Bolton 2013, Table 3 (seven points, z = 2.4–4.75).
- Γ_HI from Gaikwad et al. 2023, Table 3, at z = 4.9–5.5 (seven points). Their five points at z = 5.6–6.0 lie where the last neutral gas sets the rate, so they are only compared.

The forest temperatures are not fitted. The five measured sets disagree with one another by up to a factor of two ([IGM.md](IGM.md)), so fitting any one of them would mean choosing between the measurements. They are kept as an independent check, together with the three emissivity sets, the mean free paths, the escape fraction and galaxy emissivity measured at z ≈ 3, and the end of helium reionization.

The fit uses scipy's trust-region least squares, with the background at half the default resolution (Γ_HI within 0.5% of the default). It starts from the joint fit of IONIZING_SOURCES.md (f₆ = 0.176, κ = 0.74) with s_q = 1. The best model is then run again at full resolution, with the gas temperature.

## Result

| Parameter | Fit | 1σ |
|---|---|---|
| log₁₀ f₆ | −0.877 (f₆ = 0.133) | ±0.024 |
| κ | 1.96 | ±0.06 |
| log₁₀ s_q | −0.58 (s_q = 0.26) | ±0.19 |

The correlations are −0.34 (f₆, κ), −0.34 (f₆, s_q) and +0.17 (κ, s_q). No parameter sits at a bound. The escape fraction rises from 0.044 at z = 3 to 0.069 at z = 4, 0.098 at z = 5, 0.133 at z = 6, 0.172 at z = 7, 0.217 at z = 8 and 0.32 at z = 10. The quasar emissivity falls to a quarter of Kulkarni et al.'s (0.17–0.41 within 1σ).

| χ² at the fit resolution | Fiducial (f_esc 0.2) | Earlier joint fit | This fit |
|---|---|---|---|
| τ (1) | 0.36 | 0.20 | 0.10 |
| Neutral fractions, set A (6) | 1.0 | 1.3 | 2.0 |
| Γ_HI, Becker & Bolton 2013 (7) | 115.6 | 71.8 | 2.3 |
| Γ_HI, Gaikwad et al. 2023, z ≤ 5.5 (7) | 54.1 | 28.8 | 1.5 |
| Total (21) | 171.1 | 102.1 | 5.9 |

At full resolution the fitted sources give τ = 0.0538 (−0.32σ), hydrogen half ionized at z = 7.09 and fully at 5.69, and helium doubly ionized half at z = 3.22 and fully at 2.69. Γ_HI is 0.003 dex above Becker & Bolton's on average (χ² 2.3 for 7). Quasars give 56% of the ionizing photons at z = 2.4.

## Against data that were not fitted

| Check | Fiducial | This fit |
|---|---|---|
| Emissivity, Becker & Bolton 2013 (4) | χ² 4.1 | 0.8 |
| Emissivity, Becker et al. 2021 (2) | 4.4 | 9.7 |
| Emissivity, Gaikwad et al. 2023 (12) | 11.2 | 3.3 |
| Neutral fractions, set B (6) | 8.9 | 7.6 |
| λ_912, Worseck et al. 2014 (12) | 14.1 | 14.1 |
| λ_912, Becker et al. 2021, z = 5.1 and 6.0 | 6.2 | 6.7 |
| λ_912, Gaikwad et al. 2023 (12) | 21.6 | 22.0 |
| Escape fraction at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.20 | 0.044 |
| Galaxy emissivity at z = 3, Pahl et al. 2021: ≈ 5.5 × 10²⁴ erg s⁻¹ Hz⁻¹ Mpc⁻³ | 2.2 × 10²⁵ | 5.0 × 10²⁴ (3.1–7.1 × 10²⁴ for spectral index 1–3) |
| He II fraction at z = 3.4, Worseck et al. 2016: below 0.01 | 0 | 0.62 |

- **Escape fraction at z ≈ 3.** Pahl et al. measured 0.06 ± 0.01, averaged over 120 galaxies of the Keck Lyman Continuum Spectroscopic Survey. The fit gives 0.044 for the whole population down to M = −13, against 0.2 in the fiducial model. Their galaxy emissivity of about 5.5 × 10²⁴ lies within the range the fit gives for spectral indices 1–3.
- **Gas temperature.** With the fitted sources, T₀ at z = 2 is 12,270 K (10,739 K fiducial, 12,003 K with Puchwein et al.'s background). The mean ratios model / data are 0.92 (Hiss et al. 2018, χ² 29.7 for 8 points), 1.10 (Gaikwad et al. 2020, 1.3 for 3), 1.10 (Gaikwad et al. 2021, 15.3 for 10), 1.32 (Boera et al. 2019, 8.3 for 3) and 1.39 (Walther et al. 2019, 176 for 16). Against the fiducial run (χ² 39.1, 1.1, 96.8, 23.9 and 119) four sets move closer and Walther et al.'s moves further. Helium reionization ends later, so the He II heating peak moves from z = 3.57 to 2.69 and the gas at z ≈ 2 has had less time to cool.
- **Helium reionization.** Fewer quasars end it at z = 2.69 instead of 3.63, and at z = 3.4 the fit leaves 62% of helium singly ionized. Worseck et al. 2016 find He II fractions below 1% at z ≈ 3.4 from the transmission of the He II Lyman-α forest. So the fit removes the excess in H I ionization by creating a deficit in He II ionization. The excess is not simply too many quasars (see Limits).
- **Mean free path.** It still matches Worseck et al.'s compilation at z = 2.4–5.2. At z ≥ 5.7 it is far too short, because the fit ends reionization later (z = 5.69 instead of 5.96) and the remaining neutral gas is a uniform fog. The next section treats that gas as islands.

## Neutral islands before overlap

By default the neutral volume is a uniform fog of H I and He I at the mean density. The option `island_radius_cmpc` of `UVBackground` gathers it into spheres of one comoving radius R. A ray meets such spheres at the rate 3(1 − Q)/(4R) per unit length. A chord of length ℓ through a sphere absorbs 1 − e^(−κℓ). Averaged over the chord lengths of a sphere, the opacity of the neutral volume is

κ_islands = (1 − Q) · 3/(4R) · [1 − 2(1 − (1 + x)e^(−x)) / x²],  x = 2Rκ_fog.

For small islands this tends to the fog, (1 − Q)κ_fog. For opaque islands it tends to the geometric 3(1 − Q)/(4R). Below x = 0.01 the bracket is computed from its series, which avoids cancellation. The reionization history is unchanged: only the light's path through the neutral volume changes.

For the fitted sources (14% of the volume neutral at z = 6):

| R (comoving Mpc) | λ_912 at z = 6 (proper Mpc) | Pull against Becker et al. 2021 | χ² against Gaikwad et al.'s Γ_HI at z = 5.6–6.0 (5) |
|---|---|---|---|
| fog | 0.006 | −1.65 | 16.1 |
| 0.1 | 0.139 | −1.36 | 9.5 |
| 0.3 | 0.401 | −0.79 | 6.5 |
| 1 | 1.18 | +0.64 | 1.9 |
| 3 | 2.67 | +2.89 | 1.3 |
| 10 | 4.78 | +6.09 | 7.0 |
| 30 | 6.18 | +8.21 | 17.0 |

Becker et al.'s value is 0.761 (+0.660, −0.457) proper Mpc in this cosmology. Islands of about 0.6 comoving Mpc reproduce it (0.2–1.3 within 1σ, interpolated on this grid), and islands of 1–3 Mpc reproduce Gaikwad et al.'s rates at z = 5.6–6.0. So islands of about 1 comoving Mpc fit both measurements, where the fog misses them by up to a factor of 130 in λ and 240 in Γ_HI. After overlap nothing changes: λ_912 at z = 5.5 is 9.09 Mpc for every radius.

For the fiducial sources only 2.5% of the volume is still neutral at z = 6, and reionization ends at z = 5.96. There, islands of 0.1 Mpc already give 1.78 Mpc (+1.55σ), and the rates at z = 5.6–6.0 get worse (χ² 19 to 24–69), because those sources are too bright.

Only the ratio of the neutral volume to the island size is constrained when the islands are opaque. A history with half the neutral volume at z = 6 would need islands half as large. The radius is a single effective size, not the size distribution of real islands.

## Variants

Each refit starts from the best fit with one choice changed:

| Variant | f₆ | κ | s_q | χ² (points) |
|---|---|---|---|---|
| Best fit | 0.133 | 1.96 | 0.26 | 5.9 (21) |
| Gaikwad et al.'s Γ_HI to z = 5.9 | 0.132 | 2.09 | 0.21 | 15.4 (25) |
| Galaxy spectral index 1 | 0.133 | 1.96 | 0.26 | 5.9 (21) |
| Galaxy spectral index 3 | 0.130 | 2.10 | 0.22 | 6.4 (21) |
| HM12 absorbers | 0.133 | 1.96 | 0.26 | 5.8 (21) |

The parameters change by less than their 1σ errors, except κ with Gaikwad et al.'s points to z = 5.9 and with index 3 (+0.13 and +0.14, about 2σ). Adding the four points at z = 5.6–5.9 raises the χ² of Gaikwad et al.'s rates from 1.5 to 11.3, because of the fog.

## Numerics

- The fit took 23 evaluations of the three residuals, about a minute. The whole check takes about 5 minutes on one Linux core.
- The errors come from the Jacobian at the solution and are not rescaled by χ²/dof (0.33).
- At full resolution Γ_HI against Becker & Bolton gives χ² 2.35, against 2.33 at the fit resolution.
- The island bracket matches its series to 10⁻¹⁰ at x = 0.01 and tends to the fog for islands of 10⁻⁹ Mpc within 10⁻⁵ in λ ([tests/test_source_fit.py](tests/test_source_fit.py)).
- `python -m validation.verify_release` recomputes the residuals at the stored best fit (relative tolerance 10⁻⁶) and checks that the fit improves on its start.

## Limits

- **Helium.** The quasar factor of 0.26 that fits Γ_HI ends helium reionization at z = 2.69, while the He II forest says it was nearly complete by z = 3.4. The excess in H I ionization may instead lie in the spectrum of quasars (more He II photons per H I photon), in faint quasars evolving differently from bright ones, or in the forest analyses. A fit that includes He II data, or lets the quasar spectral index vary, is the next step.
- **Escape fraction.** Only the product of escape fraction, photon production (log ξ_ion = 25.2) and the luminosity function down to M = −13 is constrained. The fitted 0.044 at z = 3 is a population average, which need not equal the average for the bright galaxies that Pahl et al. measured.
- **Islands.** One radius, fully neutral gas at the mean density, no ionized shells. They change the background but not the ionized fractions. The fit itself uses the fog, which does not affect its data at z ≤ 5.5 (all after overlap).
- **Temperatures.** T₀ is compared, not fitted. Walther et al.'s set moves away from the model.
- The fit ran on Linux. The Windows run is listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.source_fit_check
    python -m unittest tests.test_source_fit

## Sources

- Kulkarni, Worseck & Hennawi 2019, MNRAS 488, 1035, arXiv:1807.09774: quasar emissivity (scaled by s_q).
- Becker & Bolton 2013, MNRAS 436, 1023, arXiv:1307.2259, Table 3: Γ_HI (fitted) and emissivity (compared).
- Gaikwad et al. 2023, MNRAS 525, 4093, arXiv:2304.02038, Table 3: Γ_HI (fitted to z = 5.5), λ and emissivity (compared).
- Becker et al. 2021, MNRAS 508, 1853, arXiv:2103.16610, Sect. 4: λ_912 at z = 6 and emissivity.
- Worseck et al. 2014, MNRAS 445, 1745, arXiv:1402.4154, Table 3: λ_912.
- Pahl, Shapley, Steidel, Chen & Reddy 2021, MNRAS, doi:10.1093/mnras/stab1374, arXiv:2104.02081, abstract: escape fraction 0.06 ± 0.01 and galaxy emissivity ≈ 5.5 × 10²⁴ at z ≈ 3.
- Worseck, Prochaska, Hennawi & McQuinn 2016, ApJ 825, 144, doi:10.3847/0004-637X/825/2/144, arXiv:1405.7405, abstract: He II fraction below 0.01 at z ≈ 3.4.
- Planck Collaboration 2020 (τ), the neutral fractions of [REIONIZATION.md](REIONIZATION.md) and the forest temperatures of [IGM.md](IGM.md), with their sources there.
