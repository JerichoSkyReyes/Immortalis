# Fitting the sources to the measured ionization rate

[Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Record](runs/source_fit_check.json)

[UV_BACKGROUND.md](UV_BACKGROUND.md) found that the ultraviolet background of the measured galaxies and quasars ionizes hydrogen 0.51 dex more strongly than the Lyman-alpha forest measurements at z = 2.4–4.75, although its mean free path matches. The escape fraction in [IONIZING_SOURCES.md](IONIZING_SOURCES.md) had been fitted to emissivities that other authors derived from those rates with their own mean free path and spectrum. Since 19 December 2026 [validation/source_fit_check.py](validation/source_fit_check.py) fits the sources to the rates themselves: for each trial set of sources it solves the reionization history and the background again. The last neutral gas before overlap is gathered into islands, whose size is fitted too. The results are recorded in [runs/source_fit_check.json](runs/source_fit_check.json).

**Update, 22 December 2026.** [HELIUM_FIT.md](HELIUM_FIT.md) adds the measured He II rates and frees the quasar spectrum. It removes the helium deficit described below and leaves the escape fraction and the hydrogen fit nearly unchanged. It also replaces the comparison with Worseck et al. 2016's He II fraction, which the same group's 2019 analysis no longer supports as stated. [QUASAR_LIGHT.md](QUASAR_LIGHT.md) explains why so little of the counted quasar light is needed.

## What is fitted

Four parameters:

- **f₆**, the escape fraction of galaxies at z = 6.
- **κ**, its evolution: f_esc(z) = f₆ [(1 + z) / 7]^κ, capped at 1.
- **s_q**, a factor on the quasar emissivity of Kulkarni et al. 2019 (quasars brighter than M = −18). It is a new option of `IonizingSources` (`quasar_scale`, default 1).
- **R**, the comoving radius of the neutral islands before overlap. It is a new option of `UVBackground` (`island_radius_cmpc`; the default keeps the uniform fog). See [Neutral islands](#neutral-islands-before-overlap).

The fitted data are 27 points:

- Planck 2018's τ = 0.0561 ± 0.0071.
- The six neutral fractions of set A in [REIONIZATION.md](REIONIZATION.md). The two upper limits count only when the model exceeds them.
- Γ_HI from Becker & Bolton 2013, Table 3 (seven points, z = 2.4–4.75).
- Γ_HI from Gaikwad et al. 2023, Table 3 (twelve points, z = 4.9–6.0).
- The 912 Å mean free path at z = 6 of Becker et al. 2021, 0.75 (+0.65, −0.45) proper Mpc, which is 0.761 (+0.660, −0.457) in this cosmology.

The forest temperatures are not fitted. The five measured sets disagree with one another by up to a factor of two ([IGM.md](IGM.md)), so fitting any one of them would mean choosing between the measurements. The one-parcel gas model also cannot follow patchy heating (see [Against data that were not fitted](#against-data-that-were-not-fitted)). They are kept as an independent check, with the three emissivity sets, the other mean free paths, the escape fraction and galaxy emissivity measured at z ≈ 3, and the end of helium reionization.

### Why the islands are in the fit

With the uniform fog of UV_BACKGROUND.md the fitted rates jump. When the end of reionization crosses a redshift node of the background, the mean free path at that node changes from 0.6 to 7.8 proper Mpc and Γ_HI at z = 5.5 by 30%. A change of 0.01 in κ is enough. The jump is as large at the default resolution as at half of it. A first version of this check fitted three parameters with the fog. It stopped at χ² = 5.9 for 21 points, while other starts reached 5.5–6.0 with κ between 1.94 and 2.33, so its result depended on where it started. The Windows run of that version found this. With islands the rates change smoothly, apart from steps of about 0.1 in χ².

### How it is fitted

The χ² has a shallow valley along κ and s_q, so one least-squares run stops short of the minimum and its Jacobian errors are not reliable. The check:

1. Fits from four starts: the earlier emissivity fit of IONIZING_SOURCES.md with s_q = 1, the first version's fog result, and two distant points. They end at χ² = 8.49–8.67.
2. Refits with each parameter held at 7–9 grid values (a profile), twice: from the best start, then from the best fit found so far. Each point keeps the lower χ². The second pass lowered 19 of the 32 points, by up to 0.54 and mostly by less than 0.05.
3. Polishes the lowest χ² found anywhere with one more free fit.
4. Takes the 68% range of each parameter where its profile rises by 1 above the minimum.

The fits use scipy's trust-region least squares with the background at half the default resolution (Γ_HI within 0.5% of the default). The best model is then run again at full resolution, with the gas temperature. The independent fits run in parallel (`--workers`, default 4). Each is deterministic, so the number of workers does not change the result.

## Result

| Parameter | Best fit | 68% range |
|---|---|---|
| f₆ | 0.131 | 0.122–0.137 |
| κ | 2.00 | 1.56–2.50 |
| s_q | 0.20 | 0.04–0.37 |
| R (comoving Mpc) | 1.21 | 0.74–1.88 |

χ² = 8.44 for 27 points and four parameters. The escape fraction rises from 0.043 at z = 3 to 0.067 at z = 4, 0.096 at z = 5, 0.131 at z = 6, 0.171 at z = 7, 0.216 at z = 8 and 0.32 at z = 10. The quasar emissivity is a fifth of Kulkarni et al.'s. The data set an upper limit on it (0.37) but hardly a lower one: χ² rises by only 1.0 down to 0.04, as the galaxies make up the difference with a shallower κ.

| χ² at the fit resolution | Fiducial (f_esc 0.2), fog | Earlier emissivity fit, fog | This fit |
|---|---|---|---|
| τ (1) | 0.4 | 0.2 | 0.12 |
| Neutral fractions, set A (6) | 1.0 | 1.3 | 2.25 |
| Γ_HI, Becker & Bolton 2013 (7) | 115.6 | 71.8 | 2.07 |
| Γ_HI, Gaikwad et al. 2023, z = 4.9–5.5 (7) | 54.1 | 28.8 | 1.92 |
| Γ_HI, Gaikwad et al. 2023, z = 5.6–6.0 (5) | 19.1 | 15.2 | 1.35 |
| λ_912 at z = 6, Becker et al. 2021 (1) | 1.9 | 2.6 | 0.72 |
| Total (27) | 192.1 | 120.0 | 8.44 |

At full resolution the fitted sources give τ = 0.0537 (−0.34σ), hydrogen half ionized at z = 7.08 and fully at 5.67, and helium doubly ionized half at z = 3.04 and fully at 2.46. Γ_HI is 0.03 dex below Becker & Bolton's on average (χ² 2.1 for 7) and fits all twelve of Gaikwad et al.'s points (χ² 3.5). The mean free path at z = 6 is 1.31 proper Mpc (+0.84σ). Quasars give 51% of the ionizing photons at z = 2.4.

### Variants

Each is one free fit from the best fit with one choice changed:

| Variant | f₆ | κ | s_q | R (cMpc) | χ² (points) |
|---|---|---|---|---|---|
| Best fit | 0.131 | 2.00 | 0.20 | 1.21 | 8.44 (27) |
| Galaxy spectral index 1 | 0.141 | 1.71 | 0.17 | 0.95 | 8.03 (27) |
| Galaxy spectral index 3 | 0.122 | 2.38 | 0.28 | 1.18 | 8.78 (27) |
| HM12 absorbers | 0.137 | 1.63 | 0.18 | 1.41 | 8.26 (27) |
| No mean free path in the fit | 0.129 | 2.05 | 0.22 | 2.16 | 6.90 (26) |

The galaxy spectrum and the absorber model move κ by up to 0.4, about as much as its 68% range, so they are a systematic error of the same size. Without the mean free path, Gaikwad et al.'s rates at z = 5.6–6.0 alone ask for islands of 2.2 Mpc.

## Against data that were not fitted

| Check | Fiducial | This fit |
|---|---|---|
| Emissivity, Becker & Bolton 2013 (4) | χ² 4.1 | 1.1 |
| Emissivity, Becker et al. 2021 (2) | 4.4 | 10.1 |
| Emissivity, Gaikwad et al. 2023 (12) | 11.2 | 4.1 |
| Neutral fractions, set B (6) | 8.9 | 7.9 |
| λ_912, Worseck et al. 2014 (12) | 14.1 | 14.1 |
| λ_912, Becker et al. 2021 at z = 5.1 | +1.98σ | +1.98σ |
| λ_912, Gaikwad et al. 2023 (12) | 21.6 | 5.2 |
| Escape fraction at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.20 | 0.043 |
| Galaxy emissivity at z = 3, Pahl et al. 2021: ≈ 5.5 × 10²⁴ erg s⁻¹ Hz⁻¹ Mpc⁻³ | 2.2 × 10²⁵ | 4.8 × 10²⁴ (3.0–6.8 × 10²⁴ for spectral index 1–3) |
| He II fraction at z = 3.4, Worseck et al. 2016: below 0.01 | 0 | 0.70 |

- **Mean free path.** Gaikwad et al.'s mean free paths at z = 4.9–6.0, which were not fitted, now agree (χ² 5.2 for 12, against 21.6). With the fog, the same sources give paths at z ≥ 5.7 that are hundreds of times too short.
- **Escape fraction at z ≈ 3.** Pahl et al. measured 0.06 ± 0.01, averaged over 120 galaxies of the Keck Lyman Continuum Spectroscopic Survey. The fit gives 0.043 for the whole population down to M = −13. Their galaxy emissivity of about 5.5 × 10²⁴ lies within the range the fit gives for spectral indices 1–3.
- **Helium reionization.** Fewer quasars end it at z = 2.46 instead of 3.63, and at z = 3.4 the fit leaves 70% of helium singly ionized. Worseck et al. 2016 find He II fractions below 1% at z ≈ 3.4 from the transmission of the He II Lyman-α forest. Even the largest quasar factor inside the 68% range (0.28) leaves 59% and ends helium reionization at z = 2.75. So the fit removes the excess in H I ionization by creating a deficit in He II ionization, and the excess is not simply too many quasars (see Limits).
- **Gas temperature.** The gas parcel of [IGM.md](IGM.md) takes volume-averaged rates. With islands those are the rates inside ionized regions, so the mean-density parcel stands for gas ionized by the first sources: it is half ionized at z = 15. With the fog it is ionized only as the volume finishes, at z = 5.7. The two cases bound the gas that the forest sees, which was ionized at different times.

  | T₀ (K) | z = 2 | z = 4 | z = 5 | z = 6 |
  |---|---|---|---|---|
  | Gas ionized at overlap (fog rates) | 12,876 | 9,487 | 10,498 | 11,836 |
  | Gas ionized by the first sources (island rates) | 12,615 | 7,754 | 6,661 | 6,539 |

  Mean ratios model / data, with χ²:

  | Set | Fiducial, fog | Fit, ionized at overlap | Fit, ionized first |
  |---|---|---|---|
  | Hiss et al. 2018 (8, z = 2.0–3.4) | 0.88 (39.1) | 0.90 (52.8) | 0.86 (67.9) |
  | Gaikwad et al. 2020 (3, z = 5.4–5.8) | 1.10 (1.1) | 1.10 (1.3) | 0.59 (17.5) |
  | Gaikwad et al. 2021 (10, z = 2.0–3.8) | 1.17 (96.8) | 1.07 (23.0) | 1.00 (25.7) |
  | Boera et al. 2019 (3, z = 4.2–5.0) | 1.52 (23.9) | 1.30 (7.5) | 0.92 (1.1) |
  | Walther et al. 2019 (16, z = 1.8–5.4) | 1.45 (119) | 1.37 (193) | 1.18 (152) |

  At z = 4.2–5.8, Boera et al.'s and Gaikwad et al. 2020's temperatures lie between the two cases, as patchy reionization would make them. At z ≤ 4 the cases converge, because helium reionization sets the temperature there.

## Neutral islands before overlap

By default the neutral volume is a uniform fog of H I and He I at the mean density. The option `island_radius_cmpc` of `UVBackground` gathers it into spheres of one comoving radius R. A ray meets such spheres at the rate 3(1 − Q)/(4R) per unit length. A chord of length ℓ through a sphere absorbs 1 − e^(−κℓ). Averaged over the chord lengths of a sphere, the opacity of the neutral volume is

κ_islands = (1 − Q) · 3/(4R) · [1 − 2(1 − (1 + x)e^(−x)) / x²],  x = 2Rκ_fog.

For small islands this tends to the fog, (1 − Q)κ_fog. For opaque islands it tends to the geometric 3(1 − Q)/(4R). Below x = 0.01 the bracket is computed from its series, which avoids cancellation. The reionization history is unchanged: only the light's path through the neutral volume changes.

For the fitted sources (14.5% of the volume neutral at z = 6), with other radii:

| R (comoving Mpc) | λ_912 at z = 6 (proper Mpc) | Pull against Becker et al. 2021 | χ² against Gaikwad et al.'s Γ_HI at z = 5.6–6.0 (5) |
|---|---|---|---|
| fog | 0.005 | −1.65 | 18.4 |
| 0.1 | 0.131 | −1.38 | 13.1 |
| 0.3 | 0.379 | −0.84 | 8.0 |
| 1 | 1.13 | +0.55 | 2.1 |
| 3 | 2.58 | +2.75 | 0.7 |
| 10 | 4.71 | +5.98 | 5.9 |
| 30 | 6.18 | +8.20 | 15.7 |

The mean free path wants islands somewhat smaller than 1 Mpc and the rates somewhat larger. The fit settles at 1.2 Mpc (0.7–1.9). After overlap nothing changes: λ_912 at z = 5.5 is the same for every radius. For the fiducial sources only 2.5% of the volume is still neutral at z = 6. There, islands of 0.1 Mpc already give 1.78 Mpc (+1.55σ), and the rates at z = 5.6–6.0 get worse (χ² 19 to 24–69), because those sources are too bright.

Only the ratio of the neutral volume to the island size is constrained when the islands are opaque. A history with half the neutral volume at z = 6 would need islands half as large. The radius is a single effective size, not the size distribution of real islands.

## Numerics

- The whole check took 23 minutes with four workers on a four-core Linux container.
- The fog's jump was measured by moving κ in steps of 0.01 at resolutions 70 and 140. With islands the same scan shows steps of about 0.1 in χ² at resolution 70 and 0.04 at 140.
- At full resolution Γ_HI against Becker & Bolton gives χ² 2.1, as at the fit resolution.
- The island bracket matches its series to 10⁻¹⁰ at x = 0.01 and tends to the fog for islands of 10⁻⁹ Mpc within 10⁻⁵ in λ ([tests/test_source_fit.py](tests/test_source_fit.py)).
- `python -m validation.verify_release` recomputes the residuals at the stored best fit (relative tolerance 10⁻⁶) and checks that no start or profile point has a lower χ².

## Limits

- **Helium.** The quasar factor that fits Γ_HI ends helium reionization at z = 2.46, while the He II forest says it was nearly complete by z = 3.4, and no quasar factor inside the 68% range fixes that. The excess in H I ionization may instead lie in the spectrum of quasars (more He II photons per H I photon), in faint quasars evolving differently from bright ones, or in the forest analyses. [HELIUM_FIT.md](HELIUM_FIT.md) fits the He II data with a free quasar spectral index and finds the first of these.
- **Escape fraction.** Only the product of escape fraction, photon production (log ξ_ion = 25.2) and the luminosity function down to M = −13 is constrained. The fitted 0.043 at z = 3 is a population average, which need not equal the average for the bright galaxies that Pahl et al. measured.
- **Ranges.** The profile points are local fits. The second pass lowered some by up to 0.54, so a few may still sit slightly above the true profile, which would widen the ranges a little. The galaxy spectrum and the absorbers shift κ by as much as its 68% range.
- **Islands.** One radius, fully neutral gas at the mean density, no ionized shells. They change the background but not the ionized fractions.
- **Temperatures.** The gas is one parcel at the mean density, so the check gives two bounding histories instead of one temperature.
- The fit ran on Linux. The Windows run is listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.source_fit_check
    python -m unittest tests.test_source_fit

## Sources

- Kulkarni, Worseck & Hennawi 2019, MNRAS 488, 1035, arXiv:1807.09774: quasar emissivity (scaled by s_q).
- Becker & Bolton 2013, MNRAS 436, 1023, arXiv:1307.2259, Table 3: Γ_HI (fitted) and emissivity (compared).
- Gaikwad et al. 2023, MNRAS 525, 4093, arXiv:2304.02038, Table 3: Γ_HI (fitted), λ and emissivity (compared).
- Becker et al. 2021, MNRAS 508, 1853, arXiv:2103.16610, Sect. 4: λ_912 at z = 6 (fitted) and z = 5.1, and emissivity (compared).
- Worseck et al. 2014, MNRAS 445, 1745, arXiv:1402.4154, Table 3: λ_912.
- Pahl, Shapley, Steidel, Chen & Reddy 2021, MNRAS, doi:10.1093/mnras/stab1374, arXiv:2104.02081, abstract: escape fraction 0.06 ± 0.01 and galaxy emissivity ≈ 5.5 × 10²⁴ at z ≈ 3.
- Worseck, Prochaska, Hennawi & McQuinn 2016, ApJ 825, 144, doi:10.3847/0004-637X/825/2/144, arXiv:1405.7405, abstract: He II fraction below 0.01 at z ≈ 3.4.
- Planck Collaboration 2020 (τ), the neutral fractions of [REIONIZATION.md](REIONIZATION.md) and the forest temperatures of [IGM.md](IGM.md), with their sources there.
