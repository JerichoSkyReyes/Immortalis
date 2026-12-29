# Fitting both Lyman-alpha forests, with the quasar spectrum free

[Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Record](runs/helium_fit_check.json)

[SOURCE_FIT.md](SOURCE_FIT.md) matched the measured ionization rate of hydrogen by keeping a fifth of the counted quasar light. That left too few photons to ionize helium: the He II rate came out 5–28 times below the measurements at z = 2.4–2.9. Since 22 December 2026 [validation/helium_fit_check.py](validation/helium_fit_check.py) fits the He II forest as well and lets the quasar spectrum vary. The results are recorded in [runs/helium_fit_check.json](runs/helium_fit_check.json).

**In short.** Both forests fit together (χ² 9.05 for 36 points, against 231.6 before). The quasars need a harder spectrum than the assumed f_ν ∝ ν^−1.70: the index is 1.04, with a 68% range of 0.83–1.57. The indices of 1.41 and 1.57 measured directly in quasar composites are inside that range. What the data fix best is the quasars' light above 54.4 eV, 0.41–0.47 of the published amount. Their light at 13.6 eV stays uncertain by a factor of 4.5 and low, at 0.07–0.33 of the published count, which remains unexplained. The forest temperatures, which were not fitted, prefer the softer end of the range.

**Update, 22 December 2026.** [QUASAR_LIGHT.md](QUASAR_LIGHT.md) finds two explanations for the missing light, and the forests cannot choose between them. Either 30% of the ionizing light escapes from quasars, as Iwata et al. 2021 measure, or there are fewer quasars, as Shen et al. 2020 count. Kulkarni et al. assume that all of it escapes. In both cases the quasars have the spectrum of the composites, with an index of 1.5–1.6.

**Update, 29 December 2026.** This fit let helium absorb nearly every photon above 54.4 eV and compared the measured He II rates as published. [HELIUM_END.md](HELIUM_END.md) counts the photons that gas clouds take first, ties the quasars' X-rays to measured ones and works out the rates for the model's own gas. The last helium then goes at z = 2.62.

## What is fitted

Six parameters. The first four are those of [SOURCE_FIT.md](SOURCE_FIT.md#what-is-fitted):

- **f₆** and **κ**, the escape fraction of galaxies at z = 6 and its evolution, f_esc = f₆ [(1 + z) / 7]^κ.
- **s_q**, a factor on the 912 Å quasar emissivity of Kulkarni et al. 2019 (brighter than M = −18).
- **R**, the comoving radius of the neutral hydrogen islands before overlap.
- **α**, the quasar spectral index above 13.6 eV, f_ν ∝ ν^−α up to 1 keV. It was 1.70, from Lusso et al. 2015.
- **R_He**, the comoving radius of the He II islands before helium is fully ionized. This is a new option of `UVBackground` (`helium_island_radius_cmpc`; the default keeps the uniform fog). It uses the same formula as the [hydrogen islands](SOURCE_FIT.md#neutral-islands-before-overlap), for the volume where hydrogen is ionized and helium is still He II.

The fitted data are the 27 points of SOURCE_FIT.md and nine He II photoionization rates from Worseck et al. 2019, Table 6: six measurements at z = 2.30–3.26 and three upper limits at z = 3.34–3.86. They come from the He II Lyman-α absorption of 24 quasars observed with the Hubble Space Telescope.

- The model's rate is taken at the middle of each redshift bin and compared in log₁₀.
- Each statistical error is combined in quadrature with the systematic error of their Sect. 6.3: colder or hotter gas than they assume would move their rates by +0.1 or −0.2 dex.
- The limits are 84th percentiles of posteriors that peak near zero, so they enter as half-Gaussians, with pull 1.405 Γ / limit.

SOURCE_FIT.md compared its helium history with Worseck et al. 2016, whose abstract gives He II fractions below 1% at z ≈ 3.4. The same group's 2019 analysis has more sightlines and finds a median He II fraction of 2.5% at z = 3.06–3.26 and above 3.15% at z = 3.34–3.50, so the 2016 limit no longer applies as stated. The authors caution that their median fraction cannot be compared directly with an ionized volume fraction. That is why the rates are fitted here.

## Result

| Parameter | Best fit | 68% range | Before (SOURCE_FIT.md) |
|---|---|---|---|
| f₆ | 0.134 | 0.123–0.140 | 0.131 (0.122–0.137) |
| κ | 1.83 | 1.61–2.34 | 2.00 (1.56–2.50) |
| s_q | 0.115 | 0.073–0.33 | 0.20 (0.04–0.37) |
| R (comoving Mpc) | 1.26 | 0.74–2.0 | 1.21 (0.74–1.88) |
| α | 1.04 | 0.83–1.57 | 1.70, fixed |
| R_He (comoving Mpc) | 0.8 | below 7.3 | fog, fixed |

| χ² at the fit resolution | Source fit, α = 1.70 | This fit |
|---|---|---|
| τ (1) | 0.12 | 0.13 |
| Neutral fractions, set A (6) | 2.25 | 2.10 |
| Γ_HI, Becker & Bolton 2013 (7) | 2.07 | 1.72 |
| Γ_HI, Gaikwad et al. 2023 (12) | 3.27 | 3.88 |
| λ_912 at z = 6, Becker et al. 2021 (1) | 0.72 | 0.78 |
| Γ_HeII, Worseck et al. 2019 (6) | 223.2 | 0.30 |
| Γ_HeII upper limits, Worseck et al. 2019 (3) | 0.0 | 0.12 |
| Total (36) | 231.6 | 9.05 |

The hydrogen data fit as well as before. The low χ² of the helium rates reflects the wide systematic error included with each. With one shift common to all rates instead, they give 2.4 for 6 points and the parameters stay the same.

| z | Γ_HeII measured (10⁻¹⁵ s⁻¹) | Published sources | Source fit | This fit |
|---|---|---|---|---|
| 2.30–2.54 | 4.68 (+1.21, −0.61) | 6.66 | 0.97 | 4.75 |
| 2.54–2.66 | 5.01 (+0.88, −0.75) | 5.61 | 0.22 | 3.90 |
| 2.66–2.74 | 3.31 (+0.40, −0.29) | 5.01 | 0.15 | 3.42 |
| 2.74–2.82 | 3.02 (+0.29, −0.20) | 4.53 | 0.12 | 3.03 |
| 2.82–2.94 | 2.69 (+0.26, −0.24) | 3.96 | 0.10 | 2.55 |
| 3.06–3.26 | 0.91 (+0.11, −0.12) | 2.54 | 0.06 | 0.80 |
| 3.34–3.50 | < 0.91 | 1.54 | 0.04 | 0.20 |
| 3.50–3.70 | < 1.20 | 0.99 | 0.04 | 0.13 |
| 3.70–3.86 | < 2.75 | 0.27 | 0.03 | 0.10 |

The models in this table ran at full resolution. The published sources are the fiducial model of [UV_BACKGROUND.md](UV_BACKGROUND.md): an escape fraction of 0.2, all of the counted quasar light, and α = 1.70. They ionize helium too strongly (χ² 25.0 for the six rates).

Helium is now doubly ionized in half of the volume at z = 3.59 and everywhere at z = 3.14, against 3.04 and 2.46 before. Hydrogen is fully ionized at z = 5.68, and τ = 0.0535 (−0.37σ).

### What the data fix, and what they leave open

The factor s_q and the index α trade against each other. Fewer quasars with a harder spectrum give the same He II ionization as more quasars with a softer one:

| α held at | s_q | χ² |
|---|---|---|
| 0.4 | 0.03 | 15.0 |
| 0.7 | 0.05 | 11.3 |
| 1.0 | 0.11 | 9.19 |
| 1.3 | 0.19 | 9.43 |
| 1.5 | 0.28 | 9.75 |
| 1.7 | 0.40 | 10.8 |
| 1.9 | 0.58 | 13.5 |

The product that counts photons above 54.4 eV, s_q 4^−α / α, is much better known. It is 0.47 of the published sources' at the best fit and 0.41–0.47 in all 16 profile points within 1 of the lowest χ².

The He II islands are not needed: a uniform He II fog gives χ² 9.10. Islands larger than 7 Mpc let too much light through at z > 3.

### Variants

Each is one fit from the best fit with one choice changed.

| Variant | s_q | α | κ | χ² (points) |
|---|---|---|---|---|
| Best fit | 0.115 | 1.04 | 1.83 | 9.05 (36) |
| α = 1.41 (Shull et al. 2012, Stevans et al. 2014) | 0.24 | 1.41, fixed | 1.99 | 9.62 (36) |
| α = 1.70 (Lusso et al. 2015) | 0.41 | 1.70, fixed | 2.35 | 10.8 (36) |
| Quasars brighter than M = −21 only, all their light | 1, fixed | 1.92 | 2.50 | 14.6 (36) |
| All published quasar light | 1, fixed | 2.11 | 3.22 | 23.3 (36) |
| All published quasar light, α = 1.70 | 1, fixed | 1.70, fixed | 0.26 | 171.8 (36) |
| He II rates of Makan et al. 2022 instead | 0.069 | 0.82 | 1.66 | 10.9 (34) |
| He II rates below z = 3 only | 0.114 | 1.04 | 1.82 | 8.92 (32) |
| One systematic shift for all He II rates | 0.115 | 1.04 | 1.81 | 11.2 (36) |
| Uniform He II fog | 0.114 | 1.03 | 1.78 | 9.10 (36) |
| Galaxy spectral index 1 | 0.118 | 1.05 | 1.68 | 8.43 (36) |
| Galaxy spectral index 3 | 0.108 | 1.02 | 1.96 | 9.77 (36) |
| HM12 absorbers | 0.088 | 0.93 | 1.57 | 9.18 (36) |

- **Quasar counts.** All of the published light fails even with a free index (χ² higher by 14.3), because it ionizes hydrogen too strongly at z = 2.4–4.75 (χ² 15.7 for 7). Counting only quasars brighter than M = −21 comes closer (higher by 5.6) with α = 1.92.
- **The other He II analysis.** Makan et al. 2022 count transmission spikes in eight of the same kind of spectra. Their rates give α = 0.82, at the lower edge of this fit's range.
- **Model choices.** The galaxy spectrum, the absorbers and the islands move α by about 0.1 or less.

## Against data that were not fitted

| Check | Published sources | Source fit | This fit |
|---|---|---|---|
| Γ_HeII, Makan et al. 2022 (5 rates) | χ² 26.5 | 195.7 | 2.7 |
| Emissivity, Becker & Bolton 2013 (4) | 4.1 | 1.1 | 0.9 |
| Emissivity, Becker et al. 2021 (2) | 4.4 | 10.1 | 9.5 |
| Emissivity, Gaikwad et al. 2023 (12) | 11.2 | 4.1 | 2.9 |
| Neutral fractions, set B (6) | 8.9 | 7.9 | 8.1 |
| λ_912, Worseck et al. 2014 (12) | 14.1 | 14.1 | 14.1 |
| λ_912, Gaikwad et al. 2023 (12) | 21.6 | 5.2 | 5.5 |
| Escape fraction at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.20 | 0.043 | 0.048 |

- **Quasar spectra.** Measured directly in composites, the index is 1.76 ± 0.12 for all quasars and 1.57 ± 0.17 for radio-quiet ones (Telfer et al. 2002), 1.41 ± 0.21 (Shull et al. 2012), 1.41 ± 0.15 (Stevans et al. 2014) and 1.70 ± 0.61 (Lusso et al. 2015). They agree with the fit within 1.4σ. All of them lie above the best value of 1.04. They reach wavelengths down to 475–600 Å, not the 228 Å where He II absorbs, so the fit extrapolates one power law. Khaire 2017 inferred 1.6–2.0 from an earlier set of He II measurements with the full light of optically counted quasars. The variant with all published light gives 2.11.
- **Makan et al. 2022.** Their rates share sightlines with Worseck et al., so they check the method, not the sample.
- **Mean free path at 228 Å.** The model gives 0.67 proper Mpc (3 comoving) at z = 3.4. Worseck et al. 2016 inferred about 50 comoving Mpc there, on the reading that helium was already ionized. This fit disagrees with that, and reaches 32 comoving Mpc at z = 3.0. Gaikwad et al. 2025 since measured less than 2.1 comoving Mpc/h at z = 3.42, in line with this model (see [QUASAR_LIGHT.md](QUASAR_LIGHT.md#against-data-that-were-not-fitted)).
- **Gas temperature.** More light above 54.4 eV per ionization heats the gas more. As in SOURCE_FIT.md, two one-parcel histories bound the gas: ionized by the first sources, or ionized at overlap. Mean ratios model / data, with χ²:

  | Set | Source fit | This fit (α = 1.04) | α = 1.5 | α = 1.7 |
  |---|---|---|---|---|
  | Hiss et al. 2018 (8, z = 2.0–3.4) | 0.86–0.90 (68–53) | 1.06–1.19 (16–45) | 0.76–1.00 (80–10) | 0.72–0.94 (101–16) |
  | Gaikwad et al. 2021 (10, z = 2.0–3.8) | 1.00–1.07 (26–23) | 1.31–1.46 (103–223) | 0.97–1.23 (21–59) | 0.91–1.16 (27–28) |
  | Walther et al. 2019 (16, z = 1.8–5.4) | 1.18–1.37 (152–193) | 1.44–1.70 (201–366) | 1.16–1.49 (37–195) | 1.11–1.42 (26–149) |
  | Boera et al. 2019 (3, z = 4.2–5.0) | 0.92–1.30 (1–8) | 1.11–1.49 (2–20) | 1.12–1.40 (2–13) | 1.11–1.37 (2–11) |
  | Gaikwad et al. 2020 (3, z = 5.4–5.8) | 0.59–1.10 (18–1) | 0.60–1.12 (16–2) | 0.61–1.11 (15–1) | 0.61–1.10 (15–1) |

  At the best fit the gas reaches 18,000–20,700 K at z = 3, 31–46% above Gaikwad et al. 2021 and 44–70% above Walther et al. 2019. With α = 1.5–1.7 it reaches 11,300–17,500 K. At α = 1.5 the temperatures of both Hiss et al. and Gaikwad et al. 2021 lie between the two histories on average. Walther et al.'s gas is cooler than every model here. So the temperatures favour the softer end of the range, where the quasar composites also are. They are not fitted, because the sets disagree with one another by up to a factor of two.

## Numerics

- The search starts from five points, which end at χ² 9.24–9.91. Each parameter is then held at seven values and the others are refitted, twice. The second pass, started from neighbouring points, lowered 20 of 42 points by at most 0.80 and the lowest χ² by 0.01. The 68% range is where a parameter's profile rises by 1, interpolated as a parabola.
- s_q and α are searched as the He II light and α. A first version searched s_q and α directly and stalled along the valley between them.
- Along a scan in κ, χ² at the fit resolution differs from χ² at the default resolution by up to 0.4, as the end of hydrogen reionization moves between redshift nodes. Fits within that of the lowest are equally good.
- The fits stop the background at z = 2.35, below the lowest measurement (new option `z_min`). The rates above it are identical to a full run. The best model was run again to z = 0 at full resolution, where the helium χ² is 0.4 for 6.
- He II islands of 10⁻⁷ comoving Mpc reproduce the fog's He II rate within 10⁻⁴ ([tests/test_helium_fit.py](tests/test_helium_fit.py)).
- The 103 fits took 36 minutes with four workers on a four-core Linux container, and the full-resolution models another 2.5. `--cache FILE` keeps each finished fit, so an interrupted run continues. Delete the file after any change to the solvers or the data.
- `python -m validation.verify_release` recomputes the residuals at the stored best fit (relative tolerance 10⁻⁶) and checks that no start or profile point has a lower χ².

## Limits

- **Quasar light at 13.6 eV.** The fit wants 7–33% of the light Kulkarni et al. count, or 0.9–4.3 × 10²⁴ erg s⁻¹ Hz⁻¹ Mpc⁻³ at z = 3. That is below their count of quasars brighter than M = −21 (8.0 × 10²⁴) and below Puchwein et al. 2019's emissivity (5.7 × 10²⁴). Quasars that keep part of their ionizing light, a spectrum that is not one power law, and measured H I rates that are too low could each explain it. The fit cannot tell them apart. [QUASAR_LIGHT.md](QUASAR_LIGHT.md) tests all three.
- **Mean and median.** Worseck et al.'s rates are medians over a patchy background. The model gives the mean, which is higher, most of all above z = 3. Dropping the rates above z = 3 leaves the result unchanged.
- **One spectrum.** All quasars share one index at all redshifts, from 13.6 eV to 1 keV.
- **Islands.** One radius for He II and one for H I, without partly ionized shells. Makan et al. see He II troughs from 30 to more than 100 comoving Mpc long, more than spheres of the fitted size can make. They change the background but not the ionized fractions.
- **Temperatures.** One parcel at the mean density, with two bounding histories. The He II rates themselves assume a gas temperature, which is why their systematic error is included.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.helium_fit_check --cache ../scratch/helium_fit.jsonl
    python -m unittest tests.test_helium_fit

## Sources

- Worseck, Davies, Hennawi & Prochaska 2019, ApJ 875, 111, doi:10.3847/1538-4357/ab0fa1, arXiv:1808.05247, Table 6 and Sects. 6.1–6.3: Γ_HeII (fitted), read from the arXiv source.
- Makan et al. 2022, ApJ 927, 175, doi:10.3847/1538-4357/ac524a, arXiv:2112.07691, Table 3: Γ_HeII (compared, and fitted in one variant). Their bin at z = 3.57–3.76 is marked unreliable by the authors and left out.
- Worseck, Prochaska, Hennawi & McQuinn 2016, ApJ 825, 144, arXiv:1405.7405, abstract: He II fraction and mean free path at z ≈ 3.4.
- Telfer, Zheng, Kriss & Davidsen 2002, ApJ 565, 773, arXiv:astro-ph/0109531; Shull, Stevans & Danforth 2012, ApJ 752, 162, arXiv:1204.3908; Stevans, Shull, Danforth & Tilton 2014, ApJ 794, 75, arXiv:1408.5900; Lusso et al. 2015, doi:10.1093/mnras/stv516, arXiv:1503.02075, abstracts: quasar spectral index.
- Khaire 2017, MNRAS 471, 255, arXiv:1702.03937, abstract: index inferred from the He II forest.
- Kulkarni, Worseck & Hennawi 2019, MNRAS 488, 1035, arXiv:1807.09774, and Puchwein et al. 2019, MNRAS 485, 47, arXiv:1801.04931, Eq. 16: quasar emissivities.
- The hydrogen data, with their sources, are in [SOURCE_FIT.md](SOURCE_FIT.md#sources), and the forest temperatures in [IGM.md](IGM.md).
