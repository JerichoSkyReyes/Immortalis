# Why the forests want so little quasar light

[Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Record](runs/quasar_light_check.json) · [The latest fit of this kind](GAS_CLOUDS.md)

[HELIUM_FIT.md](HELIUM_FIT.md) fitted the hydrogen and helium Lyman-α forests together, but only with 7–33% of the quasar light at 13.6 eV that Kulkarni et al. 2019 count, and with a harder spectrum than quasars show. Since 22 December 2026 [validation/quasar_light_check.py](validation/quasar_light_check.py) puts measured properties of quasars into the same fit and asks which of them remove the mismatch. The results are recorded in [runs/quasar_light_check.json](runs/quasar_light_check.json).

**In short.** The mismatch goes away in either of two ways, each resting on a published measurement. If 30% of quasars' ionizing light escapes, as Iwata et al. 2021 measure, both forests fit (χ² 9.87 for 38 points) with quasars that have the spectrum seen in composites: an index of 1.55, with a 68% range of 1.44–1.64. If instead there are as few quasars as Shen et al. 2020 count, both forests fit nearly as well (χ² 10.7 for 37) with all of their light escaping. The forests fix only the product of the two. What fails is the combination used so far, Kulkarni et al.'s count with everything escaping (χ² 30.7). The gas at z = 2–4 also cools to temperatures near the measured ones. Three things still do not fit: helium reionization ends earlier than Gaikwad et al. 2025 infer, the escape fraction of galaxies at z = 3 falls below its measured value, and the hydrogen rate has the wrong shape with redshift once the published error covariance is used.

## The assumption behind the count

Kulkarni et al. count quasars by their light at 1450 Å and turn it into ionizing light with an average quasar spectrum. They assume that all of the ionizing light leaves the host galaxy (their Sect. 5.1). Shen et al. 2020 assume the same, and call it favourable to quasars. Four groups have measured it directly, from the light below 912 Å that reaches us:

| Measurement | Quasars | Share of ionizing light that escapes |
|---|---|---|
| Iwata et al. 2021 | 38 at z = 3.3–3.6, M₁₄₅₀ = −26 to −20 | 0.303 ± 0.072 |
| Romano et al. 2019 | bright, z = 3.6–4.6 | at least 0.49, with a scatter of 0.36 |
| Grazian et al. 2018 | 16 at z = 3.6–4.2, M₁₄₅₀ = −25.1 to −23.3 | 0.74 |
| Cristiani et al. 2016 | 1,669 bright, z = 3.6–4.0 | 0.75, or 0.82 with a broken spectrum |

They disagree by more than a factor of two. Part of the difference is method. Grazian et al. and Romano et al. compare light just below the 912 Å edge with light just above it, and Cristiani et al. extrapolate each quasar's own observed continuum. Iwata et al. compare it with light at 1450 Å and an average spectrum, so anything lost between 1450 and 912 Å, for example to dust, also counts as not escaping. They name the difference in method as a possible reason. They also reach the faintest quasars of the four and find no trend with brightness. Their value depends on the assumed spectrum: other published slopes give 0.25 or 0.40. The quantity they measure is the ratio of ionizing light to light at 1450 Å, 0.182 ± 0.043 after correction for the gas in between, and that is what is fitted here.

## What is fitted

The parameters and the 36 data points are those of [HELIUM_FIT.md](HELIUM_FIT.md#what-is-fitted). The factor s_q on the quasar light now has a meaning: the share of ionizing light that escapes, equal at all energies above 13.6 eV. Two measurements are added:

- **Iwata et al.'s flux ratio**, 0.182 ± 0.043. The model's ratio is s_q (912/1450)^0.61 (912/798)^−α. The index 0.61 between 1450 and 912 Å is the one Kulkarni et al. use, and 798 Å is the wavelength at which Iwata et al.'s intrinsic ratio of 0.601 lies on the same spectrum.
- **The spectral index of quasar composites**, 1.62 ± 0.19. This is the mean and the scatter of three independent samples: 1.76 (Telfer et al. 2002), 1.41 (Stevans et al. 2014) and 1.70 (Lusso et al. 2015).

## Result

| Parameter | Best fit | 68% range | Helium fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.127 | 0.120–0.133 | 0.134 (0.123–0.140) |
| Its evolution κ | 2.21 | 1.93–2.55 | 1.83 (1.61–2.34) |
| Share of quasar light, s_q | 0.30 | 0.24–0.35 | 0.115 (0.073–0.33) |
| Quasar index α | 1.55 | 1.44–1.64 | 1.04 (0.83–1.57) |
| Radius of the hydrogen islands (comoving Mpc) | 1.26 | 0.53–1.88 | 1.26 (0.74–2.0) |

χ² is 9.87 for 38 points and six parameters. The helium fit had 9.05 for 36, so the two new measurements cost 0.8 together. Their own pulls are 0.06σ and 0.39σ. The rest of the χ² is spread as before: 2.8 for Becker & Bolton's seven H I rates, 2.7 for Gaikwad et al.'s twelve and 0.9 for the nine He II rates and limits.

Each new measurement predicts the other. With the composite index as the only addition, the fit gives a share of 0.30. With Iwata et al.'s ratio as the only addition, it gives an index of 1.54. The helium fit had moved to α = 1.04 along a [valley](HELIUM_FIT.md#what-the-data-fix-and-what-they-leave-open) in which fewer quasars with a harder spectrum do the same work as more quasars with a softer one. Between α = 1.0 and 1.5 the χ² changes by less than 1 along it, so the forests alone do not fix the position. Either measurement does.

## Fewer quasars instead of less escape

Another reading is that the counts are too high. Shen et al. 2020 combined many surveys, from infrared to X-rays, and arrive at 4.0 × 10²⁴ erg s⁻¹ Hz⁻¹ Mpc⁻³ at 912 Å and z = 3. That is 31% of Kulkarni et al.'s 1.29 × 10²⁵, with the same limit of M = −18 and the same spectrum down to 912 Å. They attribute the gap to a less steep faint end. Kulkarni et al. caution that their light down to M = −18 rests on extrapolation. Faint quasars are not the whole difference, because Shen et al.'s total is also half of the 8.0 × 10²⁴ that Kulkarni et al. count from quasars brighter than M = −21 alone. Each count was fitted with three escape fractions, holding the share fixed and keeping the composite index as a datum:

| Count | 30% escapes | 75% escapes | All escapes |
|---|---|---|---|
| Kulkarni et al. 2019, M < −18 | **9.87** (α 1.55) | 20.4 (1.97) | 30.7 (2.11) |
| Kulkarni et al. 2019, M < −21 | 12.0 (1.35) | 12.7 (1.78) | 17.0 (1.91) |
| Shen et al. 2020, M < −18 | 20.7 (1.04) | **10.9** (1.47) | **10.7** (1.61) |

The entries are χ² for 37 points, with the fitted index in brackets. What the forests fix is the product, the ionizing light that actually leaves quasars: 3–4 × 10²⁴ erg s⁻¹ Hz⁻¹ Mpc⁻³ at z = 3 in the three best cells. Many quasars that keep 70% of their light and fewer quasars that keep little of it do about equally well. Not both at once: Shen et al.'s count with 30% escaping is too little light (20.7). The combination this project had used, Kulkarni et al.'s full count with everything escaping, is the one that fails (χ² higher by 21).

The two readings can be told apart outside the forest. The first needs a mean escape fraction near 0.3, as Iwata et al. find. The second needs 0.75 or more, as Cristiani et al. and Grazian et al. find for brighter quasars, and Shen et al.'s smaller number of quasars.

## Variants

Each is one fit from the best fit with one choice changed. "Free" means without the two new measurements.

| Variant | s_q | α | κ | χ² (points) |
|---|---|---|---|---|
| Measured quasars (this fit) | 0.30 | 1.55 | 2.21 | 9.87 (38) |
| Iwata et al.'s ratio only | 0.30 | 1.54 | 2.19 | 9.71 (37) |
| Composite index only | 0.30 | 1.55 | 2.21 | 9.87 (37) |
| Break at 500 Å, all light escapes | 1, fixed | 1.62 / 2.35 | 3.10 | 28.6 (36) |
| Break at 500 Å, 30% escapes | 0.30, fixed | 1.62 / 1.51 | 2.18 | 9.67 (36) |
| Break at 500 Å, free share | 0.25 | 1.62 / 1.36 | 2.04 | 9.48 (36) |
| Red spectrum of index 4.8 below the break, free share | 0.53 | 4.8 / 0.56 | 2.09 | 12.5 (36) |
| With Shaw & Croft 2026's H I rate | 0.30 | 1.55 | 2.21 | 10.3 (39) |
| The same, free | 0.115 | 1.04 | 1.83 | 9.83 (37) |
| Covariant H I errors | 0.24 | 1.48 | 2.75 | 33.9 (38) |
| The same, free | 0.17 | 1.28 | 2.23 | 32.5 (36) |
| He II rates of Makan et al. 2022 | 0.29 | 1.54 | 2.03 | 13.0 (36) |
| He II rates of Gaikwad et al. 2025 | 0.29 | 1.62 | 2.14 | 10.8 (36) |
| The same, free | 0.070 | 0.92 | 1.72 | 9.98 (34) |

- **A spectrum with a break does not replace the escape fraction.** Composites end near 500 Å, so light at higher energies could follow another slope. If all of the counted light escapes, no slope above the break fits (χ² 28.6), because the hydrogen rate at z = 2.4–4.75 depends on the light below it. With 30% escaping, the fitted slope above the break is 1.51, so the forests see no break.
- **A redder spectrum helps less.** Cai & Wang 2023 argue that bright quasars at z ≈ 2 have an index of 4.8 ± 0.7 once quasars that GALEX missed are counted. With that slope down to 500 Å the fit still wants only 53% of the light, and it needs a slope of 0.56 beyond, much harder than any composite.
- **Other He II rates give the same answer.** Three analyses of the helium forest give shares of 0.29–0.30 and indices of 1.54–1.62.
- **The H I errors matter.** Becker & Bolton 2013 publish a covariance between their seven rates. This project had treated the errors as independent. With the covariance, and their systematic error as one shift of all seven, those rates give χ² 25 for 7 whatever the quasars do. The model's rate is then right on average but has the wrong shape with redshift. The share and the index move little, to 0.24 and 1.48, while κ rises to 2.75. The mismatch in shape is real and was hidden before (see [Limits](#limits)).

## Against data that were not fitted

All models here ran at full resolution. "Shen, all escapes" is the last cell of the grid above.

| Check (points) | Helium fit | Measured quasars | Shen, all escapes |
|---|---|---|---|
| Γ_HeII, Makan et al. 2022 (5) | χ² 2.7 | 3.3 | 2.9 |
| Γ_HeII, Gaikwad et al. 2025 (5) | 7.2 | 7.3 | 6.1 |
| Mean free path at 228 Å, Gaikwad et al. 2025 (5) | 7.8 | 5.4 | 4.7 |
| Emissivity at 228 Å, Gaikwad et al. 2025 (5) | 21.2 | 7.3 | 7.4 |
| Emissivity, Becker & Bolton 2013 (4) | 0.9 | 0.9 | 0.8 |
| Emissivity, Becker et al. 2021 (2) | 9.5 | 10.5 | 10.4 |
| Emissivity, Gaikwad et al. 2023 (12) | 2.9 | 5.2 | 4.9 |
| λ_912, Worseck et al. 2014 (12) | 14.1 | 14.1 | 14.1 |
| λ_912, Gaikwad et al. 2023 (12) | 5.5 | 5.1 | 5.8 |
| Neutral fractions, set B (6) | 8.1 | 7.6 | 7.4 |
| Γ_HI at z = 2.976, Shaw & Croft 2026: 1.38 (+0.85, −0.52) × 10⁻¹² s⁻¹ | 0.90 | 0.99 | 0.97 |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.048 | 0.037 | 0.037 |
| He II fraction at z = 3.16, Gaikwad et al. 2025: 0.60 (+0.12, −0.17) | 0.03 | 0.15 | 0.32 |
| He II fraction at z = 3.42, the same: above 0.67 | 0.34 | 0.42 | 0.56 |
| Mean free path at 228 Å, z = 3.42, the same: below 2.1 (comoving Mpc/h) | 1.9 | 4.5 | 7.2 |

- **Gas temperature.** This was the second puzzle of the helium fit, and it eases. As there, two one-parcel histories bound the gas. Mean ratios model / data, with χ²:

  | Set | Helium fit | Measured quasars | Shen, all escapes |
  |---|---|---|---|
  | Hiss et al. 2018 (8, z = 2.0–3.4) | 1.06–1.19 (16–45) | 0.76–0.99 (80–11) | 0.70–0.95 (111–13) |
  | Gaikwad et al. 2021 (10, z = 2.0–3.8) | 1.31–1.46 (103–223) | 0.96–1.22 (20–51) | 0.90–1.16 (32–24) |
  | Walther et al. 2019 (16, z = 1.8–5.4) | 1.44–1.70 (201–366) | 1.15–1.48 (35–183) | 1.11–1.43 (25–178) |
  | Boera et al. 2019 (3, z = 4.2–5.0) | 1.11–1.49 (2–20) | 1.11–1.39 (2–12) | 1.16–1.36 (3–10) |
  | Gaikwad et al. 2020 (3, z = 5.4–5.8) | 0.60–1.12 (16–2) | 0.61–1.10 (16–1) | 0.63–1.10 (14–1) |

  At z = 3 the gas reaches 12,100–17,300 K instead of 18,000–20,700 K. The temperatures of both Gaikwad et al. sets lie between the two histories on average. Those of Hiss et al. lie within 1% of the hotter one, and Walther et al.'s and Boera et al.'s gas is still cooler than both. The χ² values stay large, because one parcel cannot follow the spread of temperatures.
- **When helium reionization ended.** The model completes it at z = 3.04 with measured quasars and at z = 2.92 with Shen et al.'s count. Gaikwad et al. 2025 find most helium still singly ionized at z = 3.16, and that the process was not finished before z ≈ 2.74. The model is 2.6σ from their fraction at z = 3.16 with measured quasars and 1.6σ with Shen et al.'s count, whose light rises more steeply toward low redshift. This is the clearest difference between the two readings, and it favours the second. In both, the model ionizes helium too early.
- **The mean free path of helium-ionizing light.** HELIUM_FIT.md reported a conflict with the 50 comoving Mpc that Worseck et al. 2016 inferred at z ≈ 3.4. Gaikwad et al. 2025 measure less than 2.1 comoving Mpc/h there, from the same kind of spectra. The conflict has changed sign: these models are now too long by factors of 2–3, again because helium is ionized too early.
- **Galaxies.** More ionizing light from quasars leaves less for galaxies at z = 3. Their escape fraction falls to 0.037, 2.3σ below the 0.06 ± 0.01 that Pahl et al. 2021 measure. Theirs is for bright galaxies and the model's is an average down to M = −13, so the two need not agree.

## Numerics

- The search starts from the helium fit and from its valley point at α = 1.7. The two starts end at χ² 10.00 and 9.90. Five parameters were then held at seven values each while the others were refitted, twice, as in [HELIUM_FIT.md](HELIUM_FIT.md#numerics). The lowest χ² is 9.875. The 68% range is where a profile rises by 1, interpolated as a parabola. The radius of the He II islands was fitted (4 comoving Mpc) but not profiled.
- The light above 54.4 eV stays fixed: s_q 4^−α / α is 0.41 of the published sources' at the best fit and 0.40–0.42 in the ten profile points within 1 of the lowest χ².
- The break is one continuous spectrum in the solver (options `quasar_break_ev` and `quasar_alpha_high`). With equal slopes on both sides it reproduces the single power law to 10⁻⁹, and it keeps the exact photon number ([tests/test_quasar_light.py](tests/test_quasar_light.py)).
- The 95 fits and five full-resolution models took 32 minutes with four workers on a four-core Linux container.
- `python -m validation.verify_release` recomputes the residuals at the stored best fit (relative tolerance 10⁻⁶) and checks that no start or profile point has a lower χ².

## Limits

- **Escape or counts.** The forests cannot separate the two. That needs more direct measurements of ionizing light from quasars fainter than M = −23, where the two published values differ (0.30 and 0.74), measured against the light at 1450 Å that the counts start from, and counts of faint quasars at z = 3–4.
- **The shape of the hydrogen rate.** The model is 17–21% above Becker & Bolton at z = 2.8–3.2 and 24–28% below them at z = 4.4–4.75. With independent errors that is unremarkable (χ² 2.8 for 7). With their covariance, in which neighbouring rates move together, it is not (χ² 25). Changing the amount of quasar light or its spectrum does not repair it. A galaxy escape fraction that is not a single power of 1 + z, or absorbers that change more slowly, might. *(Later on 22 December 2026: [RATE_SHAPE.md](RATE_SHAPE.md) tested these. The absorbers of the published model are too thin at z ≈ 3, and the count of quasars matters after all, because the three counts change differently with redshift. This report had only compared the counts with independent errors. Still later that day [GAS_CLOUDS.md](GAS_CLOUDS.md) found that most of the mismatch came from an older measurement of the forest's absorption.)*
- **One escape fraction.** The share is the same for all quasars, redshifts and energies. Gas that absorbs light at 13.6 eV absorbs much less at 54.4 eV, so light that leaks through thin gas would come out harder than assumed here. Light that escapes through holes would not.
- **Iwata et al.'s correction.** Their ratio includes a correction for absorption between the galaxies, which rests on a model of the same gas that this fit describes. No attempt was made to make the two consistent.
- **The composites end near 500 Å.** Their index is extended to 1 keV, except in the variants with a break.
- **Mean and median**, **one spectrum**, **islands** and **temperatures** as in [HELIUM_FIT.md](HELIUM_FIT.md#limits).
- Shaw & Croft 2026 is a preprint. Romano et al. 2019 give a lower limit. Vanden Berk et al. 2020, whose steeper spectrum Iwata et al. quote, was not read.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.quasar_light_check --cache ../scratch/quasar_light.jsonl
    python -m unittest tests.test_quasar_light

## Sources

- Iwata et al. 2021, MNRAS, doi:10.1093/mnras/stab2742, arXiv:2109.10138, Table 4 and Sect. 3.5: ionizing to 1450 Å flux ratio and escape fraction (fitted).
- Cristiani et al. 2016, MNRAS, doi:10.1093/mnras/stw1810, arXiv:1603.09351; Grazian et al. 2018, A&A, doi:10.1051/0004-6361/201732385, arXiv:1802.01953; Romano et al. 2019, A&A, doi:10.1051/0004-6361/201935550, arXiv:1910.02775: escape fractions of bright quasars.
- Kulkarni, Worseck & Hennawi 2019, doi:10.1093/mnras/stz1493, arXiv:1807.09774, Sect. 5.1, and Shen et al. 2020, doi:10.1093/mnras/staa1381, arXiv:2001.02696, Eq. 25: quasar emissivities.
- Telfer et al. 2002, Stevans et al. 2014 and Lusso et al. 2015: composite spectra, as listed in [HELIUM_FIT.md](HELIUM_FIT.md#sources) (abstracts).
- Cai & Wang 2023, arXiv:2309.01541: ionizing spectrum of bright quasars at z ≈ 2, corrected for quasars that GALEX missed.
- Becker & Bolton 2013, doi:10.1093/mnras/stt1610, arXiv:1307.2259, Tables 1 and 2: errors of Γ_HI and their covariance.
- Gaikwad, Davies & Haehnelt 2025, JCAP, doi:10.1088/1475-7516/2025/09/057, arXiv:2503.04893, Table 2: Γ_HeII, mean free path, emissivity at 228 Å and He II fraction (compared, and fitted in two variants).
- Shaw & Croft 2026, arXiv:2611.04316, a preprint, Sects. 7.2 and 8.5: Γ_HI at z = 2.976 from the proximity effect in DESI DR1 (compared, and fitted in two variants).
- The other data are listed in [HELIUM_FIT.md](HELIUM_FIT.md#sources) and [SOURCE_FIT.md](SOURCE_FIT.md#sources).
