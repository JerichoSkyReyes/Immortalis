# Why the hydrogen rate changes with redshift in the wrong way

[Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [The later fit, drawn on the early-universe page](runs/EarlyUniverse.html#fit) · [Record](runs/rate_shape_check.json)

[QUASAR_LIGHT.md](QUASAR_LIGHT.md) fitted the hydrogen and helium Lyman-α forests with measured quasars, but one mismatch was left. Becker & Bolton 2013 measure how often hydrogen is ionized at seven redshifts between 2.4 and 4.75. With the error covariance they publish, the model's rate has the wrong shape with redshift (χ² 25 for 7 points). Since 22 December 2026 [validation/rate_shape_check.py](validation/rate_shape_check.py) tests the three inputs that could bend it: the gas that absorbs the light, the count of quasars and the escape fraction of galaxies. The results are recorded in [runs/rate_shape_check.json](runs/rate_shape_check.json).

**Update, 22 December 2026.** [GAS_CLOUDS.md](GAS_CLOUDS.md) goes further. With DESI's newer measurement of the Lyman-α absorption behind Becker & Bolton's rates, their shape fits (χ² 5.4 for 7), and leaving out the faintest quasars is no longer needed. Thin and thick clouds that evolve separately fit DESI's paths and the counted Lyman-limit systems together. A third group, in [SMALL_CLOUDS.md](SMALL_CLOUDS.md), also gets the number of small clouds right. The early-universe page now draws that last fit. The results below are unchanged.

**In short.** The mismatch is smaller but not gone: χ² 16.5 for 7 points, which chance alone would reach about 1 time in 48. Most of the gain comes from leaving out the faintest quasars, whose number is extrapolated. New DESI measurements show separately that the model had too little absorbing gas, by 56% at z = 3. Correcting that is required by the data but helps the shape only a little. A galaxy escape fraction that bends with redshift is not the answer. It would have to fall to 0.5–0.7% at z = 3, where 6% ± 1% is measured. The whole fit has χ² 36.7 for 55 points and seven parameters. Some data that were not fitted agree better than before, and others worse.

## What is new in the fit

The parameters and data are those of [QUASAR_LIGHT.md](QUASAR_LIGHT.md#what-is-fitted), with Becker & Bolton's covariance used throughout. Three things are added:

- **DESI's measured paths.** Gao et al. 2025 stacked the spectra of 12,595 quasars at z = 3.2–4.6 in 17 bins and measured how far light travels before the gas dims it by a factor e. They find a path that falls as (1 + z)^−4.03 with redshift, more slowly than (1 + z)^−5.4 in the earlier compilation. The 17 paths are now data.
- **Absorbers that can differ from the published ones.** The distribution of absorbers from Puchwein et al. 2019 (P19) is multiplied by 10^d ((1 + z)/4.5)^s at every column density. d and s are fitted (option `absorber_evolution` in [immortalis/uv_background.py](immortalis/uv_background.py)).
- **A bend in the galaxies' escape fraction**, exp(c x²) with x = ln((1 + z)/7), used in some variants (option `escape_curvature`).

**The model is measured the way DESI's spectra are.** A path in stacked spectra is not the local mean free path c/(H a) that this project reported before. The light starts above 912 Å and crosses gas that thins out on the way, so it gets further. For P19's absorbers the difference is 1.13 times at z = 4.5, 1.4 times at z = 3.2 and 2.5 times at z = 2.44. The check therefore computes the model's dimming at the wavelengths each stack covers, fits it with Gao et al.'s formula (their Eqs. 5 and 12) and takes the path from their Eq. 10. The result does not depend on the expansion rate. Their two quasar templates move all paths together by 5–9%, and that is treated as one shared error.

## Result

| Parameter | Best fit | 68% range | Quasar light fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.119 | 0.113–0.126 | 0.127 (0.120–0.133) |
| Its evolution κ | 2.68 | 2.32–3.00 | 2.21 (1.93–2.55) |
| Share of quasar light that escapes, s_q | 0.36 | 0.31–0.40 | 0.30 (0.24–0.35) |
| Quasar index α | 1.34 | 1.27–1.42 | 1.55 (1.44–1.64) |
| Radius of the hydrogen islands (comoving Mpc) | 1.11 | 0.49–1.68 | 1.26 (0.53–1.88) |
| Absorbers at z = 3.5, d | 0.134 (× 1.36) | 0.109–0.159 | 0 (as published) |
| Their evolution, s | −1.19 | −1.38 to −0.99 | 0 (as published) |

The quasars are now those that Kulkarni et al. 2019 count brighter than M = −21, instead of M = −18. χ² is 36.65 for 55 points. Becker & Bolton's seven rates take 16.5 of it, DESI's 17 paths 9.9, and the other 31 points 10.3.

### Which change does what

Each count was fitted with the published absorbers and with free ones. The entries are the χ² of Becker & Bolton's rates (7 points) and of the whole fit (55 points).

| Count of quasars | Published absorbers: rates | whole fit | Fitted absorbers: rates | whole fit |
|---|---|---|---|---|
| Kulkarni et al. 2019, M < −18 | 25.3 | 101.7 | 23.9 | 42.8 |
| Kulkarni et al. 2019, M < −21 | 18.4 | 96.9 | **16.5** | **36.7** |
| Shen et al. 2020, M < −18 | 14.8 | 101.5 | 15.7 | 45.2 |

- **The absorbers.** DESI's paths alone give χ² 67.6 for 17 points with P19's absorbers, which let light travel 1.45 times too far at z = 3.2 and 1.06 times at z = 4.5. No choice of quasars changes that. The fitted absorbers have 1.56 times P19's gas at z = 3, 1.20 at z = 4 and 0.97 at z = 5. The paths then fit (9.9), but the hydrogen rate's shape gains at most 2.
- **The count.** The three counts change differently between z = 3.2 and 2.4. The faint quasars that M < −18 adds are extrapolated below the measured luminosity functions, and they make the total light fall too slowly from z = 2.4 to 3.2. Shen et al.'s count gives the rates their best shape, but the fit pays for it with quasars that let 42% of their light out and have an index of 1.13. The measured values are 30% ± 7% and 1.62 ± 0.19, so it is worse overall.
- **What is left.** The model's rate is 0.57, 0.70, 0.74, 0.71, 0.67, 0.60 and 0.63 times Becker & Bolton's at z = 2.4, 2.8, 3.2, 3.6, 4.0, 4.4 and 4.75. In the quasar light fit the same ratios ran from 1.21 down to 0.72. The spread is smaller, but the model still peaks near z = 3.2 where the data do not. It also lies about a third below them on average. Their shared errors allow that at a cost of 1.5σ.

### Variants

Each is one fit from the best fit with one choice changed. "Rates" is the χ² of Becker & Bolton's seven points with their shared shift.

| Variant | Rates | Escape of galaxies at z = 3 | χ² (points) |
|---|---|---|---|
| Best fit | 16.5 | 0.027 | 36.7 (55) |
| Escape fraction with a bend | 15.4 | 0.021 | 35.7 (55) |
| The same, M < −18 | 16.1 | 0.007 | 34.3 (55) |
| The same, M < −18 and published absorbers | 11.2 | 0.005 | 88.7 (55) |
| Pahl et al. 2021's escape fraction (0.06 ± 0.01) as a datum | 17.8 | 0.040 | 43.6 (56) |
| The same with a bend | 17.5 | 0.050 | 41.3 (56) |
| DESI paths with the other quasar template | 17.0 | 0.026 | 36.4 (55) |
| Absorbers of Haardt & Madau 2012, scaled the same way | 18.1 | 0.034 | 37.8 (55) |
| Without Gaikwad et al. 2023's rates | 16.3 | 0.027 | 33.1 (43) |
| He II rates of Gaikwad et al. 2025 instead | 16.9 | 0.027 | 36.6 (53) |
| Radius of the He II islands free | 16.5 | 0.027 | 36.7 (55) |
| Galaxy spectral index 1 | 17.7 | 0.034 | 37.6 (55) |
| Galaxy spectral index 3 | 15.6 | 0.023 | 36.1 (55) |
| Becker & Bolton's errors treated as independent | 2.0 | 0.046 | 25.0 (55) |
| Gas slopes of Gaikwad et al. 2021 | 40.1 | 0.024 | 61.0 (55) |

- **A bend in the escape fraction** can take the place of the count. With it, the faint quasars fit as well (34.3). But then galaxies at z = 3 let out 0.7% of their ionizing light, against a measured 6% ± 1%. Where that measurement is used as a datum, the bend goes the other way and the rates do not improve.
- **The gas slope is the main uncertainty in the data.** Becker & Bolton turn the forest's absorption into a rate by assuming how the gas temperature changes with density (a slope of 1.4 ± 0.2). It dominates their systematic error. If the slopes that Gaikwad et al. 2021 measured are put in instead, using Becker & Bolton's own table of its effect, the mismatch grows (40). So a better-known temperature does not remove it either.
- **Nothing else matters much.** The template, the absorber model, the galaxies' spectrum and the choice of He II rates change the χ² of the rates by less than 2.

## Against data that were not fitted

| Check | Quasar light fit | This fit |
|---|---|---|
| Path, Lusso et al. 2018 (2, z = 2.09 and 2.44) | χ² 477 | 2.7 |
| Path, O'Meara et al. 2013 (z = 2.44) | +6.4σ | −2.5σ |
| Path, Fumagalli et al. 2013 (z = 3.0) | +1.1σ | −1.0σ |
| Path, Worseck et al. 2014 (3, z = 4.56–5.16) | χ² 1.5 | 3.2 |
| Path, Zhu et al. 2023 (4, z = 5.08–5.93) | 17.3 | 25.0 |
| Local mean free path, Prochaska et al. 2009 (7, z = 3.73–4.22) | 11.0 | 54.4 |
| λ_912, Gaikwad et al. 2023 (12, z = 4.9–6.0) | 5.1 | 9.7 |
| Lyman-limit systems, Crighton et al. 2019 (3 bins, z = 3.75–5.4) | 6.3 | 4.2 |
| Their number per unit redshift at z = 3: 1.46 ± 0.11 | 1.07 (−3.5σ) | 1.68 (+2.0σ) |
| Their evolution index: 1.70 ± 0.22 | 1.70 | 0.52 |
| Emissivity, Becker & Bolton 2013 (4) | 0.9 | 1.7 |
| Emissivity, Becker et al. 2021 (2) | 10.5 | 12.4 |
| Emissivity, Gaikwad et al. 2023 (12) | 5.2 | 10.4 |
| Γ_HI at z = 2.98, Shaw & Croft 2026: 1.38 (+0.85, −0.52) × 10⁻¹² s⁻¹ | 0.99 | 0.59 (−1.8σ) |
| Γ_HeII, Makan et al. 2022 (5) | 3.3 | 2.9 |
| Γ_HeII, Gaikwad et al. 2025 (5) | 7.3 | 6.7 |
| He II fraction at z = 3.16, the same: 0.60 (+0.12, −0.17) | 0.15 | 0.14 |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.037 | 0.027 |

- **Paths.** At z = 2.1–3.0 the published absorbers let light travel 1.3–3.7 times as far as measured, and the fit repairs that, although its absorbers were only fitted to paths at z = 3.2–4.6. The two measurements at z = 2.44 disagree with each other (140.7 ± 20.2 and 235.8 ± 40.3 Mpc). The model sides with the lower one.
- **Prochaska et al. 2009** measured longer paths at z = 3.7–4.2 than DESI, and the fit now misses them by 28% on average. Gao et al. took the same spectra and found why: the older analysis ignored how the Lyman-series absorption changes along the path, and it used the local definition of the mean free path. With both choices Gao et al. reproduce the older values. Their own choices give shorter paths. Any fit to DESI has to disagree with the 2009 numbers.
- **Clouds.** Lyman-limit systems are the thicker clouds, counted one by one in spectra. The published distribution has too few at z = 3 (3.5σ), which supports DESI's finding of more gas. The fit then has slightly too many there (2.0σ), and their number grows too slowly with redshift, with an index of 0.52 against a measured 1.70 ± 0.22. One power of 1 + z for all columns is too simple. Thin and thick clouds probably evolve differently.
- **After z = 5** the paths are twice as long as Zhu et al. measure (χ² 25 for 4), a little worse than before. DESI's bins end at z = 4.49, so the fitted evolution is extrapolated there.
- **Galaxies.** Cain et al. 2025 infer the escaping light of galaxies from the same kind of data with their own calculation. For galaxies brighter than M = −11 they find log f_esc ξ_ion = 24.47 (+0.09, −0.17) at z = 5 and 24.75 (+0.15, −0.28) at z = 6. This fit gives 24.05 and 24.19, lower by 2.5σ and 2.0σ. It stays below their upper limits at z = 2.5 and 4.
- **Gas temperature.** At z = 3 the gas reaches 12,900–18,600 K, up from 12,100–17,300 K, because the quasar spectrum is harder. The averages of Hiss et al. 2018 and Gaikwad et al. 2020 lie between the two bounding histories. The other three sets are cooler than both, by at least 2% (Gaikwad et al. 2021), 12% (Boera et al. 2019) and 20% (Walther et al. 2019).
- **Helium** still ends its reionization too early, at z = 3.07.

## Numerics

- The search starts from the covariance variant of the quasar light fit. Starts from the best fits of the other two counts end at χ² 36.70 and 36.74, against 36.65.
- The ranges come from 28 fits in which one of the seven parameters is held 1 or 2 standard errors away from its best value and the others are refitted. The 68% range is where χ² rises by 1, interpolated as a parabola. All ranges close.
- The radius of the He II islands is held at 4.1 comoving Mpc and the bend at zero. Freeing either changes χ² by less than 1.1.
- DESI's paths alone ask for d = 0.141 ± 0.027 and s = −1.23 ± 0.23 (χ² 9.8 for 17). The whole fit gives nearly the same values, so the paths fix the absorbers and nothing else pulls on them. With the other template they give 0.176 and −1.45.
- Gao et al.'s Fig. 11 draws paths for the absorber distributions of P19 and of Haardt & Madau 2012. The first is close to the one computed here. The second lies above P19's in their figure and below it here. This project's Haardt & Madau distribution agrees with the curve P19 draw for it within 3% ([UV_BACKGROUND.md](UV_BACKGROUND.md)). The difference was not resolved, and that distribution is used in one variant only.
- `path_at_depth_one` and the measured-path routine were checked against a separate numpy integration and against analytic cases ([tests/test_rate_shape.py](tests/test_rate_shape.py)).
- The 51 fits and four full-resolution models took about 25 minutes with four workers on a four-core Linux container. `--cache FILE` keeps each finished fit.
- `python -m validation.verify_release` recomputes the residuals at the stored best fit (relative tolerance 10⁻⁶) and checks that no start or profile point has a lower χ².

## Limits

- **The shape is still strained.** χ² 16.5 for 7 points is a 2% chance. What remains could be in the data (the gas slope), in the absorbers (thin and thick clouds that evolve differently) or in the single parcel of gas used here. This check does not tell them apart.
- **The choice of count rests on the shape itself.** M < −21 was picked because it fits best among three published counts. Faint quasars exist. The result says that the extrapolated number of them is too large at z ≈ 3, or that they let out less light than bright ones.
- **DESI's errors are statistical only.** Gao et al. note that quasars at z ≈ 3–3.5 are hard to tell from stars, which biased earlier surveys, and they treat their own sample as unbiased. Their six lowest-redshift bins, where the paths differ most from P19's, lie there.
- **One power of 1 + z** for absorbers at every column density, as the Lyman-limit systems above show.
- The other limits of [QUASAR_LIGHT.md](QUASAR_LIGHT.md#limits) apply, except the one on the hydrogen rate's shape.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.rate_shape_check --cache ../scratch/rate_shape.jsonl
    python -m unittest tests.test_rate_shape

## Sources

- Gao, Prochaska, Cai et al. 2025, ApJL, doi:10.3847/2041-8213/adb48f, arXiv:2411.15838: 17 paths (Table 1, fitted), the method (Eqs. 5, 10 and 12), earlier measurements (Table 3) and the reanalysis of the 2009 data (Sect. 4).
- Becker & Bolton 2013, doi:10.1093/mnras/stt1610, arXiv:1307.2259, Tables 1 and 2: rates, their covariance and the effect of the gas slope.
- Crighton et al. 2019, doi:10.1093/mnras/sty2762, arXiv:1810.10040, abstract and Table 4: Lyman-limit systems.
- Zhu et al. 2023, doi:10.3847/1538-4357/aceef4, arXiv:2308.04614: paths at z = 5.08–5.93 (abstract).
- Lusso et al. 2018, doi:10.3847/1538-4357/aac514; O'Meara et al. 2013, doi:10.1088/0004-637X/765/2/137; Fumagalli et al. 2013, doi:10.1088/0004-637X/775/1/78; Worseck et al. 2014, doi:10.1093/mnras/stu1827; Prochaska et al. 2009: paths, taken from the tables of Gao et al. and Worseck et al., not from the first three and the last paper themselves.
- Cain, D'Aloisio & Muñoz 2025, doi:10.1017/pasa.2025.10071, arXiv:2503.08778, abstract: ionizing output of galaxies.
- The other data are listed in [QUASAR_LIGHT.md](QUASAR_LIGHT.md#sources).
