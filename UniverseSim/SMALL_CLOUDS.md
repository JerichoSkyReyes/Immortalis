# How many small gas clouds there are

[See it drawn](runs/EarlyUniverse.html#fit) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Clouds by size](runs/early_universe/cloud_sizes.csv) · [Record](runs/small_cloud_check.json)

[GAS_CLOUDS.md](GAS_CLOUDS.md) let thin and thick gas clouds change separately. That fitted the paths of ionizing light and the counts of thick clouds, but it had 2.3 times too many small clouds at z = 2.1 and too few of about 10¹⁷ hydrogen atoms per cm². Since 22 December 2026 [validation/small_cloud_check.py](validation/small_cloud_check.py) fits the clouds counted by size as well, with one more group of clouds. The results are recorded in [runs/small_cloud_check.json](runs/small_cloud_check.json).

**In short.** The number of small clouds is now right within 30% at z = 2.1 and within 10% at z = 2.5–3.4. Three groups of clouds are needed: small, middle and thick. The middle ones, which stop about half of the ionizing light that hits them, are 4.3 times as common at z = 2.4 as in the published distribution. The whole fit has χ² 62.4 for 86 points and eleven parameters, where two groups give 103.2. Two tests that were not fitted come out well: the number of half-opaque clouds seen by Hubble and the average Lyman-α absorption seen by DESI. The other results barely move, so the earlier conclusions about galaxies, quasars and helium do not depend on the small clouds. The price is that the middle clouds must become rarer toward earlier times while all others become more common. None of the surveys used here counts them by size at those times, and one older survey disagrees there.

> **Update, 23 December 2026.** [EARLY_CLOUDS.md](EARLY_CLOUDS.md) tests that last point. The middle clouds did not multiply like the others, but they need not have been rarer: a steady number of about one half-opaque cloud per unit redshift fits almost as well (χ² 2.6 higher here). The older survey counts more clouds than the model with any law for the middle ones, so it does not contradict their drop. The other results stay the same.

> **Update, 25 December 2026.** [EARLY_PATHS.md](EARLY_PATHS.md) takes the measured paths after z = 5 into the fit. They fit once the clouds block more light above z = 4.5, as they should when the light gets weaker. The page draws a later fit, now that of [RATE_TEMPERATURE.md](RATE_TEMPERATURE.md). The numbers below are those of 22 December.

## What is new in the fit

The parameters, the data and Becker & Bolton 2013's rates with DESI's absorption are those of [GAS_CLOUDS.md](GAS_CLOUDS.md#what-is-new-in-the-fit). Two things change.

**Three groups of clouds.** The distribution of absorbers of Puchwein et al. 2019 (P19) is multiplied by 10^d ((1 + z)/4.5)^s. There is one pair (d, s) for small clouds up to a column density of 10¹⁶ cm⁻², one for clouds at 10¹⁷ and one for thick clouds above 10¹⁸. Between these points d and s change linearly with the logarithm of the column density. The option `absorber_evolution` in [immortalis/uv_background.py](immortalis/uv_background.py) now takes any number of such points. The two older forms give the same numbers as before, bit for bit.

**Clouds counted by size.** Twenty numbers join the fit. They replace the two opacities of thin clouds, which had been added up from the same lines.

| Survey | Redshift | Column densities, cm⁻² | Points |
|---|---|---|---|
| Rudie et al. 2013 | 2.37 | 10^14.1–10^17.2 | 10 bins |
| Kim et al. 2013 | 2.30 | 10^15.1–10^18.0 | 6 bins |
| Kim et al. 2021 | 2.12, 2.52, 2.98, 3.38 | 10¹⁴–10¹⁷ | number of lines at each |

Bins of Kim et al. 2013 below 10¹⁵ are left out because many of its quasars are also in Kim et al. 2021, whose numbers are mostly lines of that size. Lines below 10¹⁴ blend with each other. In P19 they hold 3% of the opacity at 912 Å.

## Result

| Parameter | Best fit | 68% range | Gas cloud fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.134 | 0.125–0.142 | 0.131 (0.125–0.140) |
| Its evolution κ | 1.97 | 1.66–2.35 | 2.01 (1.70–2.36) |
| Share of quasar light that escapes, s_q | 0.32 | 0.28–0.38 | 0.31 (0.27–0.37) |
| Quasar index α | 1.29 | 1.20–1.38 | 1.25 (1.17–1.33) |
| Radius of the hydrogen islands (comoving Mpc) | 0.97 | 0.39–1.85 | 1.27 (below 1.80) |
| Small clouds at z = 3.5, d | 0.090 (× 1.23) | 0.051–0.122 | 0.089 (0.054–0.121), all thin ones |
| Their evolution, s | 0.06 | −0.27 to 0.33 | −1.64 (−1.91 to −1.36), all thin ones |
| Middle clouds at z = 3.5, d | 0.083 (× 1.21) | −0.07 to 0.22 | |
| Their evolution, s | −4.52 | −5.66 to −3.48 | |
| Thick clouds at z = 3.5, d | 0.129 (× 1.35) | 0.095–0.161 | 0.129 (0.097–0.160) |
| Their evolution, s | −0.08 | −0.36 to 0.20 | −0.08 (−0.37 to 0.24) |

χ² is 62.4 for 86 points. The 20 numbers of clouds by size take 26.2 of it, DESI's 17 paths 13.0, the 11 counts of thick clouds 7.5, the seven rates 4.8 and the other 31 points 10.9. Chance alone gives a χ² this high or higher 85% of the time. For two groups it is 2.5%.

**Small and thick clouds** need the same correction at all times: 1.20–1.25 times P19's number for the small ones and 1.31–1.39 times for the thick ones. P19's evolution is right for both. **Middle clouds** need 6.5 times P19's number at z = 2.1, 4.3 at z = 2.4, 2.1 at z = 3, 0.8 at z = 4 and 0.3 at z = 5.

### Clouds by size at z = 2.3–2.4

Number of clouds over that of the published distribution. The earlier fit had 1.9–2.0 times in every row but the last two of Kim et al. 2013 (1.88 and 1.55).

| Column density, cm⁻² | Rudie et al. 2013 | This fit | | Column density, cm⁻² | Kim et al. 2013 | This fit |
|---|---|---|---|---|---|---|
| 10^14.08–14.28 | 1.24 (+0.09, −0.11) | 1.21 | | 10^15.06–15.50 | 1.15 (+0.17, −0.13) | 1.21 |
| 10^14.28–14.50 | 1.34 (+0.13, −0.12) | 1.21 | | 10^15.50–16.00 | 0.60 (+0.19, −0.12) | 1.21 |
| 10^14.50–14.73 | 1.44 (+0.14, −0.13) | 1.21 | | 10^16.00–16.50 | 0.90 (+0.43, −0.22) | 1.64 |
| 10^14.73–15.00 | 1.26 (+0.15, −0.14) | 1.21 | | 10^16.50–17.00 | 2.38 (+1.22, −0.58) | 3.32 |
| 10^15.00–15.28 | 0.98 (+0.14, −0.15) | 1.21 | | 10^17.00–17.50 | 4.70 (+3.28, −1.37) | 3.85 |
| 10^15.28–15.60 | 1.08 (+0.19, −0.18) | 1.21 | | 10^17.50–18.00 | 2.38 (+3.60, −1.19) | 2.04 |
| 10^15.60–15.94 | 1.23 (+0.25, −0.23) | 1.21 | | | | |
| 10^15.94–16.32 | 1.31 (+0.30, −0.32) | 1.41 | | | | |
| 10^16.32–16.73 | 1.69 (+0.49, −0.52) | 2.34 | | | | |
| 10^16.73–17.20 | 4.22 (+1.22, −1.23) | 3.80 | | | | |

Lines of 10¹⁴–10¹⁷ cm⁻² per unit redshift, Kim et al. 2021:

| Redshift | Measured | Published (P19) | Gas cloud fit | This fit |
|---|---|---|---|---|
| 2.12 | 50 | 52 | 116 | 65 (+2.2σ) |
| 2.52 | 100 | 73 | 134 | 90 (−1.1σ) |
| 2.98 | 135 | 104 | 156 | 128 (−0.5σ) |
| 3.38 | 162 | 136 | 175 | 167 (+0.2σ) |

Their number grows with an index of 2.8 in the fit (measured 3.33 ± 0.64, earlier fit 1.2).

### How many groups the clouds need

The absorber data alone can be fitted without any radiation: 17 paths, 11 counts and 20 numbers of clouds by size, 48 points in all.

| Groups | Free numbers | χ² |
|---|---|---|
| Two, changing over at 10¹⁷–10¹⁸ | 4 | 87.6 |
| Three: 10¹⁶, 10¹⁷, 10¹⁸ | 6 | **46.7** |
| Three: 10¹⁶, 10^16.8, 10¹⁸ | 6 | 50.5 |
| Three: 10¹⁶, 10¹⁷, 10^18.5 | 6 | 46.1 |
| Three: 10¹⁵, 10¹⁷, 10¹⁸ | 6 | 67.7 |
| Four: 10¹⁵, 10¹⁶, 10¹⁷, 10¹⁸ | 8 | 37.6 |

A third group is needed. With 0.07 dex of extra error on every number of the surveys it still is (33.2, against 66.2 for two groups). A fourth group lowers χ² by another 9.1, but its numbers are then hardly determined (d = −0.29 ± 1.27 at 10¹⁶), so it was not used. It hints that the rise toward 10¹⁷ starts later and is steeper than a straight line from 10¹⁶, as the two low bins of Kim et al. 2013 at 10^15.5–10^16.5 suggest.

### Variants

Each is one fit from the best fit with one choice changed. "Rates" is the χ² of Becker & Bolton's seven points with their shared shift.

| Variant | Rates | Middle clouds: d, s | Escape of galaxies at z = 3 | χ² (points) |
|---|---|---|---|---|
| Best fit | 4.8 | 0.08, −4.5 | 0.044 | 62.4 (86) |
| Two groups | 4.4 | | 0.048 | 103.2 (86) |
| Points at 10¹⁶, 10^16.8 and 10¹⁸ | 5.2 | 0.04, −4.3 | 0.041 | 66.4 (86) |
| Points at 10¹⁶, 10¹⁷ and 10^18.5 | 5.3 | 0.09, −4.4 | 0.041 | 62.0 (86) |
| 0.07 dex more error on the clouds by size | 5.2 | 0.18, −4.1 | 0.041 | 49.0 (86) |
| Without the clouds by size | 5.4 | 0.55, −3.4 | 0.043 | 31.3 (66) |
| Without the counts of thick clouds | 4.2 | 0.05, −4.1 | 0.043 | 49.8 (75) |
| With Songaila & Cowie 2010's counts | 5.8 | 0.10, −4.5 | 0.043 | 75.5 (91) |
| Without DESI's paths | 6.1 | −0.15, −5.9 | 0.041 | 47.3 (69) |
| DESI paths with the other quasar template | 5.2 | 0.16, −4.2 | 0.041 | 66.1 (86) |
| Absorbers of Haardt & Madau 2012 instead of P19 | 4.8 | 0.64, −3.8 | 0.044 | 60.4 (86) |
| Kulkarni et al. 2019, M < −18 | 8.0 | 0.10, −4.3 | 0.035 | 63.1 (86) |
| Shen et al. 2020 | 3.9 | 0.09, −4.5 | 0.044 | 69.2 (86) |
| Pahl et al. 2021's escape fraction (0.06 ± 0.01) as a datum | 4.4 | 0.08, −4.5 | 0.050 | 63.7 (87) |
| Galaxy spectral index 1 | 6.3 | 0.09, −4.4 | 0.056 | 63.3 (86) |
| Galaxy spectral index 3 | 3.9 | 0.09, −4.5 | 0.040 | 61.5 (86) |
| Without Gaikwad et al. 2023's rates | 3.6 | 0.09, −4.4 | 0.054 | 56.7 (74) |
| He II rates of Gaikwad et al. 2025 instead | 5.0 | 0.09, −4.5 | 0.042 | 61.6 (84) |
| Radius of the He II islands free | 4.8 | 0.08, −4.5 | 0.044 | 62.4 (86) |
| Model's own gas temperature, first history | 7.0 | 0.12, −4.2 | 0.043 | 64.1 (86) |
| Model's own gas temperature, second history | 13.7 | 0.12, −4.1 | 0.043 | 71.4 (86) |

- **Every variant wants middle clouds that become rarer toward earlier times.** It does so without DESI's paths, without the thick counts and even without the clouds by size. In that last case the paths and the thick counts ask for more middle clouds and fewer small ones (3.6 and 0.7 times P19's number at z = 3.5), so they point the same way as the line counts without having seen them.
- **The published distribution matters little.** Starting from Haardt & Madau 2012, which has another shape between 10¹⁵ and 10^17.5, gives the same quality of fit and the same sources.
- **The sources do not change.** The escape fractions, the share of quasar light and the quasar index stay inside their earlier ranges in the best fit.

## Against data that were not fitted

First the clouds. "Published" is P19's distribution without any factor.

| Check | Published | Gas cloud fit | This fit |
|---|---|---|---|
| Clouds with an optical depth of 0.5–2 at z = 2.2, from O'Meara et al. 2013's Hubble counts: 1.01 (+0.28, −0.33) | 0.24 (−2.3σ) | 0.48 (−1.6σ) | 1.07 (+0.2σ) |
| Mean Lyman-α absorption at z = 2.05–4.15, model over DESI's (Turner et al. 2024) | 0.72–0.86 | 0.84–1.66 | 0.88–1.06 |
| The same with lines of 28 km/s instead of 24 | 0.77–0.92 | 0.90–1.78 | 0.95–1.14 |
| Clouds with an optical depth above 1 at z = 2.7–5.7, Songaila & Cowie 2010 (5) | χ² 35.0 | 14.7 | 15.7 |
| Lines of 10^13.5–10^14.5 cm⁻², Kim et al. 2021 (4): 110, 174, 186, 251 | 80, 112, 160, 209 | 178, 206, 240, 269 | 96, 136, 195, 257 |
| Slope of the distribution at 10^13.5–10¹⁶, the same, z = 2.1–3.4: 1.73, 1.69, 1.55, 1.60 | 1.60 | 1.60 | 1.60 |
| log f(N, X) at z = 4.4 and 10¹⁴, 10¹⁶, 10¹⁸, inferred by Crighton et al. 2019: −12.30, −15.87, −18.94 | −12.44, −15.64, −19.54 | −12.48, −15.68, −19.42 | −12.35, −15.55, −19.42 |
| Lyman-limit systems at z = 3, Crighton et al. 2019's fit: 1.46 ± 0.11, index 1.70 ± 0.22 | 1.07, 1.70 | 1.46, 1.57 | 1.47, 1.46 |
| Lyman-limit systems at z = 0.9, 1.2 and 1.8: 0.37 ± 0.10, 0.52 ± 0.14, 0.69 ± 0.15 | 0.50, 0.51, 0.59 | 0.71, 0.73, 0.84 | 0.75, 0.77, 0.88 |

- **The half-opaque clouds** are the best independent test of the middle group. O'Meara et al. 2013 counted clouds above an optical depth of 0.5, 1 and 2 in the same spectra. The last count is in the fit. The difference of the first and the last is not.
- **The mean absorption** tests the small clouds at every redshift from 2 to 4. It is computed from the number of clouds and the width of their lines, taken as 24 km/s (Prochaska et al. 2014) or 28 km/s (the median of Kim et al. 2013), with the clouds at random places. The earlier fit went from 0.84 to 1.66 times DESI's values because its small clouds hardly changed in number. In this one the ratio stays nearly constant. DESI's absorption also enters the hydrogen rates of the fit, but not the number of clouds.

Then the light.

| Check | Gas cloud fit | This fit |
|---|---|---|
| Path, Lusso et al. 2018 (2, z = 2.09 and 2.44) | χ² 2.0 | 2.0 |
| Path, O'Meara et al. 2013 (z = 2.44) | −1.7σ | −2.0σ |
| Path, Fumagalli et al. 2013 (z = 3.0) | −0.8σ | −0.8σ |
| Path, Worseck et al. 2014 (3, z = 4.56–5.16) | 3.5 | 1.8 |
| Path, Zhu et al. 2023 (4, z = 5.08–5.93) | 27.3 | 18.2 |
| λ_912, Gaikwad et al. 2023 (12, z = 4.9–6.0) | 11.3 | 9.2 |
| Emissivity, Becker & Bolton 2013 (4), Becker et al. 2021 (2), Gaikwad et al. 2023 (12) | 0.8, 10.0, 3.9 | 0.7, 9.6, 3.1 |
| Γ_HI at z = 2.98, Shaw & Croft 2026: 1.38 (+0.85, −0.52) × 10⁻¹² s⁻¹ | 0.77 (−1.2σ) | 0.79 (−1.1σ) |
| Γ_HeII, Makan et al. 2022 (5) and Gaikwad et al. 2025 (5) | 1.6, 4.2 | 2.6, 6.3 |
| He II fraction at z = 3.16, Gaikwad et al. 2025: 0.60 (+0.12, −0.17) | 0.08 | 0.12 (−2.7σ) |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.042 (−1.8σ) | 0.044 (−1.6σ) |

What is still wrong:

- **The middle clouds at early times.** In the fit a line of sight crosses 1.7 clouds of 10^16.7–10^17.3 cm⁻² per unit redshift at z = 2.1 and only 1.0 at z = 4.4, while all other clouds become more common. Nothing measured says so directly, and [a later test](EARLY_CLOUDS.md) shows that a steady number is allowed. Songaila & Cowie 2010 count clouds above an optical depth of 1 and find 3.8 ± 0.6 at z = 4.0 and 4.0 ± 0.7 at z = 4.4, where the fit has 2.3 and 2.5. Putting these five counts into the fit raises χ² by 13.1 and leaves the middle clouds as they are. The thick ones become a little more common (d = 0.165), and the five counts still have χ² 11.0.
- **Kim et al. 2013 find fewer clouds of 10^15.5–10^16.5 cm⁻²** than the fit, by factors of 2.0 and 1.8 (2.5σ and 1.6σ). Rudie et al. 2013 do not. The surveys disagree there.
- **The weakest lines** at z = 2.5 are 22% too few (−4.8σ with the small published error). They lie partly below the fitted range and hold almost none of the opacity at 912 Å.
- **Paths after z = 5** are closer than before but still too long. At z = 5.31 light gets 10.5 Mpc where Zhu et al. 2023 measure 5.4 (+1.5, −1.4), 3.4σ.
- **The hydrogen rate** lies 21% below Becker & Bolton's, one standard deviation of their common error.
- **Helium** ends its reionization at z = 3.08. At z = 3.16 the fit has 12% He II where 60% is inferred.
- **Lyman-limit systems at z = 0.9** are twice as common as measured. The factors are held constant below z = 1.56, so this tests P19's evolution more than the fit.

## Numerics

- Four starts end at χ² 62.44–62.61. One of them began with the middle clouds equal to the small ones. A last search from the lowest point stays at 62.44.
- The ranges come from 44 fits in which one of the eleven parameters is held 1 or 2 standard errors away from its best value and the others are refitted. All ranges close.
- The radius of the He II islands is held at 4.1 comoving Mpc and the bend in the escape fraction at zero. Freeing the first changes nothing.
- With two groups and without the clouds by size, the check gives the χ² of every data set in [runs/gas_cloud_check.json](runs/gas_cloud_check.json) again. A test repeats this.
- The number of half-opaque clouds is a difference of two counts that share systems. Its error is √(σ₁² − σ₂²), as for the difference of two nested Poisson counts.
- The equivalent width behind the mean absorption uses the Voigt profile with the exact oscillator strength of hydrogen. A test compares it with the known limits of weak and saturated lines.
- The 69 fits and one full-resolution model took 28 minutes with four workers on a four-core Linux container. `--cache FILE` keeps each finished fit.
- `python -m validation.verify_release` recomputes the residuals at the stored best fit (relative tolerance 10⁻⁶) and checks that no start or profile point has a lower χ².

## Limits

- **The shape between the groups is assumed.** Straight lines between three points are the simplest form that fits, not a measured curve. The sharp peak at 10¹⁷ cm⁻² in the chart comes from this choice.
- **The surveys' errors are statistical.** Lines above about 10^15.5 cm⁻² are saturated in Lyman-α and need the higher lines of the series, and clouds that overlap can be counted as one. The variant with 0.07 dex more error covers a part of this. It moves the small clouds to 1.12 times P19's number at z = 3.5, and every parameter stays inside its range.
- **Clouds by size are measured at z = 2.3–2.4 only**, and the number of lines up to z = 3.4. After that the paths, the thick counts and the smooth form decide.
- **The mean absorption ignores clustering** and uses one line width for all clouds.
- The other limits of [GAS_CLOUDS.md](GAS_CLOUDS.md#limits) apply, except the one on a single factor for thin clouds.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.small_cloud_check --cache ../scratch/small_cloud.jsonl
    python -m unittest tests.test_small_clouds

## Sources

All were read on arXiv, in the parts named.

- Rudie, Steidel, Shapley & Pettini 2013, doi:10.1088/0004-637X/769/2/146, arXiv:1304.6719, and Kim, Partl, Carswell & Müller 2013, doi:10.1051/0004-6361/201220042, arXiv:1302.6622 (also Sect. 5: line widths): column density distributions, with the values as listed by Prochaska, Madau, O'Meara & Fumagalli 2014, doi:10.1093/mnras/stt2218, arXiv:1310.0052, Table 1 (also Fig. 2: line widths).
- Kim, Wakker, Nasir et al. 2021, doi:10.1093/mnras/staa3844, arXiv:2012.05861, Tables 6–8: numbers of lines and slopes.
- O'Meara, Prochaska, Worseck, Chen & Madau 2013, doi:10.1088/0004-637X/765/2/137, arXiv:1204.3093, Table 5: counts above three optical depths.
- Songaila & Cowie 2010, doi:10.1088/0004-637X/721/2/1448, arXiv:1007.3262, Table 3: clouds above an optical depth of 1.
- Crighton, Prochaska, Murphy et al. 2019, doi:10.1093/mnras/sty2762, arXiv:1810.10040, abstract and Tables 4 and 6: counts and the inferred distribution.
- Turner, Martini, Karaçaylı et al. 2024, doi:10.3847/1538-4357/ad8239, arXiv:2405.06743, Table 3: DESI's optical depths.
- The other data are listed in [GAS_CLOUDS.md](GAS_CLOUDS.md#sources), [RATE_SHAPE.md](RATE_SHAPE.md#sources) and [QUASAR_LIGHT.md](QUASAR_LIGHT.md#sources).
