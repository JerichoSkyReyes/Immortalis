# Why early ionizing light does not get far

[See it drawn](runs/EarlyUniverse.html#fit) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Measured paths](runs/early_universe/light_path_measured.csv) · [Record](runs/early_path_check.json)

About a billion years after the Big Bang, light that can ionize hydrogen got only a few megaparsecs away from a quasar before two thirds of it were gone. In [SMALL_CLOUDS.md](SMALL_CLOUDS.md) the model let it get up to twice as far. Those measurements were not in that fit, and almost nothing else in it says how many gas clouds there were so early. Since 25 December 2026 [validation/early_path_check.py](validation/early_path_check.py) puts the newest measurements of the path into the fit and tests what shortens it. The results are recorded in [runs/early_path_check.json](runs/early_path_check.json).

**In short.** In the last fit light got 1.3, 1.8 and 2.0 times as far as the newest measurements say at z = 5.08, 5.31 and 5.65, which is 2.0–2.6σ each. It now gets as far as measured at all four redshifts, within 0.6σ. For that the gas clouds must block more light above z = 4.5 than their later trend gives: 1.5 times as much at z = 5.3, with a 68% range of 1.3–1.7. Leaving that change out costs χ² 8.8 for one parameter, about 3σ. The change can be explained. The light fades toward earlier times, and gas in weaker light is more opaque. A published rule for this, put into the fit without any new parameter, does almost as well (χ² 0.4 higher). Neutral gas that survives longer does not help at z = 5.1–5.3. The results for galaxies, quasars and helium barely change. What stays open is when hydrogen reionization ended: at z = 5.69 in the fit, later according to other studies.

> **Update, 26 December 2026.** [PHOTON_COUNT.md](PHOTON_COUNT.md) takes up that last point. It lets neutral gas be ionized only by the photons that it absorbs, and the clouds follow the published rule instead of a free slope. χ² is 59.5 with one parameter fewer, 5% of space is neutral at z = 5.52 and the last goes at z = 4.96. The page draws a later fit, now that of [RATE_TEMPERATURE.md](RATE_TEMPERATURE.md). The numbers below are those of 25 December.

## What is new in the fit

The other data and parameters are those of [SMALL_CLOUDS.md](SMALL_CLOUDS.md#what-is-new-in-the-fit).

**Four measured paths.** Gaikwad et al. 2026 measured how far ionizing light gets from the 97 quasars of Zhu et al. 2023 again, with simulated spectra in which the last neutral gas is patchy. Their values are 10.06 (+1.69, −1.56), 6.48 (+1.92, −1.67), 4.56 (+1.73, −1.26) and 1.90 (+1.56, −1.34) proper Mpc at z = 5.08, 5.31, 5.65 and 5.93. They replace the path of Becker et al. 2021 at z = 6, which rests on some of the same quasars.

**The path as it is measured.** These papers take the average spectrum of many quasars between 850 and 912 Å and fit it with one constant opacity. The path is the distance at which 1/e of the light is left. The model's path is now found the same way, with the last islands of neutral gas in front of the quasar counted. At z = 5–5.5 this path is 7–11% longer than the local mean free path, because the gas thins out while the light travels.

**Newer limits on neutral gas.** Davies et al. 2025 give upper limits on the neutral share of space from dark stretches in quasar spectra: 0.030 ± 0.048, 0.095 ± 0.037, 0.191 ± 0.056 and 0.199 ± 0.087 at z = 5.48, 5.65, 5.83 and 6.04. They replace the two limits of McGreer et al. 2015, which use fewer spectra and share quasars with them. The newer limits leave room for more neutral gas. A limit counts only when the model is above it.

**Clouds that may change faster early on.** Above z = 4.5, where DESI's paths end, the number of clouds of every size is multiplied by ((1 + z)/5.5)^s. The slope s is the one new parameter. Zero means that the clouds keep the trend they have at later times. The option is called `absorber_late` in [immortalis/uv_background.py](immortalis/uv_background.py).

**Clouds that respond to the light.** Gas in the light of fewer photons keeps more neutral atoms and blocks more light. Becker et al. 2021 describe this with an opacity that goes as Γ^−ξ, where Γ is the rate at which hydrogen is ionized, and take ξ = 0.67 from an argument by Miralda-Escudé et al. 2000 and from simulations. In a separate fit the clouds above z = 4.5 follow this rule. More opaque clouds dim the light further, so the calculation is repeated until clouds and light agree. This version has no new parameter.

## Result

### What shortens the paths

One change was made at a time, and everything else was fitted again each time. χ² can be compared between rows with the same number of points.

| Fit | Path at z = 5.08 | 5.31 | 5.65 | 5.93 | Hydrogen reionization ends | χ² (points, parameters) |
|---|---|---|---|---|---|---|
| *Measured, proper Mpc* | *10.0 (+1.7, −1.6)* | *6.5 (+1.9, −1.7)* | *4.5 (+1.7, −1.3)* | *1.9 (+1.6, −1.3)* | | |
| Last fit, not fitted again | 13.5 | 11.4 | 8.9 | 1.7 | 5.71 | 78.9 (91) |
| Paths in the fit, older limits on neutral gas | 12.4 | 10.3 | 8.0 | 2.3 | 5.69 | 74.2 (89, 11) |
| Newer limits | 12.7 | 10.6 | 5.7 | 2.5 | 5.51 | 69.4 (91, 11) |
| Neutral gas as Spina et al. 2024 instead | 12.7 | 10.7 | 5.0 | 2.9 | 5.40 | 72.1 (88, 11) |
| Newer limits, clouds respond to the light | 11.4 | 8.6 | 4.7 | 2.0 | 5.62 | 61.0 (91, 11) |
| **Newer limits, clouds free above z = 4.5** | **10.2** | **7.6** | **5.0** | **2.2** | **5.69** | **60.6 (91, 12)** |
| Spina et al. 2024, clouds free above z = 4.5 | 10.8 | 8.2 | 4.4 | 2.9 | 5.42 | 65.4 (88, 12) |

- **Tuning what was there is not enough.** The other eleven numbers cannot bring the paths down without spoiling the rates and the counts.
- **Neutral gas that lasts longer** shortens the path at z = 5.65, where it still fills part of space. At z = 5.08 and 5.31 light still gets 1.6 and 2.2σ too far, even when the last neutral gas goes at z = 5.40.
- **More opaque clouds** bring all four paths to the measured values.

### Is that change what fading light should do?

Mean rate of hydrogen ionization inside the ionized gas, and the factor on the number of clouds:

| z | Path, proper Mpc | Γ, 10⁻¹² s⁻¹ | Factor the fit needs (68% range) | Factor for ξ = 0.67 and this light | Factor in the fit where clouds respond |
|---|---|---|---|---|---|
| 4.5 | 21.1 | 0.69 | 1 | 1 | 1 |
| 5.0 | 11.4 | 0.54 | 1.30 (1.20–1.41) | 1.18 | 1.15 |
| 5.3 | 7.7 | 0.45 | 1.50 (1.32–1.70) | 1.32 | 1.32 |
| 5.5 | 6.0 | 0.39 | 1.65 (1.41–1.92) | 1.47 | 1.57 |
| 5.7 | 4.7 | 0.26 | 1.81 (1.50–2.17) | 1.89 | 2.08 |
| 5.9 | 2.4 | 0.16 | 1.98 (1.60–2.43) | 2.67 | |

The rule asks for a little less than the best fit up to z = 5.5 and for more after it, where neutral islands take over and the clouds matter less. The measured paths cannot tell the two apart: χ² is 60.6 with the free slope and 61.0 with the rule, which has one parameter less. Half the power (ξ = 0.33) gives 65.3 and no response 69.4. So the paths ask for clouds that respond about as strongly as expected. They do not prove that this is the reason, because any other cause that makes clouds more common by the same amount would fit as well.

### Parameters

| Parameter | Best fit | 68% range | Last fit |
|---|---|---|---|
| Slope s of the clouds above z = 4.5 | 3.00 | 2.06–3.92 | 0 (fixed) |
| Escape fraction of galaxies at z = 6 | 0.135 | 0.124–0.148 | 0.134 (0.125–0.142) |
| Its evolution κ | 1.80 | 1.41–2.19 | 1.97 (1.66–2.35) |
| Share of quasar light that escapes, s_q | 0.33 | 0.29–0.37 | 0.32 (0.28–0.38) |
| Quasar index α | 1.28 | 1.16–1.40 | 1.29 (1.20–1.38) |
| Radius of the hydrogen islands (comoving Mpc) | 2.5 | 0.7–8.6 | 0.97 (0.39–1.85) |
| Small clouds at z = 3.5, d and s | 0.10, 0.11 | ± 0.04, ± 0.37 | 0.09, 0.06 |
| Middle clouds at z = 3.5, d and s | 0.15, −3.98 | ± 0.17, ± 1.37 | 0.08, −4.52 |
| Thick clouds at z = 3.5, d and s | 0.10, −0.38 | ± 0.04, ± 0.33 | 0.13, −0.08 |

The ranges of the slope and of κ come from fits with that parameter held. The others come from the curvature of χ² at the best fit and are less exact. Chance alone gives a χ² of 60.6 or more 94% of the time. The four paths take 0.5 of it, the clouds counted by size 25.7, DESI's paths 12.5, the counts of thick clouds 9.0 and the seven hydrogen rates 6.5.

### Variants

Each is one fit from the best fit with one choice changed.

| Variant | Slope s | Path at z = 5.31 | Hydrogen reionization ends | Escape of galaxies at z = 3 | χ² (points) |
|---|---|---|---|---|---|
| Best fit | 3.0 | 7.6 | 5.69 | 0.049 | 60.6 (91) |
| Zhu et al. 2023's paths, same quasars | 3.6 | 6.9 | 5.75 | 0.052 | 63.8 (91) |
| Gaikwad et al. 2026, uniform light in front of the quasars | 3.7 | 7.0 | 5.77 | 0.056 | 66.9 (91) |
| McGreer et al. 2015's limits on neutral gas | 3.0 | 7.6 | 5.75 | 0.050 | 60.7 (89) |
| Clouds free from z = 4.75 | 5.1 | 7.3 | 5.73 | 0.051 | 59.0 (91) |
| Clouds free from z = 5 | 8.2 | 7.9 | 5.76 | 0.052 | 61.4 (91) |
| Without the counts of thick clouds | 3.0 | 7.4 | 5.63 | 0.050 | 47.2 (80) |
| With Songaila & Cowie 2010's counts | 2.8 | 7.7 | 5.72 | 0.052 | 74.2 (96) |
| Clouds respond with half the power, no free slope | | 9.8 | 5.55 | 0.053 | 65.3 (91) |
| Shen et al. 2020's quasars | 2.9 | 7.7 | 5.64 | 0.050 | 67.5 (91) |
| Galaxy spectral index 1 | 3.0 | 7.7 | 5.78 | 0.064 | 63.3 (91) |
| Without Gaikwad et al. 2023's rates | 2.8 | 7.8 | 5.79 | 0.052 | 59.8 (79) |

Every variant with a free slope wants more opaque clouds early on. Where the change starts is not determined. A start at z = 4.75 fits slightly better than 4.5, with a steeper rise after it.

## Against data that were not fitted

| Check | Last fit | This fit |
|---|---|---|
| Path, Worseck et al. 2014 (3, z = 4.56–5.16): 22.6 ± 2.3, 15.3 ± 1.8, 10.5 ± 1.6 | χ² 1.8 | 2.6 (20.0, 13.7, 9.2) |
| Path at z = 6 from the older analyses of partly the same quasars: 0.76 (+0.66, −0.46), Becker et al. 2021, and 1.48 (+0.47, −0.52), Satyavolu et al. 2024 | | 1.87 (+1.7σ and +0.8σ) |
| Mean free path that Gaikwad et al. 2023 infer from the Lyman-α forest (12, z = 4.9–6.0) | χ² 9.2 | 1.4 |
| Clouds with an optical depth above 1 at z = 5.7, Songaila & Cowie 2010: 8.9 ± 3.5 | 3.4 (−1.6σ) | 5.4 (−1.0σ) |
| The same at z = 2.7–5.7 (5) | χ² 15.7 | 16.8 |
| Clouds with an optical depth of 0.5–2 at z = 2.2, O'Meara et al. 2013: 1.01 (+0.28, −0.33) | 1.07 | 1.04 |
| Mean Lyman-α absorption at z = 2.05–4.15 over DESI's | 0.88–1.06 | 0.88–1.09 |
| Lyman-limit systems at z = 3, Crighton et al. 2019's fit: 1.46 ± 0.11, index 1.70 ± 0.22 | 1.47, 1.46 | 1.44, 1.68 |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.044 (−1.6σ) | 0.049 (−1.1σ) |
| Emissivity, Becker & Bolton 2013 (4), Becker et al. 2021 (2), Gaikwad et al. 2023 (12) | χ² 0.7, 9.6, 3.1 | 0.6, 9.3, 2.5 |
| Neutral share of space at z = 5.6, Spina et al. 2024: 0.19 ± 0.07 | 0 (−2.7σ) | 0 (−2.7σ) |
| He II fraction at z = 3.16, Gaikwad et al. 2025: 0.60 (+0.12, −0.17) | 0.12 (−2.7σ) | 0.10 (−2.9σ) |

The quasars of Worseck et al. 2014 are the best independent test, and the fit passes it, although its paths there are now a little short. The mean free path of Gaikwad et al. 2023 comes from the same forest as twelve of the fitted rates, so its agreement is less of a test than it looks.

What is still wrong:

- **The end of hydrogen reionization.** The fit finishes at z = 5.69. Spina et al. 2024 find 19 ± 7% of space still neutral at z = 5.6, and Hashemi et al. 2026 find that a model in which reionization completes at z ≈ 5.3 fits best. Fitted to Spina et al.'s value instead of the newer limits, the model ends at z = 5.42 with 9% neutral gas at z = 5.6 (−1.5σ), and χ² is 65.4 for 88 points. The slope of the clouds is then 2.5, inside its range. So the result for the clouds does not depend on this, but the date does.
- **The last path.** At z ≈ 5.9–6 light gets 1.9–2.2 Mpc in the fit. That agrees with Gaikwad et al. 2026 (1.9) and Satyavolu et al. 2024, but is above the older values of 0.8.
- **The hydrogen rate** lies 17% below Becker & Bolton 2013's on average (21% in the last fit), but the gap now grows from 7% at z = 2.8 to 35% at z = 4.75. Their χ² is 6.5 for seven points (4.8 before).
- **Photons and recombinations.** At z = 5.3 the sources give off 13 times the photons that gas of average density at 20,000 K would need to stay ionized. Nearly all of them end in gas clouds, so the clouds must recombine that often. The reionization part of the model still assumes a factor of 3 for clumping. A larger factor would delay the end of reionization or need more light. Making both parts agree has not been done.
- **Helium** ends its reionization at z = 3.10, too early, as before.
- **Clouds at z < 1.8** are 1.4–2.2 times as common as counted, a little more than in the last fit. The factors are held constant below z = 1.56.
- **The gas** is slightly hotter. Boera et al. 2019's temperatures go from 2.8σ to 3.0σ.

## Numerics

- Three starts, one of them with a slope of 8 and one with islands of 5 comoving Mpc, end at χ² 60.56–60.61. A last search from the lowest point stays at 60.56. The fit to Spina et al.'s neutral gas has two valleys. From the best fit's neighbourhood it stops at 67.9, from a later end of reionization at 65.4, and the lower one is given.
- The model's mean transmission is computed at nine wavelengths between 850 and 912 Å. The fitted path agrees with the distance to an optical depth of one within 2% (a test). A free normalization, as the papers use, would change it by 1%.
- The clouds that respond to the light are found in four rounds, each going half of the way. The last round moves their number by 0.002 dex. A test repeats this from the stored fit.
- With the new options left out, every stored number of the earlier checks stays the same.
- The 29 fits and one full-resolution model took 25 minutes with four workers on a four-core Linux container (Python 3.13.18, numpy 2.5.5, scipy 1.18.1). `--cache FILE` keeps each finished fit.
- `python -m validation.verify_release` recomputes the residuals at the stored best fit (relative tolerance 10⁻⁶) and checks that no start or profile point has a lower χ².

## Limits

- **All clouds change alike above z = 4.5.** Feron et al. 2024 find in simulations that most of the opacity there comes from clouds below 10¹⁶–10¹⁷ cm⁻², which the model does not separate at these redshifts. No counts by size exist to test it.
- **The rule is a power law from simulations and an argument about clouds in balance with the light.** Feron et al. 2024 find ξ = 0.7–0.8, a little more than used here. Before z ≈ 5.7 the light is patchy, and one mean rate describes it badly.
- **Four paths come from one set of 97 quasars**, and their errors are treated as independent. The analyses of that set differ by up to a factor of 2.3 at z = 5.93.
- **The island radius is hardly determined** (0.7–8.6 comoving Mpc), and all islands have one size.
- The starting redshift of the change was chosen as the end of DESI's data, not fitted.
- The other limits of [SMALL_CLOUDS.md](SMALL_CLOUDS.md#limits) apply.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.early_path_check --cache ../scratch/early_path.jsonl
    python -m unittest tests.test_early_paths

## Sources

All but Miralda-Escudé et al. 2000 were read on arXiv, in the parts named.

- Gaikwad, Haehnelt, Bolton et al. 2026, arXiv:2612.02601, abstract and Sect. 5: paths with a patchy and with a uniform foreground. A preprint of this month without a journal reference yet.
- Zhu, Becker, Christenson et al. 2023, doi:10.3847/1538-4357/aceef4, arXiv:2308.04614: paths of the same quasars.
- Becker, D'Aloisio, Christenson et al. 2021, doi:10.1093/mnras/stab2696, arXiv:2103.16610, Sect. 3 and 4: the method, the rule with ξ = 0.67, and paths at z = 5.1 and 6.0.
- Satyavolu, Kulkarni, Keating & Haehnelt 2024, arXiv:2311.06344, abstract: path at z = 6.
- Davies et al. 2025, doi:10.1093/mnras/staf1862, arXiv:2510.25829, Table 3: limits on neutral gas.
- McGreer, Mesinger & D'Odorico 2015, doi:10.1093/mnras/stu2449, arXiv:1411.5375: the older limits.
- Spina et al. 2024, doi:10.1051/0004-6361/202450798, arXiv:2405.12273, abstract: neutral share at z = 5.6 and 5.9.
- Hashemi et al. 2026, arXiv:2611.37928, abstract: end of reionization.
- Feron et al. 2024, doi:10.1093/mnras/stae1636, arXiv:2406.19184: response of the opacity to the light in simulations.
- Miralda-Escudé, Haehnelt & Rees 2000, doi:10.1086/308330: the argument behind the rule, as cited by Becker et al. 2021.
- The other data are listed in [SMALL_CLOUDS.md](SMALL_CLOUDS.md#sources), [RATE_SHAPE.md](RATE_SHAPE.md#sources) and [UV_BACKGROUND.md](UV_BACKGROUND.md).
