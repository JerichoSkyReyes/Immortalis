# Thin and thick gas clouds, and the hydrogen rate worked out again

[See it drawn](runs/EarlyUniverse.html#fit) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Curves](runs/early_universe/forest_fit.csv) · [Record](runs/gas_cloud_check.json)

[RATE_SHAPE.md](RATE_SHAPE.md) left two problems. Its gas clouds matched DESI's measured paths of ionizing light only by growing too slowly in number with redshift, and the hydrogen ionization rates of Becker & Bolton 2013 (BB13) still had another shape than the model's (χ² 16.5 for 7 points). Since 22 December 2026 [validation/gas_cloud_check.py](validation/gas_cloud_check.py) lets thin and thick clouds change separately, fits them to DESI's paths and to counted clouds together, and works BB13's rates out again from newer inputs. The results are recorded in [runs/gas_cloud_check.json](runs/gas_cloud_check.json).

**In short.** Both problems are solved, for different reasons. With a factor each for thin and thick clouds, the paths and the counts fit together, and the thick clouds grow as counted (index 1.57, measured 1.70 ± 0.22). The shape of the hydrogen rate was mostly in the data. BB13 used an older measurement of how much light hydrogen absorbs. With DESI's newer one the seven rates fit (χ² 5.4), and a third measurement from the Keck telescope, which was not used, agrees with DESI's and not with the older one. The whole fit has χ² 35.6 for 68 points and nine parameters. The model still lies 23% below the rates, within their common error. The numbers of the thinnest clouds, the paths after z = 5 and the end of helium reionization are still wrong.

**Update, 22 December 2026.** [SMALL_CLOUDS.md](SMALL_CLOUDS.md) goes further. With a third group for clouds of about 10¹⁷ cm⁻² the small clouds fit their counts, too, and the results for the sources hardly change. The early-universe page now draws that fit. The results below are unchanged.

**Update, 29 December 2026.** Below, the rates at z = 4.4 and 4.75 still rest on Becker et al. 2013's absorption, because DESI's ends at z = 4.2. [RATE_GAP.md](RATE_GAP.md) replaces it above z = 4.5 and lowers the measured rate at z = 4.75 by 22%. [RATE_TEMPERATURE.md](RATE_TEMPERATURE.md) then works both out again for one gas temperature shared with the rates at z = 5–6, and [GAS_MIX.md](GAS_MIX.md) for the gas of the model's own reionization.

## What is new in the fit

The parameters and data are those of [RATE_SHAPE.md](RATE_SHAPE.md#what-is-new-in-the-fit), without the bend in the escape fraction. Three things change.

**Two groups of clouds.** The distribution of absorbers of Puchwein et al. 2019 (P19) is multiplied by 10^d ((1 + z)/4.5)^s with one pair (d, s) below a column density of 10¹⁷ cm⁻² and another above 10¹⁸ cm⁻². In between the logarithm of the factor changes linearly (option `absorber_evolution` with four numbers in [immortalis/uv_background.py](immortalis/uv_background.py)). A cloud of 10^17.2 cm⁻² dims light at 912 Å by a factor e.

**Counted clouds as data.** Thirteen numbers join the 55 points of the earlier fit:

- 11 counts of Lyman-limit systems, clouds with an optical depth above 2 at 912 Å: O'Meara et al. 2013 with Ribaudo et al. 2011 (z = 2.2), Fumagalli et al. 2013 (2.8), Prochaska et al. 2010 (six bins, 3.35–4.23) and Crighton et al. 2019 (three bins, 4.1–5.1). Prochaska et al. quote a systematic error of 10–20%. It is treated as one shared error of 15%.
- 2 measurements of the opacity of thin clouds, added up from single lines: Rudie et al. 2013 at z = 2.37 (0.0039 ± 0.0005 per proper Mpc for 10^13.5–10^17.2 cm⁻²) and Kim et al. 2013 at z = 2.30.

**BB13's rates with newer inputs.** BB13 turn the mean absorption of the Lyman-α forest into an ionization rate, given the temperature of the gas. They publish how the rate scales with each input (their Appendix A), so both can be replaced:

- *Absorption.* BB13 used Becker et al. 2013. Turner et al. 2024 measured it again in DESI spectra at z = 2–4.2. Their values move the five rates below z = 4.2 by −0.030, +0.036, +0.069, +0.066 and +0.036 dex. The two rates above are unchanged. BB13's covariance is taken apart into absorption, temperature and cosmology, whose sizes they give, and the first part is replaced by DESI's.
- *Temperature.* BB13 used measured temperatures and an assumed slope with density of 1.4 ± 0.2. The model's own gas can be put in instead, for the two histories that bound it. The gas depends on the fit and the fit on the rates, so both are repeated until the rates move by less than 0.004 dex.

The main fit uses DESI's absorption and BB13's temperatures. The model's own temperatures are a variant, because neither history matches all measured temperatures.

## Result

| Parameter | Best fit | 68% range | Hydrogen rate fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.131 | 0.125–0.140 | 0.119 (0.113–0.126) |
| Its evolution κ | 2.01 | 1.70–2.36 | 2.68 (2.32–3.00) |
| Share of quasar light that escapes, s_q | 0.31 | 0.27–0.37 | 0.36 (0.31–0.40) |
| Quasar index α | 1.25 | 1.17–1.33 | 1.34 (1.27–1.42) |
| Radius of the hydrogen islands (comoving Mpc) | 1.27 | below 1.80 | 1.11 (0.49–1.68) |
| Thin clouds at z = 3.5, d | 0.089 (× 1.23) | 0.054–0.121 | 0.134 (0.109–0.159), all clouds |
| Their evolution, s | −1.64 | −1.91 to −1.36 | −1.19 (−1.38 to −0.99), all clouds |
| Thick clouds at z = 3.5, d | 0.129 (× 1.35) | 0.097–0.160 | |
| Their evolution, s | −0.08 | −0.37 to 0.24 | |

χ² is 35.60 for 68 points. BB13's rates take 5.4 of it, DESI's 17 paths 11.5, the 11 counts 6.8, and the other 33 points 11.9. The quasars are those that Kulkarni et al. 2019 count brighter than M = −21.

### Which change does what

| Clouds | Absorption behind the rates | Rates (7) | Counts (11) | Whole fit (68) |
|---|---|---|---|---|
| As published | Becker et al. 2013 | 18.9 | 16.0 | 129.9 |
| One factor | Becker et al. 2013 | 16.8 | 16.9 | 56.6 |
| Two factors | Becker et al. 2013 | 17.0 | 6.7 | 45.6 |
| One factor | DESI | 4.7 | 16.8 | 45.4 |
| Two factors | DESI | **5.4** | **6.8** | **35.6** |

The two changes do not depend on each other. The second factor repairs the counts and does nothing for the rates. DESI's absorption repairs the rates and does nothing for the counts.

- **The clouds without any light.** Fitted alone to the paths, the counts and the thin opacity (30 points), one factor gives χ² 29.9 and two give 18.1. Where the change-over lies does not matter: 18.5 for 10^16.5–10^17.5 cm⁻² and 17.9 for 10^18–10^19.5.
- **Thin clouds** need 1.94 times P19's number at z = 2.4, 1.49 at z = 3, 1.03 at z = 4 and 0.77 at z = 5. **Thick clouds** need 1.32–1.38 times P19's number at every redshift. P19's own evolution is therefore right for the thick ones and too fast for the thin ones. Thin clouds make 56% of the opacity at z = 2.4 and 51% at z = 5.
- **The rates.** The model is 0.81, 0.84, 0.82, 0.78, 0.76, 0.71 and 0.70 times the seven values. That is nearly one common factor. BB13's common systematic error covers it at a cost of 1.1σ. With their published values the same model gives ratios from 0.70 to 0.96 with a peak at z = 3.2, and χ² 18.2.
- **It is the values, not the errors.** DESI's values with BB13's own errors give χ² 5.9.

### Which absorption is right

The result rests on DESI's absorption, so a third measurement was compared with both. Gaikwad et al. 2021 measured the mean transmission in 103 high-resolution Keck spectra, without metal lines and damped absorbers. It was used in no fit here. At the nine redshifts from 2.2 to 3.8 where all three exist, with the Keck errors taken as independent:

| Compared with Keck | χ² (9 points) | Largest difference |
|---|---|---|
| DESI, Turner et al. 2024 | 3.6 | −1.1σ at z = 3.2 |
| Becker et al. 2013 | 15.3 | −2.4σ at z = 3.2 |

The Keck errors are dominated by the placement of the unabsorbed level, which neighbouring redshifts share, so these χ² are a guide and not a strict test. The older set absorbs more at z = 2.8–3.8 and less at z = 2.2–2.4 than both newer ones. That is the shape that no model could fit in [RATE_SHAPE.md](RATE_SHAPE.md).

### The model's own temperatures

| Gas temperature behind the rates | Becker et al. 2013's absorption: rates | whole fit | DESI's absorption: rates | whole fit |
|---|---|---|---|---|
| Measured (Becker et al. 2011, slope 1.4) | 17.0 | 45.6 | 5.4 | 35.6 |
| Model, gas ionized by the first sources | 21.5 | 49.9 | 6.1 | 34.6 |
| Model, gas ionized as the volume finishes | 29.7 | 59.2 | 10.1 | 38.2 |

The cooler history moves the rates by −0.04 to +0.05 dex and fits as well as the measured temperatures. The hotter one lowers them by 0.02–0.11 dex. Against the best fit above that removes most of the common offset (ratios 0.85–1.08) but bends the shape again (χ² 15.8). After refitting, χ² is 10.1, which chance alone reaches 18% of the time. The temperatures were therefore not the cause of the mismatch, which answers the question of the last report.

### Variants

Each is one fit from the best fit with one choice changed. "Rates" is the χ² of the seven points with their shared shift.

| Variant | Rates | Escape of galaxies at z = 3 | χ² (points) |
|---|---|---|---|
| Best fit | 5.4 | 0.042 | 35.6 (68) |
| Change-over at 10^16.5–10^17.5 cm⁻² | 5.6 | 0.041 | 36.3 (68) |
| Change-over at 10^18–10^19.5 cm⁻² | 5.7 | 0.041 | 35.8 (68) |
| Without the opacity of thin clouds | 5.4 | 0.043 | 35.4 (66) |
| Without the counts | 4.9 | 0.042 | 25.6 (57) |
| Without DESI's paths | 3.5 | 0.040 | 20.8 (51) |
| DESI paths with the other quasar template | 5.4 | 0.042 | 39.1 (68) |
| Absorbers of Haardt & Madau 2012, scaled the same way | 6.2 | 0.037 | 37.2 (68) |
| Kulkarni et al. 2019, M < −18 | 8.5 | 0.032 | 37.6 (68) |
| Shen et al. 2020 | 3.8 | 0.044 | 42.3 (68) |
| Pahl et al. 2021's escape fraction (0.06 ± 0.01) as a datum | 4.4 | 0.051 | 37.4 (69) |
| The same with a bend | 3.5 | 0.049 | 36.8 (69) |
| Without Gaikwad et al. 2023's rates | 3.6 | 0.049 | 30.2 (56) |
| He II rates of Gaikwad et al. 2025 instead | 5.3 | 0.042 | 34.0 (66) |
| Radius of the He II islands free | 5.4 | 0.043 | 35.6 (68) |
| Galaxy spectral index 1 | 7.6 | 0.050 | 37.6 (68) |
| Galaxy spectral index 3 | 4.1 | 0.038 | 34.3 (68) |

- **The faint quasars are back.** RATE_SHAPE.md left out the extrapolated quasars fainter than M = −21 because the rates' shape disfavoured them. With DESI's absorption both counts fit (37.6 against 35.6). The earlier conclusion about faint quasars rested on the older absorption and no longer holds.
- **The measured escape fraction of galaxies fits.** With Pahl et al. 2021's 0.06 ± 0.01 as a datum the fit gives 0.051 and χ² rises by 1.8. In the hydrogen rate fit the same datum cost 6.9.
- **Paths and counts agree.** Without the counts, the paths give thick clouds that evolve with s = −0.76 instead of −0.08. Without the paths, the thin clouds are free to fall much faster (s = −2.95). Each set alone leaves one group loose, and together they fix both.

## Against data that were not fitted

| Check | Hydrogen rate fit | This fit |
|---|---|---|
| Lyman-limit systems per unit redshift at z = 3, Crighton et al. 2019's fit: 1.46 ± 0.11 | 1.68 (+2.0σ) | 1.46 |
| Their evolution index: 1.70 ± 0.22 | 0.52 | 1.57 |
| Clouds with an optical depth above 0.5 at z = 2.2, O'Meara et al. 2013: 1.97 (+0.36, −0.44) | 2.01 | 1.53 (−1.0σ) |
| Lyman-limit systems at z = 0.9, 1.2 and 1.8: 0.37 ± 0.10, 0.52 ± 0.14, 0.69 ± 0.15 | 1.33, 1.36, 1.44 | 0.71, 0.73, 0.84 |
| Lines of 10¹⁴–10¹⁷ cm⁻² at z = 2.1, 2.5, 3.0 and 3.4, Kim et al. 2021: 50, 100, 135 and 162 | 109, 133, 163, 191 | 116, 134, 156, 175 |
| Path, Lusso et al. 2018 (2, z = 2.09 and 2.44) | χ² 2.7 | 2.0 |
| Path, O'Meara et al. 2013 (z = 2.44) | −2.5σ | −1.7σ |
| Path, Fumagalli et al. 2013 (z = 3.0) | −1.0σ | −0.8σ |
| Path, Worseck et al. 2014 (3, z = 4.56–5.16) | 3.2 | 3.5 |
| Path, Zhu et al. 2023 (4, z = 5.08–5.93) | 25.0 | 27.3 |
| λ_912, Gaikwad et al. 2023 (12, z = 4.9–6.0) | 9.7 | 11.3 |
| Emissivity, Becker & Bolton 2013 (4) | 1.7 | 0.8 |
| Emissivity, Becker et al. 2021 (2) | 12.4 | 10.0 |
| Emissivity, Gaikwad et al. 2023 (12) | 10.4 | 3.9 |
| Γ_HI at z = 2.98, Shaw & Croft 2026: 1.38 (+0.85, −0.52) × 10⁻¹² s⁻¹ | 0.59 (−1.8σ) | 0.77 (−1.2σ) |
| Γ_HeII, Makan et al. 2022 (5) | 2.9 | 1.6 |
| Γ_HeII, Gaikwad et al. 2025 (5) | 6.7 | 4.2 |
| He II fraction at z = 3.16, the same: 0.60 (+0.12, −0.17) | 0.14 | 0.08 |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.027 | 0.042 (−1.8σ) |

Most of these improve, among them the emissivities, both later sets of He II rates and the escape fraction of galaxies. What is still wrong:

- **The thinnest clouds.** At z = 2.1 the model has 2.3 times as many lines of 10¹⁴–10¹⁷ cm⁻² as Kim et al. 2021 count. P19's own numbers match them there (1.04 times). In the fit their number grows with an index of 1.2, where 3.33 ± 0.64 is measured and P19 has 2.9. The bins of the distribution at z = 2.3–2.4 show why. The model has 1.4–3.4 times too many clouds of 10^14.5–10^16.5 cm⁻² and 2.2–2.5 times too few of 10^16.7–10^17.5 cm⁻². The total opacity fits because the two errors cancel. The gas that P19 lacks at z = 2–3 must therefore sit in clouds just below the Lyman limit, not in the smallest ones.
- **Paths after z = 5** are too long. At z = 5.31 light gets 11.6 Mpc where Zhu et al. 2023 measure 5.4 (+1.5, −1.4), 4.2σ. After DESI's last bin (z = 4.49) only two counts in the fit constrain the clouds.
- **Helium** ends its reionization at z = 3.11, slightly earlier than before, and leaves 8% He II at z = 3.16 where 60% is inferred.
- **Galaxies.** Cain et al. 2025 infer log f_esc ξ_ion = 24.47 (+0.09, −0.17) at z = 5 and 24.75 (+0.15, −0.28) at z = 6. The fit gives 24.13 and 24.24, lower by 2.0σ and 1.8σ.
- **Gas temperature.** At z = 3 the two histories reach 13,200 and 19,000 K. The averages of Hiss et al. 2018 and Gaikwad et al. 2020 lie between them. Both histories are hotter than the other three sets, by at least 5% (Gaikwad et al. 2021), 13% (Boera et al. 2019) and 24% (Walther et al. 2019). The harder quasar spectrum heats the gas more than in the hydrogen rate fit, so the hotter history misses Hiss et al. 2018 (χ² 17.2 for 8, from 11.2) and Boera et al. 2019 (15.0 for 3, from 12.3) by more than before.

## Numerics

- Four starts, among them the best fits of the variants with the model's own gas, end at χ² 35.61–35.83. A last search from the lowest point gives 35.60.
- The ranges come from 36 fits in which one of the nine parameters is held 1 or 2 standard errors away from its best value and the others are refitted. All ranges close except the lower side of the hydrogen islands' radius, where 0.40 comoving Mpc raises χ² by only 0.7.
- The radius of the He II islands is held at 4.1 comoving Mpc and the bend at zero. Freeing the first changes χ² by 0.01.
- The parts of BB13's covariance were checked against their Table 1. The temperature part, rebuilt from Becker et al. 2011's errors, matches the row they give within 0.0035 dex, and what is left for the absorption matches theirs as well. The curves of their Fig. A1 were read from the vector graphics of the paper's PDF. They reproduce the rates that Table 1 gives for slopes of 1.2 and 1.6 within 0.002 dex.
- DESI's error is dominated by the correction for metal lines. It is treated as shared by all bins, and the statistical errors as independent.
- The 65 fits and three full-resolution models took 37 minutes with four workers on a four-core Linux container. `--cache FILE` keeps each finished fit.
- `python -m validation.verify_release` recomputes the residuals at the stored best fit (relative tolerance 10⁻⁶) and checks that no start or profile point has a lower χ².

## Limits

- **The common offset remains.** The model's rate is 23% below the measured ones. Their shared error allows it, and hotter gas would remove much of it at a cost in the shape. Neither is evidence that the model is right there.
- **One factor for all thin clouds** is too simple, as the counts of lines show. The shape of the distribution below 10¹⁷ cm⁻² has to change too.
- **The counts overlap.** O'Meara et al. 2013's count above an optical depth of 0.5 includes the thicker clouds that were fitted, so that comparison is not fully independent. Below z = 1.56 the fitted factors are held constant, so the counts at z = 0.9 and 1.2 test P19's evolution more than the fit.
- **BB13's scaling relations** hold one input at a time. Using them for absorption and temperature together assumes that the two effects multiply.
- The other limits of [RATE_SHAPE.md](RATE_SHAPE.md#limits) apply, except those on the shape of the rate, the single power of 1 + z and the count of quasars.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.gas_cloud_check --cache ../scratch/gas_cloud.jsonl
    python -m unittest tests.test_gas_clouds

## Sources

All were read on arXiv, in the parts named.

- Turner, Martini, Karaçaylı et al. 2024, ApJ, doi:10.3847/1538-4357/ad8239, arXiv:2405.06743, Table 3: DESI's optical depths.
- Becker, Hewett, Worseck & Prochaska 2013, doi:10.1093/mnras/stt031, arXiv:1208.2584, Table 2: the older optical depths.
- Gaikwad, Srianand, Haehnelt & Choudhury 2021, doi:10.1093/mnras/stab2017, arXiv:2009.00016, Table 1: Keck mean transmission.
- Becker & Bolton 2013, doi:10.1093/mnras/stt1610, arXiv:1307.2259, Tables 1 and 2 and Appendix A: rates, covariance and scaling relations.
- Becker, Bolton, Haehnelt & Sargent 2011, doi:10.1111/j.1365-2966.2010.17507.x, arXiv:1008.2622, Table 3: the temperatures behind BB13's rates.
- O'Meara, Prochaska, Worseck, Chen & Madau 2013, doi:10.1088/0004-637X/765/2/137, arXiv:1204.3093, Table 5; Ribaudo, Lehner & Howk 2011, doi:10.1088/0004-637X/736/1/42, arXiv:1105.0659, Table 7; Fumagalli, O'Meara, Prochaska & Worseck 2013, doi:10.1088/0004-637X/775/1/78, arXiv:1308.1101, Sect. 5.2; Prochaska, O'Meara & Worseck 2010, doi:10.1088/0004-637X/718/1/392, arXiv:0912.0292, Table 4 and Sect. 7.6; Crighton et al. 2019, doi:10.1093/mnras/sty2762, arXiv:1810.10040, abstract and Table 4: counts of thick clouds.
- Rudie, Steidel, Shapley & Pettini 2013, doi:10.1088/0004-637X/769/2/146, arXiv:1304.6719, Table 4 and Sect. 5; Kim, Partl, Carswell & Müller 2013, doi:10.1051/0004-6361/201220042, arXiv:1302.6622, as listed by Prochaska, Madau, O'Meara & Fumagalli 2014, doi:10.1093/mnras/stt2218, arXiv:1310.0052, Table 1; Kim, Wakker, Nasir et al. 2021, doi:10.1093/mnras/staa3844, arXiv:2012.05861, Tables 7 and 8: thin clouds.
- The other data are listed in [RATE_SHAPE.md](RATE_SHAPE.md#sources) and [QUASAR_LIGHT.md](QUASAR_LIGHT.md#sources).
