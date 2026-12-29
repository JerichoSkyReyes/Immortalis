# Do middle-sized gas clouds become rarer toward earlier times?

[See it drawn](runs/EarlyUniverse.html#fit) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Clouds through time](runs/early_universe/middle_clouds.csv) · [Record](runs/early_cloud_check.json)

[SMALL_CLOUDS.md](SMALL_CLOUDS.md) needs three groups of gas clouds. The middle ones hold about 10¹⁷ hydrogen atoms per cm² and stop about half of the ionizing light. In that fit they become rarer toward earlier times while all others become more common, and no survey in it counts them past z = 2.4. Since 23 December 2026 [validation/early_cloud_check.py](validation/early_cloud_check.py) tests that result against what is measured from redshift 3 to 5. The results are recorded in [runs/early_cloud_check.json](runs/early_cloud_check.json).

**In short.** The data do not show that the middle clouds were rarer. They show that these clouds did not multiply like the others. The published distribution lets their number grow steeply toward earlier times, and that fits badly (χ² 30 higher). A steady number, about one half-opaque cloud on a line of sight for each step of 1 in redshift, fits almost as well as the falling number of the last fit (χ² 2.9 higher with one number fewer, 1.7σ). DESI's paths of light hint at fewer of them around z = 4.5, at about 2.5σ. No survey was found that counts clouds of this size one by one past z = 3. The older survey that seemed to disagree cannot decide it. It counts more clouds than every version of the model, whatever the middle ones do, and its way of counting can explain that. The results for galaxies, quasars and helium do not depend on the choice.

A *half-opaque cloud* here has an optical depth between 0.5 and 2 at 912 Å, so it stops 39–86% of that light. That is 10^16.9–10^17.5 atoms per cm².

## Five laws for the middle clouds

The absorber data are fitted alone, without any radiation: DESI's 17 paths (Gao et al. 2025), 11 counts of thick clouds, 20 numbers of clouds by size, and the three paths of Worseck et al. 2014 at z = 4.56–5.16, which the last fit had only been compared with. That makes 51 points. Small and thick clouds keep a factor and an evolution each, as in [SMALL_CLOUDS.md](SMALL_CLOUDS.md#what-is-new-in-the-fit). The middle group follows one of these laws.

| Law for clouds of 10¹⁷ cm⁻² | Free numbers | χ² | Half-opaque clouds per unit redshift at z = 2.2, 3, 3.7, 4.4, 5 |
|---|---|---|---|
| Growing as published (index 2.85 in 1 + z) | 5 | 79.7 | 0.51, 0.94, 1.46, 2.14, 2.85 |
| Steady per unit redshift | 5 | 52.4 | 0.89, 0.98, 1.04, 1.11, 1.16 |
| Steady per unit of absorption distance | 5 | 54.8 | 0.82, 1.00, 1.14, 1.29, 1.41 |
| Free power of 1 + z, as in the last fit | 6 | 49.5 | 1.08, 0.85, 0.72, 0.63, 0.57 |
| Free curve | 7 | 43.4 | 0.73, 1.22, 0.78, 0.32, 0.13 |

The published distribution is that of Puchwein et al. 2019. Chance alone gives a χ² as high as its 79.7 once in about 660 times. For the other laws it is once in 2 to 6 times. The free power law gives an index of −1.8 ± 1.5, so a steady number (index 0) is 1.2 standard errors away by this error and 1.7 by the χ². The free curve falls after z ≈ 3.5 and gains 9.0 over the steady number for two more free numbers.

With the number free at five redshifts instead of a law, χ² is 39.7 with nine free numbers:

| Redshift | Half-opaque clouds per unit redshift | 68% range |
|---|---|---|
| 2.3 | 0.90 | 0.73–1.10 |
| 3.1 | 1.04 | 0.74–1.40 |
| 3.8 | 0.76 | 0.47–1.10 |
| 4.5 | 0.14 | below 0.44 |
| 5.1 | 0.76 | below 2.04 |

These five numbers are inferred, not counted. The paths of light give the total opacity, and what the thick and the small clouds leave over goes to the middle ones. Hubble's count at z = 2.2, 1.01 (+0.28, −0.33) from O'Meara et al. 2013, was not used and agrees.

### What the result rests on

χ² above that of the free power law, with one choice changed at a time. A negative number is a better fit.

| Variant | Growing as published | Steady | Free curve |
|---|---|---|---|
| All data | 30.2 | 2.9 | −6.1 |
| Without Worseck et al. 2014 | 29.9 | 2.5 | −6.2 |
| Without DESI's paths | 19.1 | 3.3 | −1.1 |
| DESI's paths with the other quasar template | 31.8 | 2.3 | −10.6 |
| Without the counts of thick clouds | 4.4 | 0.1 | −0.3 |
| SDSS count of 2020 instead of 2010's | 29.9 | 3.1 | −5.6 |
| Without Rudie et al. 2013 | 30.4 | 4.5 | −6.8 |
| Without Kim et al. 2013 | 23.6 | 2.5 | −6.2 |
| Without both | 20.0 | 6.7 | −3.5 |
| 0.07 dex more error on the clouds by size | 19.7 | 1.3 | −5.3 |
| Absorbers of Haardt & Madau 2012 instead | 31.8 | 1.0 | −4.9 |

- **Growth as published fails in all variants but one.** Without the counts of thick clouds it is only 4.4 worse. Then the thick clouds are free to become rarer and leave room for the middle ones. So the rejection leans on those counts.
- **A steady number is allowed in all variants**, at most 2.1σ worse. The exception, with 6.7 (2.6σ), leaves out both surveys that count these clouds one by one at z = 2.3–2.4.
- **The drop at z ≈ 4.5 comes from DESI's paths.** Without them the curve gains 1.1, which is nothing for one more free number. Without the thick counts it gains 0.3.

## Counting clouds the way the surveys do

Songaila & Cowie 2010 found 3.77 ± 0.64 clouds above an optical depth of 1 per unit redshift at z = 4.0 and 4.04 ± 0.70 at z = 4.4, where the last fit has 2.3 and 2.5. The obvious reading was that the fit lacks middle clouds at these times. It does not hold up.

**No law for the middle clouds removes the difference.** Growing, steady and falling numbers all give 2.33–2.36 at z = 4.0 and 2.56–2.58 at z = 4.4, 2.1–2.2σ below the survey. The paths and the thick counts fix the sum, so more middle clouds come with fewer thick ones.

**On their own quasars the survey's counts do not tell the laws apart.** Their Table 1 lists 25 quasars with the first cloud below each. Five have a cloud within 3,000 km/s of the quasar and are left out, as is usual. The other 20 hold 16 clouds, three of them with depths of 1–2. The model draws 4,000 random sightlines for each of these quasars and looks for the first cloud as they did:

| Law | Clouds found | With a depth of 1–2 | Log-likelihood |
|---|---|---|---|
| Survey | 16 | 3 | |
| Growing as published | 14.9 | 3.7 | −3.87 |
| Steady | 14.9 | 2.2 | −3.64 |
| Falling | 14.8 | 1.4 | −3.87 |

Differences of less than 1 in the log-likelihood mean nothing.

**The way of counting matters more than the law.** A count of single clouds is not what a spectrum shows. Clouds close together pass for one, and light lost to many thin clouds adds to it. On the simulated sightlines at z = 4.2–5.0:

| Law | One by one | Neighbours within 9,000 km/s merged | Where all light lost reaches a depth of 1 |
|---|---|---|---|
| Growing as published | 2.65 | 2.97 | 5.9 |
| Steady | 2.66 | 2.75 | 5.3 |
| Falling | 2.63 | 2.66 | 5.0 |

The survey's 3.9 ± 0.5 (its bins at z = 4.0 and 4.4 averaged) lies between the columns, and so does its method. Songaila & Cowie carry a power law from above the edge to below it and read the depth from the light that is left. They subtract 0.3 from every depth, the mean error they found with false clouds, so what weaker clouds nearby add beyond the mean stays in. Crighton et al. 2019 correct their own counts at z = 3.75–5.4 for merged clouds, which had made them 7–32% too high, and suspect that the older SDSS counts need the same. Prochaska et al. 2010 had put the effect in those counts below 10%. So the way of counting can explain the difference. To show that it does, the measurement would have to be repeated on simulated spectra, which was not done here.

**A larger survey shows the same pattern.** Fumagalli et al. 2020 count 2.32 ± 0.08 clouds above a depth of 2 at z = 3.3–3.6 in SDSS, about 30% above the trend of the other surveys. The laws have 1.61–1.72 above 2 and 1.98–2.00 above 1, and 2.1–2.3 when all light is counted. The authors say that clouds just below 2 are in their sample.

**One lower limit is met.** Prochaska et al. 2010 need log f(10¹⁷, X) ≥ −19 at z = 3.7. The laws give −17.4 to −17.7.

## The whole fit with other laws

The fit of [SMALL_CLOUDS.md](SMALL_CLOUDS.md#result), with radiation, reionization and 86 points, repeated with the middle clouds held to a law:

| | Falling (last fit) | Steady | Growing as published |
|---|---|---|---|
| χ² (free numbers) | 62.4 (11) | 65.1 (10) | 92.0 (10) |
| Escape fraction of galaxies at z = 6 | 0.134 | 0.133 | 0.134 |
| The same at z = 3 | 0.044 | 0.042 | 0.044 |
| Share of quasar light that escapes | 0.323 | 0.321 | 0.319 |
| Quasar index | 1.285 | 1.286 | 1.300 |

**The sources of light do not depend on how the middle clouds change.** The version with a steady number also passes the tests of the last fit:

| Check, not fitted | Falling (last fit) | Steady |
|---|---|---|
| Half-opaque clouds at z = 2.2, Hubble: 1.01 (+0.28, −0.33) | 1.07 | 0.90 |
| Mean Lyman-α absorption at z = 2.05–4.15 over DESI's, lines of 24 km/s | 0.88–1.06 | 0.91–0.99 |
| Songaila & Cowie 2010 (5), χ² | 15.7 | 15.2 |
| Path at z = 5.31, Zhu et al. 2023: 5.4 (+1.5, −1.4) Mpc | 10.5 (+3.4σ) | 10.5 (+3.5σ) |
| End of helium reionization | z = 3.08 | z = 3.07 |

The page draws a fit with the falling number, since it has the lowest χ² of the two. Since 29 December it is the one of [RATE_TEMPERATURE.md](RATE_TEMPERATURE.md). Its middle clouds after z ≈ 3 should be read with the ranges above.

## Limits

- **Past z = 3 the middle clouds are inferred, not counted.** Everything there follows from the light that the other clouds do not account for. An error in the thick counts or in DESI's paths moves it directly.
- **The shape between the groups is assumed**, straight lines between 10¹⁶, 10¹⁷ and 10¹⁸ cm⁻², as in [SMALL_CLOUDS.md](SMALL_CLOUDS.md#limits). The half-opaque clouds include a part of the two neighbouring groups, which is why the published index of 10¹⁷ clouds is not exactly that of the table.
- **The simulated sightlines place clouds at random.** Real clouds cluster, which merges more of them. The smooth loss from clouds too thin to draw is added as an average.
- **"All light" is an upper bound** for what an observer would count, because the smooth part of the loss is not removed.
- **The hint at z = 4.5 is one of several choices looked at.** It should be tested on new data, not taken as found.
- After z = 5 only the paths of Worseck et al. 2014 constrain the fit. The model still lets light get 1.3–2.5 times as far as Zhu et al. 2023 measure at z = 5.1–5.9. [EARLY_PATHS.md](EARLY_PATHS.md) takes this up.
- The check ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## What would settle it

Counts of clouds with 10¹⁶–10^17.5 atoms per cm² at z = 3.5–5. Surveys of low-resolution spectra stop at a depth of 2 because thinner clouds need better spectra or another method (Prochaska et al. 2010). The steady and the falling law differ by a factor of 1.8 at z = 4.4, and the steady law and the free curve by 3.4.

## Numerics

- The check uses a quicker version of the engine's distribution of clouds. A test compares the two, which agree to 10⁻¹².
- Each law was fitted from one start. A second start far from the first gives the same χ² to 0.001 for all six, which was tried once and is not in the record. The ranges come from fits with one of the five numbers held at four values and the others refitted.
- Lower ends of the ranges at z = 4.5 and 5.1 stay open: no such clouds at all is allowed there.
- All fits, 4,000 sightlines for each quasar and law, and two whole fits took 9 minutes with four workers on a four-core Linux container (Python 3.13.18, numpy 2.5.5, scipy 1.18.1).
- `python -m validation.verify_release` recomputes every law's χ² at the stored best fit and the numbers drawn on the page.

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.early_cloud_check --cache ../scratch/early_cloud.jsonl
    python -m unittest tests.test_early_clouds

## Sources

All were read on arXiv, in the parts named.

- Songaila & Cowie 2010, doi:10.1088/0004-637X/721/2/1448, arXiv:1007.3262, Sect. 2 and Tables 1 and 3: quasars, first clouds and counts.
- Fumagalli, Fotopoulou & Thomson 2020, doi:10.1093/mnras/staa2388, arXiv:2009.03322, Sect. 5: clouds above a depth of 2 in SDSS.
- Crighton, Prochaska, Murphy et al. 2019, doi:10.1093/mnras/sty2762, arXiv:1810.10040, Sect. 4.4 and Table 4: merged neighbours and their effect.
- Prochaska, O'Meara & Worseck 2010, doi:10.1088/0004-637X/718/1/392, arXiv:0912.0292, Sect. 7.4 and 8.3.1: blending and the limit on f(10¹⁷).
- Worseck, Prochaska, O'Meara et al. 2014, doi:10.1093/mnras/stu1827, arXiv:1402.4154: paths at z = 4.56–5.16.
- Two papers on whether the shape of the distribution changes. Ribaudo, Lehner & Howk 2011, doi:10.1088/0004-637X/736/1/42, arXiv:1105.0659, see some change below 10^17.7 cm⁻² by joining surveys at low and high redshift. In the simulations of Rahmati, Pawlik, Raičević & Schaye 2013, doi:10.1093/mnras/stt066, arXiv:1210.7808, f(N) of 10¹⁷–10²¹ cm⁻² changes little and the number per unit redshift grows. A steady number per unit of absorption distance, closest to that, has χ² 54.8 above.
- The other data are listed in [SMALL_CLOUDS.md](SMALL_CLOUDS.md#sources), [GAS_CLOUDS.md](GAS_CLOUDS.md#sources) and [RATE_SHAPE.md](RATE_SHAPE.md#sources).
