# When the last neutral hydrogen goes

[See it drawn](runs/EarlyUniverse.html#fit) · [Plain-language guide](../GUIDE.md#the-ultraviolet-background) · [Neutral share through time](runs/early_universe/forest_fit.csv) · [Measurements of it](runs/early_universe/late_neutral_measured.csv) · [Record](runs/photon_count_check.json)

In [EARLY_PATHS.md](EARLY_PATHS.md) the last neutral hydrogen between galaxies was gone at z = 5.69, about a billion years after the Big Bang. Two recent studies find neutral gas after that. The model also contradicted itself. One part assumed how much light the ionized gas uses up, another part calculated how much light the gas clouds absorb, and nobody had checked that the two agree. Since 26 December 2026 [validation/photon_count_check.py](validation/photon_count_check.py) lets the calculated light decide. The results are recorded in [runs/photon_count_check.json](runs/photon_count_check.json).

**In short.** The guess behind this check was that gas clouds use more light than assumed, and that this delays the end. That is right, but it is the smaller part. For the same sources and clouds, counting the photons moves the end of hydrogen reionization from z = 5.99 to 4.98. Clouds that use more light make up 0.29 of that and the photons that helium needs 0.12. The rest, 0.60, comes from the last islands of neutral gas, which catch only the light that hits them. Fitted again, the model has 5% of space neutral at z = 5.52, where a study of 2026 finds z = 5.36–5.57. At z = 5.6 it has 7%, where a study of 2024 finds 19 ± 7%. The last 0.1% goes at z = 4.96 (4.8–5.3 for the allowed sizes of the islands), where the best simulation of a third study ends at 5.3. That very end is the weak spot, because it depends on how the last islands shrink. The fit is as good as before (χ² 59.5 for 91 points) with one free number less, and no clumping factor is assumed any more.

> **Update, 27 December 2026.** [ISLAND_SIZES.md](ISLAND_SIZES.md) takes up that weak spot. A simulated box now gives the sizes of the last islands, how thin their gas is and how much of the ionized gas is open to the light. The end moves from z = 4.96 to 5.11, with χ² 60.6 and one parameter fewer. The page draws a later fit, now that of [HELIUM_SPECTRA.md](HELIUM_SPECTRA.md). The numbers below are those of 26 December.

## What was assumed before

Ionizing light has two uses. It ionizes gas that is still neutral, and it ionizes atoms again that have recombined. Up to now the reionization history came from the usual equation for this, in which ionized gas recombines a fixed number of times faster than gas of average density. That number, the clumping factor, was set to 3. The ultraviolet background was calculated afterwards from the same sources, with the gas clouds that the spectra of quasars show. Those clouds absorb light too, and what they absorb is what recombines in them. The two numbers need not agree.

## What is new

**Counted photons.** Neutral gas is now ionized by the photons that it absorbs in the calculation of the background, and by no others. Each one ionizes one hydrogen or helium atom. The rest of the light goes into gas clouds, drops below 13.6 eV as space expands, or is still on its way. The clumping factor is gone, and nothing takes its place. The option is called `count_photons` in [immortalis/uv_background.py](immortalis/uv_background.py), and `photon_budget` lists where the light goes.

**Helium counts too.** Neutral gas has one helium atom for every twelve hydrogen atoms, and it loses its first electron at the same time. The old equation left out the photons for that, 8% more.

**Clouds that answer to the light.** Gas in weaker light keeps more neutral atoms and absorbs more. The last report tested a published rule for this, a number of clouds that goes as Γ^−0.67, where Γ is the rate at which hydrogen is ionized, against a free slope. Both fitted. Now the rule is used above z = 4.5, where DESI's data end, because clouds that stay the same while their light fades would not be in balance with it. The solver finds the number of clouds together with the light at every step. This removes the slope as a free number and leaves eleven.

**Islands that shrink.** Neutral gas sits in islands of one radius, which is fitted. As they are ionized their number falls and their size stays. That makes the end slow, because a few last islands catch little light. In simulations the neutral gas falls apart into separate islands when about 5% of space is neutral (Giri et al. 2019). In a second version the islands keep their number from then on and shrink instead. The truth should lie between the two.

The data are those of [EARLY_PATHS.md](EARLY_PATHS.md#what-is-new-in-the-fit): 91 points.

## Result

### What moves the date

The first table changes the old calculation step by step, with the sources and clouds of the new fit held. The dates are the redshifts at which 50%, 5% and 0.1% of space are still neutral. 0.1% is what is called the end here, as in Hashemi et al. 2026.

| Calculation | Half neutral | 5% | 0.1% (end) | Neutral at z = 5.6 |
|---|---|---|---|---|
| As before: clumping factor 3 | 7.37 | 6.09 | 5.99 | 0% |
| + a photon for each helium atom | 7.26 | 5.97 | 5.86 | 0% |
| + recombinations as calculated for the clouds, not assumed | 7.30 | 5.73 | 5.58 | 1% |
| **+ neutral gas gets only the light that it absorbs** | **7.24** | **5.54** | **4.98** | **6%** |

- **The largest part comes from the last step.** The old equation hands every photon that no atom needs for recombining to neutral gas at once. In the calculated light it is a race. An island catches only the light that hits it, the clouds take their share first, and part of the light is still on its way. So the last few percent of neutral gas take much longer: 0.16 in redshift from 5% to 0.1% without this step, 0.56 with it.
- **The clouds do use more light than was assumed**, 2.1 times as much at z = 5.9 and 3.9 times at z = 5.0. That moves the end by 0.29. With the last fit's numbers the same step moves it 0.14 the other way. Its islands were smaller, blocked more light at z = 6–8 and left less for the clouds. So this part depends on the size of the islands.
- **Helium's photons** move the date by 0.12.

### The fits

Everything was fitted again after each change. χ² can be compared between rows with the same number of points.

| Fit | Half neutral | 5% | End | Neutral at z = 5.6 | Island radius, comoving Mpc | χ² (points, parameters) |
|---|---|---|---|---|---|---|
| Last fit, clumping factor 3 | 7.05 | 5.80 | 5.69 | 0% | 2.5 | 60.6 (91, 12) |
| Photons counted, clouds keep their later trend | 6.91 | 5.48 | 4.98 | 8% | 5.7 | 69.2 (91, 11) |
| Photons counted, free slope for the clouds above z = 4.5 | 7.13 | 5.59 | 5.04 | 5% | 5.4 | 60.3 (91, 12) |
| **Photons counted, clouds answer to the light** | **7.24** | **5.54** | **4.98** | **6%** | **6.0** | **59.5 (91, 11)** |
| The same, islands shrink below 5% neutral | 7.24 | 5.53 | 5.14 | 6% | 6.2 | 59.5 (91, 11) |
| Clouds answer, neutral gas as Spina et al. 2024 | 7.12 | 5.36 | 4.75 | 10% | 9.0 | 61.8 (88, 11) |
| The same, islands shrink below 5% neutral | 7.14 | 5.38 | 4.96 | 10% | 8.7 | 61.8 (88, 11) |

- **The new fit is as good with one number less.** χ² is 59.5 with eleven free numbers, against 60.6 with twelve before. Chance alone gives 59.5 or more 96% of the time.
- **The rule for the clouds does the work of the free slope.** Without either, χ² is 69.2, because light then gets too far at z = 5.1–5.3 again.
- **Shrinking islands** do not change the fit or the date at which 5% is neutral. They move the end from z = 4.98 to 5.14. No data in the fit tell the two apart.
- **Spina et al.'s neutral gas** in place of the limits of Davies et al. 2025 gives 10% at z = 5.6, 1.3σ below their value, with χ² 61.8 for 88 points (65.4 with one number more in the last report).

These dates come from the resolution at which the models are fitted. At twice that resolution the best fit has 6.6% neutral at z = 5.6 and ends at z = 4.96.

### Against other studies

| | Half neutral | 5% | End | Neutral at z = 5.6 |
|---|---|---|---|---|
| Last fit | 7.05 | 5.80 | 5.69 | 0 |
| **This fit** (68% range from the island radius) | **7.24** | **5.52** (5.4–5.7) | **4.96** (4.8–5.3) | **6.6%** (3–9%) |
| Hashemi et al. 2026, best of four simulations | 7.2 | | 5.3 | |
| Qin & Wyithe 2026, their models | 6.2–6.9 | 5.36–5.57 | | |
| Spina et al. 2024 | | | | 19 ± 7% |

The date at which 5% is left agrees with Qin & Wyithe. The end in Hashemi et al.'s best simulation lies at the early edge of the fit's range. The neutral share at z = 5.6 is 1.8σ below Spina et al.'s, where the last fit was 2.7σ below. At z = 5.9 it is 14%, below their limit of 44%. Half of space is neutral at the same time as in Hashemi et al.'s best simulation, and earlier than Qin & Wyithe find. None of Hashemi et al.'s simulations ends later than z = 5.3, so their comparison does not test a later end.

The long tail should not be taken at face value. In the fit 1.8% of space is still neutral at z = 5.3, 0.9% at z = 5.2 and 0.2% at z = 5.0. Bosman et al. 2022 find that the Lyman-α forest agrees with even light, and so without islands, at z ≤ 5.2. What the model says well is when a few percent are left. When the very last of it goes depends on the shape of the islands.

### Where the light goes

Photons per hydrogen atom and billion years in the best fit, and three definitions of the clumping factor that they stand for.

| z | Neutral share | Emitted | Into neutral gas | Into clouds | Given back by clouds | C, used light | C, Asthana et al. 2024's definition | C, Davies et al. 2024's formula |
|---|---|---|---|---|---|---|---|---|
| 5.01 | 0.2% | 3.42 | 0.09 | 2.92 | 0.61 | 11.6 | 5.5 | 8.7 |
| 5.31 | 1.9% | 3.40 | 0.47 | 2.71 | 0.57 | 9.3 | 4.3 | 7.7 |
| 5.63 | 7.3% | 3.37 | 1.07 | 2.37 | 0.51 | 7.4 | 3.2 | 7.2 |
| 5.90 | 14% | 3.34 | 1.43 | 2.11 | 0.47 | 6.3 | 2.6 | 6.6 |
| 6.32 | 26% | 3.26 | 1.74 | 1.78 | 0.40 | 5.1 | 2.0 | 5.4 |
| 7.00 | 44% | 3.04 | 1.90 | 1.39 | 0.33 | 4.0 | 1.6 | 3.8 |
| 8.01 | 66% | 2.57 | 1.81 | 0.95 | 0.24 | 3.1 | 1.3 | 2.2 |
| 9.99 | 89% | 1.47 | 1.17 | 0.37 | 0.10 | 2.0 | 1.0 | 0.7 |

"Used light" is what the clouds take and do not give back, over the recombinations of ionized gas of average density at 20,000 K without those straight to the ground state. That is how the old equation defined its factor of 3. The other two columns follow the papers named. Asthana et al. count all light that does not ionize neutral gas, over all recombinations, here at 10,000 K. Davies et al. infer the factor from the ionization rate and the path of light.

- **The clumping factor is not one number.** By its old definition it rises from 2.0 at z = 10 to 6.3 at z = 5.9 and 11.6 at z = 5.0. The old value of 3 is right near z = 8.
- **The definitions differ by more than a factor of two for the same light.** That explains much of the disagreement in the literature, as Asthana et al. 2024 point out.
- **By each paper's own definition the model lies at the lower end or below.** Asthana et al. find 3–6 in simulations fitted to the forest, and the model has 2.6–4.3 at z = 5.9–5.3. Davies et al. find about 12 at z = 5–6, and the model has 6.6–8.7. Their paths of light are shorter than the ones fitted here. Austin et al. 2026 need 6.2 (+4.1, −2.1) at z ≈ 6 to fit the galaxies that JWST sees. Oku & Cen 2026 get about 3 for diffuse gas in simulations.
- **Photons.** The sources have given off 1.1 photons per baryon by z = 5.9 and 1.7 by the end. Davies et al. 2021 needed 6.1 (+11, −2.4) by z = 5.9, for a path at z = 6 of 0.75 Mpc. The fit has 2.2 Mpc.

### Parameters

| Parameter | Best fit | 68% range | Last fit |
|---|---|---|---|
| Escape fraction of galaxies at z = 6 | 0.152 | 0.140–0.164 | 0.135 (0.124–0.148) |
| Its evolution κ | 2.00 | 1.68–2.31 | 1.80 (1.41–2.19) |
| Share of quasar light that escapes, s_q | 0.34 | 0.31–0.38 | 0.33 (0.29–0.37) |
| Quasar index α | 1.29 | 1.18–1.41 | 1.28 (1.16–1.40) |
| Radius of the hydrogen islands (comoving Mpc) | 6.0 | 3.2–9.0 | 2.5 (0.7–8.6) |
| Small clouds at z = 3.5, d and s | 0.09, 0.09 | ± 0.04, ± 0.36 | 0.10, 0.11 |
| Middle clouds at z = 3.5, d and s | 0.13, −4.10 | ± 0.16, ± 1.34 | 0.15, −3.98 |
| Thick clouds at z = 3.5, d and s | 0.11, −0.25 | ± 0.04, ± 0.32 | 0.10, −0.38 |
| Slope of the clouds above z = 4.5 | none | | 3.00 (2.06–3.92) |

The ranges of κ and of the island radius come from fits with that parameter held. The others come from the curvature of χ² at the best fit and are less exact.

- **Galaxies give more light early on**, since helium and the clouds have to be paid for: 15% escapes at z = 6 instead of 14%, and 37% at z = 10 instead of 31%. At z = 3 it stays at 5.0%. Quasars and gas clouds barely change.
- **The islands are now better determined**, because their size sets how fast the last of them go. In Giri et al. 2019's simulation the distance from inside a neutral region to its edge is most often about 10 comoving Mpc when 5–10% of space is neutral. For spheres that means a radius of about 13 Mpc, twice the fitted one. With 10 Mpc held, χ² is 1.7 higher, and with 14.8 Mpc it is 7.0 higher.
- **The end follows the radius.** Along its profile the end goes from z = 5.37 for 2.5 Mpc to z = 4.76 for 9.4 Mpc.

### Variants

Each is one fit from the best fit with one choice changed.

| Variant | Half neutral | 5% | End | Neutral at z = 5.6 | Escape of galaxies at z = 3 | χ² (points) |
|---|---|---|---|---|---|---|
| Best fit | 7.24 | 5.54 | 4.98 | 6% | 0.050 | 59.5 (91) |
| Islands of 10 comoving Mpc | 7.21 | 5.39 | 4.73 | 9% | 0.049 | 61.2 (91) |
| Islands shrink below 25% neutral | 7.24 | 5.53 | 5.19 | 7% | 0.049 | 59.9 (91) |
| McGreer et al. 2015's limits on neutral gas | 7.32 | 5.67 | 5.17 | 4% | 0.049 | 60.9 (89) |
| Clouds answer with half the power (ξ = 0.33) | 6.99 | 5.49 | 4.96 | 8% | 0.056 | 62.9 (91) |
| Zhu et al. 2023's paths, same quasars | 7.14 | 5.58 | 5.12 | 5% | 0.057 | 62.9 (91) |
| Without the counts of thick clouds | 7.16 | 5.51 | 4.96 | 7% | 0.051 | 47.6 (80) |
| Shen et al. 2020's quasars | 7.21 | 5.52 | 4.97 | 7% | 0.050 | 67.6 (91) |
| Galaxy spectral index 1 | 7.24 | 5.58 | 5.02 | 5% | 0.063 | 61.0 (91) |
| Without Gaikwad et al. 2023's rates | 7.24 | 5.52 | 4.95 | 7% | 0.051 | 58.9 (79) |

In every variant 4–9% of space is neutral at z = 5.6, 5% is left at z = 5.4–5.7 and the end lies between z = 4.7 and 5.2.

## Against data that were not fitted

| Check | Last fit | This fit |
|---|---|---|
| Neutral share of space at z = 5.6, Spina et al. 2024: 0.19 ± 0.07 | 0 (−2.7σ) | 0.066 (−1.8σ) |
| Path, Worseck et al. 2014 (3, z = 4.56–5.16): 22.6 ± 2.3, 15.3 ± 1.8, 10.5 ± 1.6 | χ² 2.6 | 1.8 (20.0, 14.5, 9.4) |
| Path at z = 6 from the older analyses of partly the same quasars: 0.76 (+0.66, −0.46), Becker et al. 2021, and 1.48 (+0.47, −0.52), Satyavolu et al. 2024 | 1.87 (+1.7σ and +0.8σ) | 2.20 (+2.2σ and +1.5σ) |
| Mean free path that Gaikwad et al. 2023 infer from the Lyman-α forest (12, z = 4.9–6.0) | χ² 1.4 | 2.9 |
| Clouds with an optical depth above 1 at z = 2.7–5.7, Songaila & Cowie 2010 (5) | χ² 16.8 | 15.2 |
| Clouds with an optical depth of 0.5–2 at z = 2.2, O'Meara et al. 2013: 1.01 (+0.28, −0.33) | 1.04 | 1.04 |
| Mean Lyman-α absorption at z = 2.05–4.15 over DESI's | 0.88–1.09 | 0.88–1.08 |
| Escape fraction of galaxies at z = 3, Pahl et al. 2021: 0.06 ± 0.01 | 0.049 (−1.1σ) | 0.050 (−1.0σ) |
| Emissivity, Becker & Bolton 2013 (4), Becker et al. 2021 (2), Gaikwad et al. 2023 (12) | χ² 0.6, 9.3, 2.5 | 0.5, 7.9, 0.6 |
| He II fraction at z = 3.16, Gaikwad et al. 2025: 0.60 (+0.12, −0.17) | 0.10 (−2.9σ) | 0.09 (−2.9σ) |

What is still wrong:

- **The tail of neutral gas after z = 5.3** is probably too long, as said above.
- **The neutral share at z = 5.6** is a third of Spina et al.'s. More neutral gas would run into the limit of Davies et al. 2025 at z = 5.48 (0.03 ± 0.05), so the two studies pull in opposite directions.
- **The hydrogen rate** lies 14% below Becker & Bolton 2013's on average (17% in the last fit) and 29% at z = 4.75 (35%).
- **The path at z = 6** is longer than the older measurements by 1.5–2.2σ.
- **Helium** ends its reionization at z = 3.10, too early, as before.
- **Clouds at z < 1.8** are 1.3–2.1 times as common as counted.
- **The gas** is slightly hotter at z = 4–5. Boera et al. 2019's temperatures go from 3.0σ to 3.6σ.

## Numerics

- Three starts, with islands of 1, 2.5 and 7.9 comoving Mpc, end at χ² 59.52–59.57.
- With a clumping factor of 3 the same code repeats the last fit's χ² of every data set (a test).
- Photons are conserved: emitted and returned light equals what is absorbed, redshifted away and still on its way within 1.2% at a coarse resolution and 0.7% at twice that, in a model with one source. In a universe without clouds the neutral share falls by the photons given off per atom within 3%. Both are tests.
- With 70, 140 and 210 steps per factor of four in 1 + z and in photon energy, the end is z = 4.98, 4.96 and 4.95, and the neutral share at z = 5.6 is 6.3, 6.6 and 6.7%. The fits use 70, where the rate at z = 5.5 is 7% higher than with 210 and at z = 4.5 1% higher.
- The number of clouds above z = 4.5 depends on the rate at z = 4.5 itself. Three short runs find that rate to better than 0.1%.
- With the new options left out, every stored number of the earlier checks stays the same.
- The 25 fits, the dates and one full-resolution model took 39 minutes with four workers on a four-core Linux container (Python 3.13.18, numpy 2.5.5, scipy 1.18.1). `--cache FILE` keeps each finished fit.
- `python -m validation.verify_release` recomputes the residuals at the stored best fit (relative tolerance 10⁻⁶) and checks that no start or profile point has a lower χ².

## Limits

- **One radius for all islands, spread at random.** Real islands have many sizes, lie far from the galaxies and are ionized from outside in. The two versions, fixed and shrinking, bracket only part of that.
- **One mean light.** The model has the same light in all ionized gas. While reionization ends, the light differs from place to place, and gas next to an island sees less of it.
- **The rule for the clouds** is a power law from simulations and an argument about clouds in balance with the light, used here from z = 4.5 up to the first galaxies. Above z ≈ 6 no data on clouds test it. There it makes clouds up to 5 times as common at z = 10 as their later trend, limited to 100 times.
- **Recombinations are the light that the clouds take.** The clouds were counted in ionized gas at z < 5. Gas that was ionized a short time ago is clumpier until it has expanded, which is left out.
- **Hard photons** can ionize more than one atom in neutral gas. This is left out, and it matters little for light from galaxies.
- **The date rests on few data after z = 5.3**: four limits on neutral gas, of which only the one at z = 5.48 is exceeded, four paths of light and the rates of one study.
- The other limits of [EARLY_PATHS.md](EARLY_PATHS.md#limits) apply.
- The fit ran on Linux. Windows runs are listed in [HANDOFF.md](../HANDOFF.md).

## Reproduce

From `UniverseSim`, with the packages in [requirements-field.txt](requirements-field.txt):

    python -m validation.photon_count_check --cache ../scratch/photon_count.jsonl
    python -m unittest tests.test_photon_count

## Sources

All were read on arXiv, in the parts named.

- Hashemi, Becker, Zhu et al. 2026, arXiv:2611.37928, abstract and Sect. 3: end and midpoint of reionization in four simulations, compared with the light that is missing at high Lyman lines. A preprint.
- Qin & Wyithe 2026, arXiv:2607.25722, abstract and conclusions: dates from the Lyman-α forest and models of galaxies. A preprint.
- Spina et al. 2024, doi:10.1051/0004-6361/202450798, arXiv:2405.12273, abstract: neutral share at z = 5.6 and 5.9.
- Davies et al. 2025, doi:10.1093/mnras/staf1862, arXiv:2510.25829, Table 3: limits on neutral gas.
- Bosman, Davies, Becker et al. 2022, doi:10.1093/mnras/stac1046, arXiv:2108.03699, abstract: where the forest agrees with even light.
- Davies, Bosman & Furlanetto 2026, doi:10.3847/1538-4357/ae75b3, arXiv:2406.18186, Sect. 2 and 3: clumping factor from the ionization rate and the mean free path. Called Davies et al. 2024 here, after the preprint.
- Asthana, Kulkarni, Haehnelt et al. 2025, doi:10.1093/mnrasl/slaf020, arXiv:2412.01906, Sect. 3.4: clumping factor of simulations fitted to the forest. Called Asthana et al. 2024 here, after the preprint.
- Austin, Harvey, Conselice et al. 2026, doi:10.3847/1538-4357/ae99e4, arXiv:2512.10839, abstract: clumping factor that the galaxies seen by JWST require at z ≃ 6.
- Oku & Cen 2026, doi:10.3847/1538-4357/ae89b0, arXiv:2511.09364, abstract: clumping factor of simulated gas at z = 6.
- Davies, Bosman, Furlanetto et al. 2021, doi:10.3847/2041-8213/ac1ffb, arXiv:2105.10518, abstract: photons per baryon that the short paths of 2021 require.
- Giri, Mellema, Aldheimer et al. 2019, doi:10.1093/mnras/stz2224, arXiv:1903.01294, Sect. 4 and Fig. 4: sizes of neutral islands in a simulation, and where they fall apart.
- Becker, D'Aloisio, Christenson et al. 2021, doi:10.1093/mnras/stab2696, arXiv:2103.16610, Sect. 3: the rule with ξ = 0.67.
- The other data are listed in [EARLY_PATHS.md](EARLY_PATHS.md#sources) and [SMALL_CLOUDS.md](SMALL_CLOUDS.md#sources).
