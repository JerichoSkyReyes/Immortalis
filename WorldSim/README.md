# Jericho WorldSim 0.5

WorldSim models a layered Earth, a family of lunar interiors and an Earth–Moon reference orbit. It can run offline on its own with Python 3.10 or newer using the standard library. Its separate [context export](worldsim/export_context.py) is optional.

## Explore the saved results

[Open the website on a phone or computer](https://jerichoskyreyes.github.io/Immortalis/). For local use, open [START_HERE.html](../START_HERE.html) at the top of the full repository, or open the pages in [outputs](outputs) directly. These work offline after extraction. The source folder contains `.html.in` templates.

| Page | What to explore |
|---|---|
| [Moon map](outputs/Map.html) | Zoom from the whole Moon to 20 m terrain at the south pole. See every named crater, planned landing regions and bases, and past landings, and select any spot for height, slope, sunlight and composition. |
| [Crust](outputs/Crust.html) | Compare four GRAIL models across both hemispheres. Select a location and save its latitude profile. |
| [Surface](outputs/Surface.html) | Inspect NASA LOLA elevations, rotate the globe and compare radius conventions. |
| [Interior](outputs/Moon.html) | Compare the same radius in 84 spherical models and export a radial profile. |
| [Run report](outputs/report.html) | Review Earth, the default Moon, the terrain, dated sunlight, regolith diagnostics, ground temperatures, radiation under cover, moonquake loads and local gravity. |
| [Numerical report](MOON_REPORT.md) | Check assumptions, constraints, sensitivities and discrepancies. |

## Lunar orbit check

[T11](TASKS.md) compares the Moon's predicted position relative to Earth with [JPL DE421](DATA_SOURCES.md). Run `python -m worldsim.orbit` offline to replay all four 28-day windows from the [reference samples](evidence/orbit_de421.json). With the original kernel available, `python -m worldsim.orbit --kernel data/nasa/eph/de421.bsp` also checks the kernel digest and resamples the data. Both commands leave the default two-body report unchanged.

Each window starts at 12:00 TDB on the first day of the listed month in 2025. Both models start from the same positions and velocities estimated from the start and four earlier samples, 300 seconds apart. The [integrator](worldsim/orbit.py) evolves Newtonian point masses in kilometres and seconds on nonrotating J2000 axes, subtracting Earth's acceleration. No later DE421 data enter the integration. The table compares the 3D position difference at each of the next 28 daily epochs. RMS means the square root of the mean squared distance.

| Start | Two-body RMS (km) | Three-body RMS (km) | Three-body maximum (km) | Maximum 2 h to 1 h change (m) |
|---|---:|---:|---:|---:|
| January | 13,710 | 0.683 | 0.955 | 9.54 |
| April | 14,661 | 0.895 | 1.497 | 8.09 |
| July | 29,471 | 0.796 | 1.282 | 8.26 |
| October | 28,395 | 0.737 | 1.043 | 9.65 |

The one-hour Runge–Kutta solution includes the Sun's differential pull. The two-body control omits it. Halving the step from four to two hours, then two to one, reduced the RMS change by a factor of about 17. Reducing the step from one hour to 30 minutes changed daily positions by at most 0.581 m. The next reduction to 15 minutes changed them by at most 0.036 m. At 15 minutes the largest difference from DE421 was still about 1.497 km. Doubling the initial velocity sampling interval changed daily positions by at most 0.026 m.

DE421 supplies both the starting states and the comparison points. The test measures short-term propagation against that ephemeris. Other planets, nonspherical gravity, tides and relativity are omitted. Gravitational parameters use separate JPL DE440 values, with the rounded WorldSim lunar value. The residual includes those model choices. These windows cannot establish long-term accuracy.

## Ground temperatures

[T19](TASKS.md) follows one column of regolith through the lunar day. The [model](worldsim/thermal.py) uses the equations, grid and standard values of [Hayne et al. 2017](DATA_SOURCES.md), Appendix A: density rising from 1100 to 1800 kg/m³ with a 0.06 m scale height, contact and radiative conductivity, temperature-dependent heat capacity, emissivity 0.95 and an interior heat flow of 0.018 W/m². The paper steps explicitly. This version solves the same discrete equations implicitly, with Newton iterations on the surface energy balance. Below 1.5 m the steady conductive profile gives deeper temperatures.

| Check | Model (K) | Published (K) | Within 5 K |
|---|---:|---:|---|
| Equator noon, A0 = 0.12 | 385.3 | 385 | yes |
| Equator midnight | 99.9 | 101 | yes |
| Equator night minimum | 93.4 | 95 | yes |
| Apollo 17 diurnal mean, 1.30 m | 256.8 | 256 | yes |
| Apollo 15 diurnal mean, 0.83 m | 248.8 | 252 | yes |
| Apollo 17 diurnal mean, surface | 209.4 | 216 | no |
| Apollo 15 diurnal mean, surface | 205.0 | 211 | no |

The published values are quoted from Table A2 of Hayne et al. The Apollo albedos are 0.49 times the LOLA normal albedo at each site, as in that paper. The modelled mean temperature rises about 13 K within the top 5 mm, so the surface comparison depends on the depth the 1973 values represent ([T19d](TASKS.md)). Energy closes over a repeating day to 0.26 W/m² of 354 W/m² absorbed. Halving the time step changes the equatorial values by less than 0.5 K.

At Connecting Ridge point 1 the run uses the dated DE421 Sun hourly from 2026 to 2045, the ground-level horizon, the 2.8° tilt of the 20 m map cell and a constant albedo of 0.188 from LOLA. Direct sunlight reaches that cell in 41% of the hours. The surface ranges from 54 to 199 K with a mean of 101 K. The mean is 111 K at 1 m, 116 K at 2 m and 120 K at 3 m. A level pad at the same point gives 96 K at 1 m. Albedo changes of ±0.03, scale heights from 0 to 0.12 m and interior heat flows from 0.014 to 0.021 W/m² move the 1 m mean by at most 2.2 K.

[Diviner polar cumulative products](DATA_SOURCES.md) from 2009 to 2019 give measured temperatures in 240 m pixels by season and solar direction. The [extract](data/diviner_pcp_cr1.json) covers the 3 × 3 pixels around CR1. The model follows the measured pattern but is colder. The difference is −39.9 K on the central pixel and −15.9 K averaged over all nine pixels, with correlations of 0.76 and 0.83. The flat-ground albedo law of the 2017 paper is far colder at this grazing Sun, so the site run uses a constant albedo, as Hayne et al. 2021 do for polar terrain. Light and heat from nearby slopes, sub-map roughness and the Diviner footprint are not modelled ([T19b](TASKS.md)). Until that gap is explained, treat buried temperatures at CR1 as possibly up to about 15 K warmer than these values.

Run `python tools/thermal_validation.py data/nasa` for the checks and the CR1 run, about two minutes with the site cache. Add `--diviner` to repeat the Diviner comparison, about 15 minutes on four processes. Without the cache, the command runs the equator and Apollo checks and keeps the stored Diviner summary. [tools/fetch_diviner_pcp.py](tools/fetch_diviner_pcp.py) rebuilds the Diviner extract from NASA PDS.

## Radiation under regolith cover

[T20](TASKS.md) turns published dose results into cover thicknesses. WorldSim runs no particle transport. The [module](worldsim/radiation.py) stores the Geant4 results of [Matthiä and Berger 2024](DATA_SOURCES.md) for a person in a 0.5 g/cm² suit on the surface under a half dome of regolith, with cosmic rays at solar minimum, when they are strongest. It converts shielding mass to thickness for piled regolith at 1.5 g/cm³, the density NASA's 1988 study assumed, and for undisturbed ground using the [regolith](worldsim/regolith.py) density profile.

| Piled cover | Mass (g/cm²) | Cosmic rays, whole body (mSv/yr) | Days to 600 mSv | August 1972 event, blood-forming organs (mGy-Eq) |
|---|---:|---:|---:|---:|
| Suit only | 0 | 307 | 714 | 533 |
| 2.5 cm | 3.75 | 290 | 755 | 138 |
| 5 cm | 7.5 | 274 | 800 | 57 |
| 10 cm | 15 | 241 | 909 | 23 |
| 50 cm | 75 | 233 | 939 | |
| 1 m | 150 | 213 | 1,029 | |
| 1.2 m | 180 | 201 | 1,091 | |

Solar particle events are easy to stop. About 4 g/cm², or 2.7 cm of piled regolith, keeps NASA's October 1989 design event at the 30-day limit of 250 mGy-Eq for blood-forming organs. About 10 g/cm² halves it. Cosmic rays are not. Even 180 g/cm², about 1.2 m piled or 1.05 m of natural ground, removes only 35% of the dose, because the shield itself produces neutrons and other secondaries. A 180-day stay under 1 m of piled regolith with 2 hours of suit time a day gives 109 mSv, compared with 151 mSv in a suit the whole time.

Chang'E 4 measured 57.1 ± 10.6 µSv/h from charged particles in early 2019. The same Geant4 model gives 64.7 µSv/h for that thin-detector quantity, within the measurement error. The body shields its own organs, so the whole-body value is about half of that. Other recent models give 40–50% higher cosmic-ray doses at the same shielding, so the report also shows a value 1.5 times higher. NASA's 1988 flare results, used in earlier lunar-base plans, are 8 to 23 times higher than the 2024 calculation.

The cosmic-ray points are sparse between 20 and 180 g/cm² and none exist beyond, so the module returns nothing outside the published range. These are planning numbers for exposure, not medical predictions.

### NASA's limits

[NASA-STD-3001 Volume 1, Revision C](DATA_SOURCES.md) (2023) sets the limits used here. A crew member's total career effective dose must stay below 600 mSv, whatever their age or sex (requirement V1 4030). The 30-day limits for organs in its Table 4.8-1 are the ones the module already used. Two more limits apply to the design of a habitat:

| Limit | NASA | In these results |
|---|---|---|
| Cosmic rays on a planetary surface, for systems that support a crew for more than 60 days (V1 4033) | 0.9 mSv/day | 0.84 in a suit, 0.60 behind 20 g/cm², 0.65 behind 90 and 0.55 behind 180. Models 1.5 times higher give 1.26, 0.90, 0.98 and 0.83. |
| Design solar storm, the sum of the October 1989 events (V1 4031) | 250 mSv effective dose | Not tested. The stored storm doses are for the blood-forming organs, which is a different quantity. |

The published study stays below the daily limit even in a suit. With the higher models a habitat reaches it only at about 20 g/cm² and beyond about 135 g/cm², or 0.9 m of piled regolith. NASA computes effective dose with its own quality factor and a 35-year-old female body model, while the study used a male phantom. The comparison is therefore approximate, and so is the "days to 600 mSv" column. Run `python -m worldsim.radiation` to write `outputs/radiation.json`.

## Moonquake loads

[T21](TASKS.md) gathers what is known about moonquake shaking and works out what it means at lunar gravity. WorldSim runs no ground-motion simulation. The [module](worldsim/seismic.py) keeps NASA's table of the 28 shallow moonquakes that Apollo recorded from 1971 to 1976, byte for byte, with the seismic moments Oberst published for them. Shallow moonquakes are the ones that matter for structures. Deep moonquakes are too small, and meteoroid impacts need a separate treatment.

| Quantity | Value | Source |
|---|---:|---|
| Shallow moonquakes per year (detected) | 3.5 | NASA PDS table, 8 years |
| Moment magnitude range | 2.4–4.1 | Oberst 1987 moments |
| b value above Mw 3.1 | 1.15 ± 0.24 | this module; Ruiz et al. 2022 give 1.04 |
| Nearest recorded epicentre to CR1 | 165 km (N9, 1973) | NASA PDS table |
| Mw 4+ within 100 km of CR1, if spread evenly | once per 7,400 years | this module |
| 475-year peak ground acceleration, Apollo 17 site | 1.52 m/s² (0.94 lunar g) | Ruiz et al. 2022 |
| Same, over the Lee-Lincoln fault | about 2.8 m/s² (1.7 lunar g) | Ruiz et al. 2022 |
| Unanchored equipment starts to slide | 0.49–1.14 m/s² | friction 0.3–0.7 |

The one recorded shallow moonquake near the south pole, N9, is also among the largest. [Watters et al. 2024](DATA_SOURCES.md) link it to the de Gerlache lobate scarp, a fault 4 km long and 60 km from the pole. For a moonquake of magnitude 5.3 there they predict strong to moderate shaking out to at least 40 km and moderate to light shaking beyond 50 km. CR1 is 59 km from that scarp, so it lies in the outer part. Until 1 January 2027, when the paper could be read for the first time, this page said that CR1 was within the 40 km. That was wrong. A site next to an active scarp is much more exposed than the even-spread rates in the table suggest.

The only published hazard calculation for a lunar site puts the 475-year shaking at the Apollo 17 site close to lunar gravity itself. Shaking of that size would slide any unanchored object, and a regolith-covered sulfur-concrete habitat analysed with it lost global stability beyond the 475-year level ([Patiño et al. 2023](DATA_SOURCES.md)). The calculation uses ground-motion equations made for Earth, and its deaggregation sits 5.5 standard deviations above their median. Treat it as a warning, not a design value.

Slopes are the other concern. A pseudo-static check of a 1 m regolith slab gives the shaking, as a fraction of lunar gravity, at which a slope starts to slide. With the NASA reference soil, 30° slopes hold up to 1.35 g. With weak soil (0.43 kPa, 30°) they yield at 0.15 g. With the 0.1 kPa cohesion Watters et al. use, they yield at 0.04 g, and 35° slopes fail without any shaking.

The checks reproduce the moment magnitudes, the fault's maximum magnitude and the return periods of the published studies. They also show that the 1992 seismic-risk paper's recurrence equation gives one event per 64 years for its own example, against the "one in 400 years" in its text. Magnitudes for N9 differ by scale: 3.2 on Nakamura's scale, Mw 3.8 from its moment and about 5.3 in the 2024 scarp model ([T21f](TASKS.md)). Run `python -m worldsim.seismic` to write `outputs/seismic.json`.

## Local gravity

[T22](TASKS.md) works out gravity at CR1 from NASA's GRAIL mission. The [module](worldsim/gravity.py) sums NASA's GRGM1200L model (Goossens et al. 2021), a spherical-harmonic series to degree 1199 that resolves features down to about 4.5 km. It is evaluated at the CR1 ground and on two maps around it. The 36 MB model file is fetched once with the NASA maps. Points are rotated from LOLA's mean-Earth frame into the model's principal-axis frame, about 0.6 km away at the pole. Skipping that rotation would move the plumb line by 19 arcseconds.

| Quantity | Value | Note |
|---|---:|---|
| Gravity at the CR1 ground (1959 m) | 1.62270 m/s² | 0.09% below the mean surface value, 1.62422 |
| Pull of the surrounding rock | +214 mGal | 1 mGal = 0.00001 m/s² |
| Change with height | −0.226 mGal per metre | −0.187 for a uniform Moon |
| Plumb line off the direction to the Moon's centre | 75 arcsec | toward azimuth 160°; 3.7 cm per 100 m |
| Gravity across the 4 × 4 km base footprint | 1.62266–1.62407 m/s² | ground 1220–1959 m |
| Plumb line across the base footprint | 12–183 arcsec | |
| Level surface through CR1 against LOLA's sphere | −1.7 to +0.5 m within 2 km; −14.7 to +0.4 m within 10 km | the three NASA models agree within 9 cm |
| Earth's tide, 2026–2045 | adds 1.0–1.5 mGal; tilts the vertical by up to 0.7 arcsec | JPL DE421 |

For structural loads, gravity at CR1 is within 0.1% of the usual 1.62 m/s². Direction matters more. Liquids follow the level surface, and over a few kilometres it departs from LOLA's heights by metres. Pipes, tanks and drainage should be laid out on level heights. `outputs/gravity.json` lists them on a 500 m grid over the base footprint and a 2 km grid over the 20 × 20 km around it.

The sums match pyshtools, an independent code, to rounding. That check ran once; WorldSim itself needs no numpy. Free-air anomalies match NASA's own GRGM1200L grid near the south pole with an RMS difference of 13.5 mGal on a 194 mGal signal. The grid is the local solution before NASA turned it into coefficients, a step that is not exact at the grid spacing. Two other NASA models from the same data, GRGM1200B and its topography-constrained twin (Goossens et al. 2020), agree at CR1 within 1.3 mGal and 0.6 arcsec. Their formal errors are larger, 14–28 mGal and 18–36 arcsec, and set the conservative band. The plumb line still moves with the model's finest degrees, so terrain smaller than 4.5 km matters; it is added below.

### Terrain finer than GRAIL

GRAIL misses hills, ridges and crater walls smaller than about 4.5 km. [T22b](TASKS.md) adds them with the residual terrain method (Forsberg 1984): the [module](worldsim/rtm.py) takes the rock between the LOLA 20 m and 80 m ground and a smoothed copy that keeps only what the model's degree 1199 resolves, over the 61 × 61 km around CR1. Columns near each point are exact prisms (Nagy et al. 2000); farther ones are vertical line masses. CR1 stands on a ridge, 298 m above the smoothed ground.

The rock density comes from GRAIL itself. GRAIL and the terrain are passed through the same spectral window, degrees 300–600, where GRAIL is sharp. Over 202 points around CR1 their horizontal pulls then correlate at 0.99 and match at 2,520 kg/m³, next to the 2,550 GRAIL average for highland crust (Wieczorek et al. 2013). Next to GRAIL's cutoff, degrees 600–1199, the correlation is 0.91 and GRAIL carries 90% of the terrain's pull.

| Quantity | GRAIL alone | With the finer terrain (use this) |
|---|---:|---:|
| Gravity at CR1 | 1.62270 m/s² | 1.62300 m/s² (+30 mGal) |
| Plumb line at CR1 | 75 arcsec toward 160° | 76 arcsec toward 161° |
| Change with height at CR1 | −0.226 mGal per metre | −0.260 mGal per metre (first 10 m up) |
| Gravity across the base footprint | 1.62266–1.62407 m/s² | 1.62294–1.62390 m/s² |
| Plumb line across the base footprint | 12–183 arcsec | 6–189 arcsec |
| Level surface against LOLA's sphere | −1.66 to +0.47 m within 2 km; −14.7 to +0.4 m within 10 km | −1.75 to +0.36 m within 2 km; −15.2 to +0.3 m within 10 km |

Changing the smoothing cutoff to degree 900 or 1500, or the density to 2,550, moves CR1's gravity by up to 10 mGal and its plumb line by up to 2 arcseconds. Using 5 m columns instead of 80 m ones next to CR1 changes its gravity by 0.06 mGal. Not included: buried density changes, boulders and anything smaller than the 20 m map, and the lower density of the top metres of regolith ([T22g](TASKS.md)).

Run `python -m worldsim.gravity` to write `outputs/gravity.json`. `python -m worldsim.gravity --evidence --fetch` rebuilds the stored comparison in `evidence/gravity_cr1.json` (about 0.2 GB of downloads, one minute of computing).

## Tidal stretch of the interior models

Earth's tide stretches the Moon. GRAIL measures the extra gravity this adds (Love number k2) and LOLA how far the ground rises (h2). Mass and moment of inertia only say where the mass sits; k2 and h2 say how stiff the inside is. [T15c](TASKS.md) computes both for every interior model with a [solver](worldsim/love.py) for a layered, self-gravitating, compressible sphere with liquid layers (Takeuchi and Saito 1972; Saito 1974). Each [model](worldsim/moon_love.py) keeps its own densities and takes its stiffness from the seismic model VPREMOON (Garcia et al. 2011) at the same depth. The values are elastic: rock that does not creep. Over a month real rock creeps a little and stretches further, so the measured monthly k2 should be somewhat larger.

| Model | Elastic k2 at 1738 km | vs measured monthly k2 | h2 |
|---|---:|---:|---:|
| VPREMOON with its own densities | 0.02234 | −7.1% | 0.0392 |
| weber2011 | 0.02177 | −9.5% | 0.0381 |
| weber2011, mantle fitted to mass and moment of inertia | 0.02171 | −9.8% | 0.0380 |
| garcia2011 | 0.02218 | −7.8% | 0.0388 |
| garcia2011, mantle fitted to mass and moment of inertia | 0.02224 | −7.6% | 0.0389 |
| Measured | 0.024053 ± 0.00022 (GRAIL, Goossens et al. 2024) | | 0.0387 ± 0.0025 (LOLA, Thor et al. 2021) |

Every model is stiffer than the measured monthly k2 by 7–10%, and its h2 agrees with LOLA within 0.3 sigma. The density models differ from each other by only 2.4% in k2, less than the unknown creep, so the tide cannot tell them apart; it tests stiffness instead. In the weber2011 model a soft layer at the base of the mantle (330–480 km from the centre) with the rigidities proposed in the literature, 25 or 35 GPa, raises k2 by 4.7% or 3.5%. Shear waves 5% slower everywhere would match the monthly k2 without creep. Published interior models that fit k2, h2, k3 and the tidal Q with creep have an elastic k2 of 0.0195–0.024 (Walterová et al. 2023), which includes every model here. Weber et al. (2011) give 0.0232 for their own seismic model, which has a slower partial-melt layer.

The solver gives k2 = 3/2 for a fluid sphere, approaches Kelvin's solution for an incompressible solid as the bulk modulus grows, and agrees with TidalPy, an independent code, to 1e-8 on VPREMOON. That check ran once; WorldSim itself needs no numpy. The VPREMOON copy (SPECFEM3D_GLOBE) is fetched once, 3.5 kB. Its mantle and crust densities equal the Garcia et al. values the garcia2011 model was built from, which had only been relayed. Its crust-mantle step is at 28 km, while the models use 40 km ([T15e](TASKS.md)). Creep is added in the next section.

Run `python -m worldsim.moon_love` to write `outputs/moon_love.json`.

## Creep and the tidal lag

Over a month lunar rock also creeps, so the Moon stretches more than its elastic k2 says and the tide lags behind Earth's pull. The lag is given as the tidal quality factor Q: the smaller Q, the larger the lag. GRAIL and LRO tracking measure k2 and Q for both the monthly and the yearly tide (Goossens et al. 2024), and lunar laser ranging measures Q at several periods (Williams and Boggs 2015). [T15d](TASKS.md) gives the solver [creep laws](worldsim/creep.py): Maxwell (elastic, then flowing) and Andrade (with transient creep), as written by Walterová et al. (2023). By the correspondence principle the same equations then give complex Love numbers, whose phase is the lag. Each [fit](worldsim/moon_creep.py) sets a model's free numbers so it matches the monthly k2 0.024053 and Q 36.7, and then predicts the yearly tide, h2 and k3.

| Interior | Fitted | Yearly k2 | Yearly Q | Q at 3 / 6 years | h2 | k3 |
|---|---|---:|---:|---:|---:|---:|
| VPREMOON, garcia2011, weber2011: Andrade mantle | alpha 0.18–0.23, mantle 10^20.9–10^21.6 Pa s | 0.0254–0.0255 | 21–24 | 17–21 / 15–19 | 0.0420–0.0421 | 0.0098–0.0100 |
| weber2011 with its partial-melt layer as a Maxwell body, mantle alpha 0.2 | layer 4.0e15, mantle 10^24.6 Pa s | 0.0245 | 84 | 76 / 68 | 0.0422 | 0.0094 |
| weber2011 with its partial-melt layer as a Maxwell body, mantle alpha 0.3 | layer 3.4e15, mantle 10^21.9 Pa s | 0.0247 | 49 | 38 / 31 | 0.0422 | 0.0093 |
| Measured | | 0.025909 ± 0.0007 | 53 ± 14 (tracking), 41 ± 9 (laser ranging) | at least 74 / 58 | 0.0387 ± 0.0025 | 0.0163 ± 0.0007 |

Creep in the whole mantle alone fits the month but not the year: its lag grows with period, so the yearly Q comes out 2.1–2.4 sigma below the tracking value and far below the laser-ranging bounds at 3 and 6 years. The published Andrade models of Goossens et al. without a soft layer show the same, with a yearly Q of 25–35. Making weber2011's partial-melt layer (330–480 km from the centre) a Maxwell body of about 3–4 × 10^15 Pa s fixes the year: with alpha 0.3 the yearly Q is 49 and every yearly value is within 2 sigma. That viscosity is inside the 1e15–1e16 Pa s Park et al. (2025) find for a layer at the same depths and inside the range of Goossens et al.'s models with a soft layer (10^12.6–10^16.7 Pa s). No fit keeps Q at or above the laser-ranging bounds at 3 and 6 years together with the yearly values; that needs the lag to peak between a month and a year, which the [next section](#the-lag-over-years-a-soft-layer-above-the-core) finds by freeing the layer's size and rigidity.

Creep raises h2 to 0.0420–0.0422, 1.3–1.4 sigma above LOLA. k3 is 0.0093–0.0100 in every fit, close to the 0.00945 Park et al. compute for a layered Moon and within 1.7 sigma of the older primary-mission values. GRAIL's newest k3, 0.0163 ± 0.0007, is 9–10 sigma higher. Park et al. explain it by a 2–3% difference in mantle stiffness between the near and far side, which a layered model cannot have; the [last section](#near-side-and-far-side-the-degree-3-tide) adds it.

The creep laws agree with TidalPy's own to 1e-16, and the complex k2 and h2 of a fitted model agree with TidalPy to 5e-8. A homogeneous creeping sphere matches its closed form, with the difference shrinking as the rigidity over the bulk modulus. With Park et al.'s slightly larger monthly k2, 0.024223, the fits move little (alpha 0.18 to 0.17; layer 3.4e15 to 2.8e15 Pa s).

Run `python -m worldsim.moon_creep` to write `outputs/moon_creep.json` at the stored fitted values. `--evidence` refits (about 5 minutes); `--evidence --fetch` also summarises two of Goossens et al.'s published model ensembles (94 MB).

## The lag over years: a soft layer above the core

Laser ranging finds that the lag stays small over years: Q at least 74 at 3 years and at least 58 at 6 years (Williams and Boggs 2015). Walterová et al. (2023) report that among their models only those whose lag peaks between a month and a year meet these bounds, with a basal-layer viscosity of the order of 10^16 Pa s. [T15g](TASKS.md) frees the soft layer as they and Goossens et al. (2024) do: it runs from the top of the liquid core to a free top, with its own rigidity, and creeps as a Maxwell body under an Andrade mantle. For each layer top, rigidity and Andrade alpha on a grid, [the fit](worldsim/moon_soft_layer.py) sets the layer and mantle viscosities to the monthly k2 and Q, and each fit is then tested on what was not fitted: the yearly k2 and Q, the laser-ranging yearly k2/Q, h2 and the two long-period bounds.

| Interior | Fits | Match yearly tide and h2 | Q at least 74 / 58 at 3 / 6 years | Both | Layer top (km from the centre) | Layer rigidity (GPa) | Layer viscosity (Pa s) | Lag peak (days) |
|---|---:|---:|---:|---:|---|---|---|---|
| weber2011 | 201 | 103 | 45 | 21 | 512.5–562.5 | 22–28 | 10^16.06–10^16.39 | 53–92 |
| VPREMOON | 94 | 51 | 25 | 11 | 487.5–575 | 32–40 | 10^16.21–10^16.54 | 49–106 |
| garcia2011 | 129 | 58 | 34 | 7 | 487.5–562.5 | 28–36 | 10^16.14–10^16.43 | 47–90 |

The bounds can be met, but only in a narrow family: a soft layer 110–230 km thick above the core, reaching 488–575 km from the centre, with a viscosity of 10^16.1–10^16.5 Pa s, whose lag peaks at 47–106 days, under a mantle that creeps little (its own monthly Q is 125–420). That is what Walterová et al. found. The layer's rigidity depends on how stiff the rest of each model is. These fits predict a yearly k2 of 0.0252–0.0262 (measured 0.025909 ± 0.0007), a yearly Q of 35–74 (53 ± 14), Q 74–113 at 3 years and 74–142 at 6 years, and h2 0.0421–0.0423 (1.4 sigma above LOLA, as in T15d). The laser-ranging yearly Q, 41 ± 9, is the hardest to meet together with the bounds: the passing fits lie −0.6 to +3.6 sigma from it. Some passing fits sit on the edges of the grids (alpha 0.12 and 0.20, some layer tops and one rigidity), so the family may reach a little further; with a smaller alpha or a softer layer many cases have no fit at all.

The passing layers lie inside the 16th–84th percentiles of Goossens et al.'s soft-layer models (top 450–614 km, rigidity 14–60 GPa, viscosity 10^12.6–10^16.7 Pa s), which did not use the long-period bounds. Williams and Boggs derived those bounds with their own creep model, and Walterová et al. chose not to use them to reject models, so here they are a test, not a fact about the Moon.

Only the Andrade time times the mantle viscosity acts between a fortnight and 6 years: refitting with an Andrade time 100 times shorter or longer moves the fitted mantle viscosity by 2 decades and changes no prediction. The fitted mantle viscosities (10^25–10^31 Pa s) therefore stand for little transient creep, not for a stiff mantle in flow. The scan uses 10 km radial steps; every passing fit was refitted with 1 km steps and agrees to 2e-5.

Run `python -m worldsim.moon_soft_layer` to write `outputs/moon_soft_layer.json` from the stored fits, recomputing the one closest to the yearly tide for each interior (about 10 seconds). `--evidence` rescans and refits (about 15 minutes on four cores).

## Laser ranging and inner-core sensitivity

[Direct comparison with Williams and Boggs (2015)](LUNAR_TIDES.md) revisits the 39 T15g candidates. At the paper's nominal periods, 38 meet both approximate limits on the delayed tidal response k2/Q. One exceeds the three-year limit by 0.20%, too small a difference to exclude that interior given the assumptions. The same study compares the annual rotation signal in milliarcseconds.

A separate [rigidity test](LUNAR_TIDES.md#t15j--which-layers-affect-the-tide) follows up [Gevorgyan (2026)](https://doi.org/10.1093/mnras/stag2068). In two models, a 1% change in mantle rigidity above the soft layer changes the real part of k2 by about 0.91–0.95% in the opposite direction. The same change in solid inner-core rigidity has a fractional effect below 1.3 × 10⁻⁸ in the local approximation. This limits what the degree-two tide can tell us about inner-core stiffness.

## Near side and far side: the degree-3 tide

Every layered model gives k3 between 0.0090 (elastic) and 0.0100 (with creep), close to the 0.00945 of Park et al.'s layered model. GRAIL's newest value, with the extended mission, is 0.0163 ± 0.0007 (Park et al. 2025). Park et al. explain the gap by a mantle a few percent softer on the near side. Earth's degree-2 tide acting on such a Moon raises degree-3 gravity in step with the degree-3 tide, which is about 190 times weaker, so a small coupling moves the measured k3 a lot. [T15f](TASKS.md) computes that coupling with [first-order perturbation theory](worldsim/moon_lateral.py): the tidal solution of each layered interior at every radius (love.love_profile) gives the change of each degree-3 response to each degree-2 forcing through the reciprocity theorem, and Earth's tide over the two GRAIL mapping periods in 2012 (DE421 and its lunar orientation, hourly) turns that into the k3 GRAIL would fit. The pattern is Park et al.'s: the rigidity changes by mu11 percent times the orthonormal harmonic Y11 from the Moho to the core.

| Interior | Layered k3 | k3 per % of mu11 | mu11 for k3 0.0163 | Near side softer by (peak to peak) | Hemispheric step | Near side warmer by |
|---|---:|---:|---:|---:|---:|---:|
| VPREMOON, elastic | 0.00912 | −0.00422 | −1.70 | 1.66% | 1.04% | 87 K |
| weber2011, elastic | 0.00902 | −0.00416 | −1.75 | 1.71% | 1.08% | 89 K |
| garcia2011, elastic | 0.00905 | −0.00418 | −1.74 | 1.70% | 1.07% | 88 K |
| weber2011 with Park et al.'s soft layer (97% softer, 330–480 km from the centre) | 0.00918 | −0.00428 | −1.66 | 1.63% | 1.01% | 85 K |
| weber2011 with the best T15g soft layer, crept at a month | 0.00936 | −0.00437 | −1.59 | 1.55% | 0.97% | 80 K |
| Park et al. (2025) | 0.00945 | | \|mu11\| 2.74 ± 1.3 (3 sigma) | | 2–3% | 100–200 K |

The measured k3 needs a near side 1.6–1.7% softer than the far side, about 80–90 K warmer with olivine's −0.0135 GPa/K. That is within Park et al.'s range for a warmer near side, at its low end. At that difference the k3 of each order comes out 0.0161, 0.0168, 0.0161 and 0.0163 (orders 0–3), against GRAIL's 0.0159, 0.0141, 0.0173 and 0.0145 (chi-square 4.4 for four values). The mantle about 580 km deep matters most, as Park et al. find (about 600 km). A degree-1 pattern couples degree 2 only to degree 3, so k2 and the creep fits above do not change.

Per percent of mu11, these interiors move k3 about 1.6 times more than Park et al.'s model, which is why less difference is needed here. The reason is not yet traced ([T15i](TASKS.md)). Here every degree-3 coefficient and every hour count alike, while GRAIL's k3 comes from orbit fits.

The perturbation formula agrees with the layered solver for a uniform change of mantle rigidity to 7.6e-5. It obeys reciprocity and the selection rule (a cos φ pattern couples only orders that differ by one) to rounding, and the quadrature reproduces the orthonormality and gradient identities of the harmonics to 1e-12.

Run `python -m worldsim.moon_lateral` to write `outputs/moon_lateral.json` (about 5 seconds, with the JPL kernels and VPREMOON in data/nasa). `--evidence` also stores the result in `evidence/moon_lateral.json`.

## Moon map

[Map.html](outputs/Map.html) (task T23) is a globe you can zoom from the whole Moon down to the 20 m terrain at CR1. It shows:

- **Every named feature.** All 9,087 names of the IAU gazetteer (USGS file of 18 December 2026) with their centres, sizes and namesakes. Craters are drawn as circles from their listed diameters. Names appear as they become large enough to read.
- **Planned and past sites.** [data/moon_sites.csv](data/moon_sites.csv) lists 41 places with their sources: CR1 and its 4 × 4 km base footprint; NASA's Moon Base I on the Shackleton Connecting Ridge; the nine Artemis landing regions NASA named in October 2024 and the seven 2022 regions it left out; Chang'e 7 (Shackleton rim) and the four Chang'e 8 candidate areas; [VIPER at Mons Mouton](https://science.nasa.gov/mission/viper/) using the feature centre; and 17 past landings from Apollo 11 to Blue Ghost. A square is a landing region, not a landing point. NASA gives no coordinates for Moon Base I, so it is drawn as the 2022 Connecting Ridge region, and China gives none for Chang'e 7, so it is drawn as Shackleton's rim.
- **Terrain.** Heights from the 16 pixel-per-degree LOLA grid (averaged to 1/8°) everywhere, and from NASA's 2023 south-pole maps at 240 m within 200 km of the pole, 80 m within 50 km and 20 m in a 12 × 12 km square around CR1. Slope is taken across two cells, so it depends on the cell size.
- **Light.** NASA's ground-level averages of sunlight and Earth visibility over 18.6 years and its map of permanent shadow, in 240 m cells within 200 km of the pole (S-MAZARICO-2011).
- **Materials.** Lunar Prospector iron, titanium, thorium, potassium, aluminium, calcium, magnesium and silicon with one standard deviation (S-PRETTYMAN-2006). The pixels are 2° (about 60 km) but the instrument blurred about 5°, so the values describe a region, not a crater.

Region statistics count the map cells whose centres fall inside each square. The 240 m numbers below are ground-level averages; a lander deck or a mast sees more sunlight (CR1: 87.8% at 2 m and 92.1% at 10 m over 2026–2045 in WorldSim's own calculation, against 74% for its 240 m cell at ground level).

| Region | Size (km) | Median slope | Slope under 8° | Average sunlight | Best cell | Permanent shadow | Earth in view |
|---|---|---:|---:|---:|---:|---:|---:|
| CR1 base footprint | 4 × 4 | 9.7° | 34% | 43% | 94% | 1.6% | 35% |
| Moon Base I (Connecting Ridge region) | 16 × 16 | 11.2° | 31% | 29% | 94% | 2.9% | 28% |
| Peak near Cabeus B | 20 × 20 | 18.9° | 5% | 34% | 70% | 0.3% | 42% |
| Haworth | 29.8 × 29.8 | 9.5° | 38% | 25% | 76% | 1.3% | 38% |
| Malapert Massif | 21 × 21 | 17.4° | 12% | 36% | 84% | 0.3% | 50% |
| Mons Mouton Plateau | 77 × 57.5 | 10.4° | 37% | 35% | 76% | 2.0% | 73% |
| Mons Mouton | 16 × 16 | 10.6° | 32% | 29% | 78% | 2.7% | 48% |
| Nobile Rim 1 | 20 × 20 | 17.6° | 16% | 30% | 78% | 1.2% | 24% |
| Nobile Rim 2 | 20 × 20 | 10.7° | 35% | 27% | 54% | 9.8% | 36% |
| de Gerlache Rim 2 | 20 × 20 | 12.1° | 24% | 34% | 80% | 1.6% | 45% |
| Slater Plain | 20 × 20 | 7.9° | 51% | 26% | 68% | 1.8% | 27% |

Slopes in this table are over 480 m and come from the 240 m map; the 80 m map gives somewhat steeper medians where it reaches (CR1 10.8°). NASA chooses landing sites inside a region where the ground is gentle and lit, so a region's medians say little about its best site.

Checks (tests/test_moonmap.py): every 240 m cell equals the mean of the nine 80 m cells under it within the two rounding steps (1.17 m at most over 166,464 cells); the separate 20 m map, averaged in 4 × 4 blocks, matches the 80 m map with a median gap of 0.33 m when aligned and 1.8–2.3 m when shifted by one 20 m cell; Shackleton's floor is permanently shadowed and CR1 is not; Lunar Prospector puts more than 4 ppm thorium at Apollo 14 and 15 and less than 2 ppm at CR1; Apollo 11's position from NASA matches the IAU's Statio Tranquillitatis to 0.0001°. In headless Chromium the page decodes its data in about 0.4 s and the browser's heights match the Python decoder to float precision.

Rebuild the page offline with `python -m worldsim.moonmap` (2.5 s). It reads evidence/moonmap_rasters.json (10.5 MB) and evidence/moonmap_places.json (1.3 MB). To rebuild those from the pinned NASA, USGS and PDS files, run `python -m worldsim.moonmap --prepare data/nasa --fetch` (about 370 MB of downloads into data/nasa, which Git ignores, then 45 s). The IAU file changes daily, so a new copy fails its pinned digest until it is reviewed and the pin in worldsim/moonmap.py is updated. PROJECT_BUNDLE.txt leaves the two evidence files out because they are too large to paste, so a folder rebuilt from it skips the map and its 12 data tests until `--prepare` has run.

Limits. Outside the polar maps the heights are 1/8° cells (about 3.8 km at the equator), so zooming in on Apollo sites only enlarges them. Sunlight, Earth visibility and permanent shadow cover only the 400 × 400 km around the south pole. Landing plans change often; each site card says what its source said and when, and DATA_SOURCES.md says how each source was read. Nothing here is fit for site selection, construction or mission safety.

## Reproduce

From this directory in a fresh checkout, run the following commands.

    python -m unittest discover -s tests -t .
    python -m worldsim
    python -m worldsim.export_context

The model rebuilds the Earth and Moon profiles, the lunar comparisons and all three explorers. Use `python start.py --quick --no-download --no-open` to regenerate the summary page without fetching files or running the site calculation. This replaces generated reports. An offline run without optional inputs skips cache-dependent checks and may show fewer site and soil results than the saved run.

For the optional full site calculation use `python start.py` or the Windows launcher [START_HERE.bat](START_HERE.bat). It requests any missing terrain and ephemeris files. The raw site maps, survey data and JPL kernels stay in the local cache. [Data sources](DATA_SOURCES.md) identifies provenance. [The Moon report](MOON_REPORT.md) has separate commands for raw GRAIL and global LOLA data.

## What the numbers mean

The default Earth uses radial PREM density layers and tracks zone-level element totals. Earth hemispheres are symmetric in the baseline. The reference Moon solves one mantle density to reproduce mass. The extra scenarios fit two constraints and remain separate from this baseline. The reference orbit uses a two-body formula. The site analysis uses a dated ephemeris.

Read the [handoff](HANDOFF.md) and [open questions](TASKS.md) for scope. Files under history record an older handoff. Their task lists and earlier claims describe that stage of the project. No construction, mission-safety or site-selection decisions should rely on these calculations.
