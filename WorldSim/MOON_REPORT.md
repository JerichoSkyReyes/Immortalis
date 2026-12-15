# What the lunar models constrain

## Starting point

The supplied T15 inputs are indexed in [evidence/inputs.json](evidence/inputs.json). The loose scenario CSV, text bundle, merge notes and reply were checked against their corresponding ZIP members. The supplied interior code was integrated alongside the later WorldSim 0.4 project. Re-running the 15 original rows reproduced the [supplied CSV](evidence/T15_crust_supplied.csv) byte for byte. The original and regenerated file hashes are in [the audit](outputs/lunar_audit.json).

The main Moon uses the JPL radius of 1,737.4 km. Its mass is constrained by GM/G. For the solid moment of inertia, the calculation excludes the liquid core and retains any solid inner core. Its normalization uses total mass and a reference radius of 1,738 km. The mass-fitted model gives 0.39331807 versus 0.392728 ± 0.000012. The residual is about 0.150% or 49 reported measurement standard deviations. This ratio ignores model and other input errors. The default model remains a reference with a known discrepancy.

## Spherical alternatives

[The 84 cases](outputs/lunar_cases.csv) combine two surface conventions, two simplified core families, three crust thicknesses and seven crust laws. Five crust laws come from T15. Two additional laws use pressure-dependent pore closure and inward Runge–Kutta integration with changing gravity. Their closure pressures are illustrative values derived from the two depth scales. They have no independent calibration.

Each mantle has two adjustable endpoint densities. The solve uses mass and the solid moment. Independent Gaussian quadrature reproduced both constraints to within 3.2 × 10⁻¹⁵ fractionally. Of the 84 cases, 76 have increasing density inward and an upper mantle in the supplied comparison range of 3,150–3,360 kg/m³. This is a screening count. It has no probabilistic interpretation. [Three alternative mantles](outputs/mantle_ambiguity.csv) demonstrate that the two inputs cannot uniquely determine a density profile.

- [Radial mesh refinement](outputs/lunar_mesh_check.csv) gave a largest relative central pressure difference of 5.6 × 10⁻⁹ at 250 m steps for the cases tested.
- [Pressure integration](outputs/compaction_convergence.csv) and the shell reconstruction differ by up to 1.69 × 10⁻⁵ fractionally in boundary pressure at 128 segments across the audit. The two calculations discretize a curved density law differently.
- [Perturbing the inputs](outputs/lunar_input_sensitivity.csv) changes the fitted values. Those one-at-a-time changes omit correlations and structural uncertainty.

## Lateral crust

The [GRAIL archive](https://doi.org/10.5281/zenodo.997347) supplies the paired surface, interface, thickness and grain-density grids. For each model the integral uses its constant porosity fraction and a spatially varying grain density. The core remains spherical. The mantle density varies linearly in each radial column between a common bottom density and a common top density at the local crust base. A two-parameter fit solves for both.

| GRAIL model | Porosity | Near mean, km | Far mean, km | Volume-weighted crust density, kg/m³ |
|---|---:|---:|---:|---:|
| 1 | 12% | 30.02 | 37.98 | 2,571.7 |
| 2 | 7% | 30.83 | 39.17 | 2,717.7 |
| 3 | 12% | 38.74 | 47.26 | 2,572.4 |
| 4 | 7% | 38.58 | 47.42 | 2,718.4 |

The far side averages 7.95–8.84 km thicker in the four models. Switching from the equal-mean spherical crust to the mapped boundaries and densities decreases inferred upper-mantle density by about 0.56–0.81 kg/m³ across the [eight fits](outputs/grail_mantles.csv). This diagnostic shares gravity information with the input crust models. It does not provide an independent gravity inversion or solve for isostasy. Varying the crust and core assumptions has a much larger effect than this geometry correction.

The angular integral uses the original 0.25° principal-axis nodes, an open Fejér rule in cosine of colatitude and a periodic longitude sum. The seam at 360° is counted once. Every source node is checked for thickness equal to surface minus interface height. Integrating density against radius squared gives mass. Integrating against two thirds of radius to the fourth gives the mean principal moment. Global fits use unrounded data. The offline map uses alternate nodes with documented rounding. The two grids in [the fit record](evidence/grail.json) give an upper-mantle change under 0.000001 kg/m³ when subsampling to 0.5°.

**South-pole discrepancy.** For each of ten gridded fields the longitude average was compared to its archived degree-310 zonal series at all 721 latitudes. The 90° S grid row agrees with the previous ring's mean. At that pole the gridded surface is 118.60 m higher than the value synthesized from the archive's own coefficients. The map retains the supplied node and warns when it is selected. The integration gives both poles zero weight and recovers the degree-zero means. The cause of the discrepancy remains open.

## Surface and radial benchmarks

The [three PDS LOLA products](evidence/lola_global.json) have 4, 8 and 16 pixels per degree and different source dates. The 16-pixel grid gives angular mean radius 1,737,151.55 m and volume-equivalent radius 1,737,154.67 m. This difference of about 3.12 m explains little of the offset from 1,737,400 m. One product's extrema differ from its label. The source bytes match the published MD5. Their spread is not a measurement uncertainty. [Surface](outputs/Surface.html) uses the 4-pixel grid registered at pixel centres. The principal-axis crust maps use their own paired relief data.

[The Garcia benchmark](outputs/garcia_benchmark.csv) uses 21 density nodes from the corrected profile and compares 17 radii for gravity and pressure. The largest discrepancies occur at the listed 1,467.1 km. Inverting those two readings separately gives radii near 1,461.69 km. This diagnostic leaves the published radius untouched. The ratio of fluid inertia to solid inertia also remains different from the tabulation in Williams et al. The T15 Garcia family and the corrected reference interpolation are separate models.

## Tidal Love numbers

The [tidal stretch](README.md#tidal-stretch-of-the-interior-models) step gives every density model the stiffness of VPREMOON at the same depth. Elastic k2 then lies between 0.0217 and 0.0223 at 1738 km, 7–10% below GRAIL's monthly value, and h2 within 0.3 sigma of LOLA. Fitting the mantle to mass and moment of inertia changes k2 by under 0.3%; the core choice changes it by about 2%. The tide therefore constrains mantle stiffness and creep, not the density scenarios. A soft basal layer of 25–35 GPa adds 3.5–4.7%, and 5% slower shear waves would close the gap elastically.

With [creep](README.md#creep-and-the-tidal-lag) fitted to GRAIL and LRO's monthly k2 and Q (Goossens et al. 2024), an Andrade law through the whole mantle needs alpha 0.18–0.23 and predicts a yearly Q of 21–24, 2.1–2.4 sigma below the measured 53 ± 14. weber2011's partial-melt layer as a Maxwell body of 3.4 × 10^15 Pa s under an alpha 0.3 mantle predicts a yearly Q of 49 and a yearly k2 of 0.0247 (−1.8 sigma). With the soft layer's top, rigidity and viscosity free ([T15g](README.md#the-lag-over-years-a-soft-layer-above-the-core)), 39 of 424 fits also keep Q above the laser-ranging lower bounds at 3 and 6 years. All have a layer reaching 488–575 km from the centre with a viscosity of 10^16.1–10^16.5 Pa s, whose lag peaks between a month and a year, under a mantle with little transient creep. Every layered fit gives k3 0.0093–0.0100, 9–10 sigma below GRAIL's newest 0.0163 ± 0.0007. A [nearside-farside difference](README.md#near-side-and-far-side-the-degree-3-tide) in mantle rigidity of 1.6–1.7%, softer on the near side, gives the measured k3 in every interior (Park et al. 2025: 2.74 ± 1.3% in the same pattern); why these interiors need less than Park et al.'s is open (T15i).

## Optional raw-data reproduction

    python -m worldsim.grail --fetch
    python -m worldsim.crust --prepare data/grail/GRAILCrustalThicknessArchive.zip
    python -m worldsim.lola_global --fetch
    python -m worldsim.surface --prepare data/lola_global

The first and third commands fetch about 96 MB and 87 MB respectively when the caches are missing. Repeating them without the fetch flag uses only local data. The prepared maps reside under evidence. The integration commands write outputs/grail.json and outputs/lola_global.json. Compare these with the stored evidence before adopting any revised source. Map checksums and [the GRAIL license notice](GRAIL_NOTICE.md) accompany the data.

The site validation uses different local terrain and JPL kernels. Results at two reference points depend on terrain choice and observer height. Soil comparisons use the available measured samples. The reference strength curves carry warnings, and polar ground strength is unverified.
