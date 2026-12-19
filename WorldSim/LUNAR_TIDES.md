# Lunar laser ranging and sensitivity to deep rigidity

**38 of the 39 T15g candidates** meet the approximate dissipation limits in the original laser-ranging paper. The remaining case sits just 0.20% above the three-year limit. In a separate calculation, the degree-two response is far more sensitive to mantle rigidity than to rigidity of the solid inner core. Both results concern the existing layered models.

## T15h · Reading the laser-ranging constraints directly

[Williams and Boggs (2015)](https://agupubs.onlinelibrary.wiley.com/doi/full/10.1002/2014je004755) estimated how strongly the Moon dissipates energy from tides by fitting changes in its orientation. Sections 6 and 9 give approximate upper limits on the delayed part of the gravitational response, k₂/Q, at 1095 and 2190 days. Both depend on the assumed behaviour at shorter periods. The corresponding lower limits on Q also assume how much k₂ grows with period.

The [T15g scan](evidence/moon_soft_layer.json) has 424 fits to monthly tracking. Of those, 212 also match the existing yearly and h₂ criteria. The [new calculation](worldsim/moon_laser.py) recomputes the complex k₂ for all 424 at the paper's nominal periods and 1738 km reference radius. We use loss = −Im(k₂) and Q = |k₂| / loss. We hold the T15g fits and yearly selection fixed.

| Interior | Yearly and h₂ criteria | Original Q bounds | Same Q bounds at 1095 and 2190 days | Direct loss limits at those days |
|---|---:|---:|---:|---:|
| weber2011 | 103 | 21 | 21 | 21 |
| VPREMOON | 51 | 11 | 11 | 10 |
| garcia2011 | 58 | 7 | 7 | 7 |
| All | 212 | 39 | 39 | 38 |

- T15g used Q ≥ 74 and 58 at three and six times 365.259636 days. Switching to 1095 and 2190 days changes no selection. Applying the paper's loss limits of 3.5 × 10⁻⁴ and 4.5 × 10⁻⁴ changes one case.
- The same case is borderline with a 10 km radial step and with the separate 1 km refit. Its soft layer reaches a radius of 575 km, with 36 GPa unrelaxed rigidity and Andrade exponent 0.16 above it. At 1 km, Q is 75.465 and 106.322, and loss is 3.50691 × 10⁻⁴ and 2.49578 × 10⁻⁴. These are [response table](evidence/moon_laser.json) rows 287 in the scan and 31 in the refits, counting from zero.
- Changing both loss limits by −1% or +1% gives 37 or 39 candidates. This deliberately small sensitivity test illustrates rounding sensitivity. The paper provides no confidence interval of that size. The T15g record is unchanged.

### Annual rotation signal

Section 6.2 approximates the annual cosine term in lunar longitude by 1000 × (8.5 L(year) − 0.2 L(month) − 0.1 L(fortnight)) milliarcseconds. Here L denotes loss at a year, a month and a fortnight, respectively. We used 365.259636, 27.212 and 13.660791 days. Table 4's correction plus model tide is 5.1 ± 1.1 milliarcseconds. For the 39 refits the approximation gives 2.73–6.12 milliarcseconds. Twelve fall within one quoted uncertainty and 36 within two.

The existing yearly loss criterion comes from this same signal. This is a check in the measured units, with approximate coefficients. Counting it as additional independent evidence would double count the annual constraint. Table 4's monthly global fit has a wider uncertainty than the recommendation in Table 7. Neither replaces the tracking data used to fit T15g.

## T15j · Which layers affect the tide?

[Gevorgyan (2026), sections 6.2 and 6.4](https://arxiv.org/html/2610.02026v2) found that inner-core rigidity has very little effect in a five-layer Maxwell model. We tested that finding in the [WorldSim solver](worldsim/moon_rigidity.py) with an Andrade mantle and an elastic inner core. We used the existing T15g representatives closest to the yearly tracking measurements and h₂. The weber2011 and VPREMOON cases both have a soft layer reaching 550 km radius. The garcia2011 model has no solid inner core.

At fixed density, geometry, bulk modulus, viscosity and creep parameters, we changed the unrelaxed shear modulus μ in one region at a time by factors exp(±0.01). For each positive observable X, the slope is the difference in ln(X) divided by 0.02. A slope of −0.91 means that increasing rigidity by 1% lowers X by about 0.91% locally. The [table](evidence/moon_rigidity.json) covers 27.212, 365.259636, 1095 and 2190 days.

| Region | Slope of Re(k₂) across both models and four periods | Slope of loss |
|---|---:|---:|
| Solid inner core | −1.25 × 10⁻⁶ to −1.10 × 10⁻⁶ | −1.31 × 10⁻⁶ to +4.25 × 10⁻⁸ |
| Soft layer | −0.0391 to +0.00212 | +0.000518 to +1.171 |
| Mantle above the soft layer | −0.955 to −0.911 | −1.548 to −0.992 |

Halving the log perturbation changed any slope by less than 8.4 × 10⁻⁶. Halving the radial step from 1 km to 500 m changed any slope by less than 2 × 10⁻¹⁰. The calculation supports weak sensitivity to inner-core rigidity in these two cases. It does not resolve the core's size, establish unique parameter values, reproduce the paper's mode decomposition or explain the outstanding degree-three discrepancy.

## Reproduce

Run from WorldSim with Python 3.10 or later. The saved tables are keyed to the SHA-256 of T15g's evidence and preserve its row order.

    python -m worldsim.moon_laser
    python -m worldsim.moon_rigidity
    python -m unittest tests.test_lunar_laser

To recompute the tables from fitted parameters, use the following commands. Only the first command may need network access. It verifies the VPREMOON data. The other commands replace the two new evidence files.

    python -c "from worldsim.moon_love import fetch_table; fetch_table()"
    python -m worldsim.moon_laser --recompute
    python -m worldsim.moon_rigidity --recompute
