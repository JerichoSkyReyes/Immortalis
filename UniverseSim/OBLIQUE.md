# Cold gas moving across grid lines

A smooth, freely moving shear wave develops large pressure errors even when two spatial directions participate in the transport. With the wave tilted across the grid and the shear in the same plane, peak relative pressure error fell from **162.79% with minmod to 25.15% with monotonized central (MC)** at 240 cells per side and 240 steps. Removing the shear kept the relative pressure error below 10⁻¹¹ for both methods, although density errors remained. These runs use the production [gas drift](immortalis/gas.py) without gravity, shocks, cooling or entropy replacement. The default solver is unchanged.

## The same wavelength in two directions

The [experiment](validation/oblique.py) extends the [one-axis controls](TRANSPORT.md). Use a periodic unit square with dimensionless time τ, γ = 5/3 and initial sound speed 0.03 at unit density. Define

- k = (5, 0, 0) along the grid or (3, 4, 0) obliquely, with unit normal **n** = k/5.
- θ = 2π(k · **x** − 5τ), density D = 1 + 0.25 cos θ and pressure P₀ = 0.03²/γ.
- Velocity **u** = **n** + V **t** sin θ. The unit tangent **t** is either (0, 0, 1) or (−kᵧ, kₓ, 0)/5. V = 0.5 for shear and zero for the control.

Both waves travel at unit speed along their normals for one wavelength in τ = 0.2. The transverse term is orthogonal to the wavevector. Consequently θ is constant along fluid paths, velocity has zero divergence and the pressure gradient vanishes. Density and velocity follow the exact unforced Euler equations. The tilted wave exercises the x and y fluxes together. It is still a single plane wave with no variation along z.

### Averaging over a cell

The analytic reference integrates each conserved quantity over a square centered on the mesh node. For N cells per side, multiply harmonic j by sinc(j kₓ/N) sinc(j kᵧ/N), where sinc(x) = sin(πx)/(πx) with value 1 at zero. For density amplitude A = 0.25, the transverse momentum needs D sin θ = sin θ + (A/2) sin 2θ. The energy uses D sin² θ = (1 − cos 2θ)/2 + (A/4)(cos θ − cos 3θ). All three harmonics are included. Independent numerical quadrature checks these formulas.

The code exploits periodic repetition to store only one tile. At N = 240 the oblique tile is 80 × 60 cells and its spacing is 1/240 along each axis. The [tests](tests/test_oblique.py) compare several drift steps on a smaller tile with the same steps on the entire square. The axis case is constant along y, so one row suffices. The two directions have different phase sampling and cell windows. These comparisons describe orientation sensitivity in this setup only.

## Pressure and refinement

Each entry in the first four numerical columns is the largest relative L2 error in pressure at quarter-period samples. The reference reconstructs pressure from the **exact cell averages of mass, momentum and energy**. This separates the evolution error from the pressure offset already present after cell averaging. The first three columns use 240 equal steps at fixed duration, giving 12, 24 and 48 cells per wavelength.

| Direction and shear | Limiter | 60² | 120² | 240² | 240² at 480 steps | Change in final field¹ |
|---|---|---:|---:|---:|---:|---:|
| Axis, either tangent | minmod | 1680.40% | 1207.23% | 318.25% | 317.37% | 3.25% |
| Axis, either tangent | MC | 747.62% | 223.72% | 40.54% | 40.12% | 10.83% |
| Oblique, vertical | minmod | 1145.91% | 625.52% | 166.43% | 164.83% | 5.53% |
| Oblique, vertical | MC | 341.44% | 90.75% | 23.44% | 17.65% | 13.44% |
| Oblique, in plane | minmod | 1151.56% | 605.40% | 162.79% | 161.57% | 5.64% |
| Oblique, in plane | MC | 332.56% | 89.48% | 25.15% | 20.06% | 13.71% |

¹ Relative L2 distance between the two final 240² pressure fields, normalized by the 480-step field. Both tangents were integrated separately in the axis runs and gave matching pressure errors.

At 240² the oblique in-plane MC run changed by 13.71% when the time step was halved. Both time and space resolution still matter. The large percentages reflect how little thermal energy a cold flow carries. The [cosmological comparisons](FORCE_STUDY.md) use pressure fluctuations in selected Fourier bands and different initial conditions, so their percentages cannot be compared directly with this table.

## Energy and entropy

Over all 36 integrations the peak absolute drift in the domain means of mass, each momentum component and total energy was below 10⁻¹⁵. The largest summed Courant number was 0.432 rounded. No first-order positivity fallback occurred. Despite global energy conservation, the solver can convert resolved kinetic energy into internal energy as the flow mixes across cells. For the oblique in-plane case at 240² and 240 steps the [signed mean pressure budget](TRANSPORT.md#where-the-extra-pressure-comes-from) gives the following contributions relative to P₀.

| Limiter | Initial averaging | Resolved kinetic loss | Net mean pressure excess |
|---|---:|---:|---:|
| minmod | +11.01% | +171.97% | +182.98% |
| MC | +11.01% | +12.67% | +23.68% |

The pressure budget closes to within 4 × 10⁻¹³ in units of P₀. Its denominator and averaging differ from the pressure error table.

[Meenakshi et al. (2026), equations 4–5 and 18–20](https://arxiv.org/pdf/2603.26882) describe using entropy to distinguish heating processes with passive tracers. Here an analytic reference is available. At the final time the code calculates the mass-weighted mean of ln(P/P₀) − γ ln D in both the simulated and exact cell states, then subtracts the latter. This measures signed numerical entropy drift in units of the specific heat at constant volume. It uses no passive tracers or shock classification.

For the same oblique runs the entropy drift was +0.91422 with minmod and +0.07567 with MC. Without shear it was still +0.000594 and +0.0000504 respectively. The log-pressure contribution was negligible in that control, while density mixing alone changed the diagnostic. A nonzero entropy difference in numerical cells does not establish physical heating.

## Replay

From UniverseSim with the scientific dependencies installed, run

    python -m validation.oblique
    python -m unittest -v tests.test_oblique

The first command writes [all measurements](runs/oblique.json). Use `--out PATH` to write a separate record. Repeating the experiment with multiple interacting modes or shocks would require a new reference. Cold-gas temperature predictions and the shortest cosmological wavelength band remain outside the validated scope.
