# Gas pressure error under controlled forcing

A smooth wave can acquire a large numerical pressure error even with **no gravity calculation**. With cold gas, transverse shear and 512 cells, the peak relative error in pressure from gas evolution was 94.62% using minmod and 13.21% with the monotonized central (MC) limiter under prescribed pressure support at 320 steps. Removing the shear under exactly the same prescribed acceleration brought these errors down to 0.607% and 0.171%. Turning the force off in a separate shearing wave still left large errors.

This identifies a transport error in a controlled problem. The experiment cannot assign a fraction of the [three-dimensional pressure discrepancy](RESULTS.md) to this mechanism. It also does not qualify MC for shocks or change the production default.

## A wave with a known solution

Use a periodic unit interval in dimensionless supercomoving coordinates. Set θ = 12π(x − τ), density D = 1 + 0.25 cos θ and velocity (1, V sin θ, 0). The wave advances one wavelength in τ = 1/6. The six wavelengths across a box give the same mode number as one wave inside the earlier 20–40 Mpc band. The velocity scale and sound speeds here are independent test parameters.

- In the supported wave, P = c² D^(5/3) / (5/3). Prescribe the acceleration g = (∂P/∂x)/D along the direction of travel.
- In the freely moving wave, P = c² / (5/3) everywhere and g = 0. The density and velocity profiles are unchanged. The pressure profile differs so that this wave also has an exact solution.
- The cold supported wave with V = 0 has the same density, pressure and acceleration history as its shearing counterpart. The other cases use V = 0.5. The sound speed parameter c is 0.30 for warm and 0.03 for cold gas.

Every field travels with the flow. The velocity has zero divergence. The pressure gradient cancels the force in the longitudinal momentum equation. The transverse velocity is advected and the exact solution produces no shock heat.

The [experiment](validation/transport_isolation.py) integrates the analytical conserved fields over each cell by 12-point Gauss–Legendre quadrature. Each half-kick uses the prescribed pressure difference between cell faces divided by cell width and **exact** average density. Both limiters see identical accelerations at the same times. The code uses the production total-energy kick and drift routines on one active spatial axis. There is no particle assignment, Poisson solve, gravity feedback, cooling or entropy replacement.

## Spatial and temporal controls

The entries below give peak L2 pressure error as a percentage at fixed 320 steps, sampled after each quarter wavelength. The reference pressure is reconstructed from the **exact cell averages of the conserved fields**. This comparison separates evolution error from the pressure offset introduced by spatial averaging.

| Wave | Limiter | 64 cells | 128 cells | 256 cells | 512 cells |
|---|---|---:|---:|---:|---:|
| Warm supported | minmod | 57.051% | 23.924% | 5.394% | 1.155% |
| Warm supported | MC | 31.437% | 5.044% | 0.672% | 0.104% |
| Warm free | minmod | 59.226% | 25.212% | 5.714% | 1.223% |
| Warm free | MC | 32.774% | 5.301% | 0.676% | 0.085% |
| Cold supported | minmod | 1552.490% | 1314.866% | 385.777% | 94.624% |
| Cold supported | MC | 815.611% | 282.290% | 51.046% | 13.212% |
| Cold free | minmod | 1585.870% | 1373.782% | 407.528% | 100.045% |
| Cold free | MC | 833.224% | 294.970% | 53.722% | 13.729% |
| Cold supported without shear | minmod | 13.166% | 4.779% | 1.879% | 0.607% |
| Cold supported without shear | MC | 6.183% | 1.753% | 0.551% | 0.171% |

At 512 cells, the cold supported wave produced the following errors under step refinement.

| Limiter | 320 steps | 640 steps | 1,280 steps |
|---|---:|---:|---:|
| minmod | 94.624% | 93.854% | 93.780% |
| MC | 13.212% | 9.245% | 9.467% |

MC has a lower error here, but its response to time refinement is nonmonotonic. The relative L2 change between its final pressure fields fell from 8.713% to 2.184% on the two successive step halvings. A small change in a scalar error statistic can conceal a larger change in the pressure field.

## Where the extra pressure comes from

Averaging total energy and momentum in a cell hides velocity differences inside that cell. Reconstructing pressure from these averages counts the unresolved kinetic variance as internal energy. During transport, numerical mixing can also lower the resolved kinetic energy while conserving total energy. The signed **mean** pressure budget separates these effects from work by the imposed force.

For the cold supported wave at 512 cells and 1,280 steps, the percentages below use the exact spatial mean of physical pressure as denominator. Each row adds to its net error up to rounding. These mean errors measure a different quantity from the L2 norms above.

| Limiter | Cell averaging | Resolved kinetic loss | Applied work | Net mean pressure error |
|---|---:|---:|---:|---:|
| minmod | +3.426% | +95.253% | −0.032% | +98.647% |
| MC | +3.426% | +6.012% | −0.021% | +9.417% |

The exact translated wave has constant total energy. The pressure change from kinetic loss is (γ − 1) times the difference between the resolved kinetic energies of the exact and simulated cells. The work term uses the momentum before and after each kick. Across all 64 runs the largest absolute normalized pressure-budget residual was below 4 × 10⁻¹³. Maximum absolute mean mass, momentum and total-energy residuals after accounting for the source were below 10⁻¹⁵ in these dimensionless units. The largest Courant number was 0.3591 when rounded. No positivity fallback was needed.

## Reproduce

From UniverseSim with the scientific Python dependencies installed, run the following commands. The first writes the [measurement record](runs/transport_isolation.json) and accepts an alternate path through `--out`.

    python -m validation.transport_isolation
    python -m unittest -v tests.test_transport_isolation

The record also includes density perturbation and momentum errors, pressure relative to the cell average of physical pressure, half-step repeats at 128 and 512 cells and quarter-step repeats for both cold shearing waves at 512 cells. The [tests](tests/test_transport_isolation.py) cover analytical cell means, forcing, thermal bias, the energy budget, conservation and refinement. The next useful comparison is a matched three-dimensional shear control with independently varied transverse and longitudinal resolution.
