# Immortalis 8.2 dev | Early matter field

Open **example/Immortalis.html** in a modern browser. No installation or internet connection is required to view the included simulation.

Start with Slice, keep Fixed scale on and switch between the four ages. The same random phases produce the same broad pattern while the contrast grows. Turn Fixed scale off to inspect fine variations within one epoch. In 3D, drag or use the arrow keys to rotate. Cut hides cells below a selected multiple of that epoch's RMS. Overlapping cells add light. For quantitative work use the slice and the arrays.

## Scope

This is a linear Gaussian realization of total matter density contrast in a periodic comoving cube. CAMB supplies the linear spectrum for each redshift. The existing Immortalis background solver supplies cosmic ages. The positions are simulated. The seed chooses the realization and never changes the fit. No inflation trajectory, particle integration, nonlinear collapse, galaxies, stellar evolution or biology is modeled by this viewer.

The v8 package identified itself as 8.0.0-dev inside Immortalis_v8_1.zip. The 8.2 development label distinguishes this local continuation. The background solver version and clock checkpoint format are unchanged.

## Reproduce

Run in this directory. The background and offline NIST check use the Python standard library. For field generation, install the optional packages in an isolated environment. The recorded versions below ran on Windows AMD64 with Python 3.15.2. Other interpreters may need different wheels.

    python -m pip install -r requirements-field.txt
    python -m unittest discover -s tests -t .
    python -m validation.check_nist
    python -m validation.check_nist --live
    python validation/run_validation.py --stdout
    python -m validation.check_field
    python -m validation.build_field --seed 17 --out run17
    python -m validation.check_field run17
    python -m validation.build_field --seed 17 --out run17ics --ics
    python -m validation.check_field run17ics

Use seed 42 to reproduce the example. Choose a fresh output directory to keep previous results. Without --out the builder replaces files in example. For the preserved v7 suite, change to legacy_v7 before running unittest discovery with the same arguments.

## Evidence from 12 December 2026

- 123 tests passed in SUITE.txt covering the original modules, CAMB comparisons and provenance. Seven more passed in FIELD_TESTS.txt. Both groups ran with optional dependencies. The separate legacy suite passed five tests from its own directory.
- Chrome headless checks covered rotation, four time selections, fixed scale, slice navigation and reset, with 1280 and 375 pixel viewport widths.
- VALIDATION_REPORT.md was generated on Windows. Two QUADPACK roundoff warnings remain visible. Integrating the same H(a) with SciPy differed by 1.74e-12 relative. The requested 1e-13 tolerance was not demonstrated. This comparison shares the expansion model.
- NIST CODATA 2022 live and archived tables matched on 20 of 53 registry entries by value, standard uncertainty, unit and exactness. Snapshot SHA-256 77fb90e66c40db3e6eb16630bc9c88e4c7c8beddbe5e71be406f2f26e3f67e67. The remaining 33 are outside this check. PDG verification remains open.
- The IAU nominal solar mass parameter was corrected to 1.3271244e20 m³/s². The reduced Planck mass now records the propagated uncertainty from G. Modified spectrum and reionization parameters clear published comparisons and mark the variant USER_MODIFIED.
- README.v8.md and VALIDATION_REPORT.v8.md preserve the original claims and results. AUDIT.md covers v7. The research folder and legacy code are historical material. Their claims are not endorsed by these checks.

## Displacement and velocity (added after the 12 December evidence above)

`immortalis.field` now also gives the first-order Lagrangian (Zel'dovich)
displacement and the linear peculiar velocity of the same realization:

- `displacement(delta, L)` solves δ = −∇·ψ with ∇×ψ = 0 spectrally, so
  ψ_k = i k δ_k / k², in comoving Mpc. Zel'dovich positions are x = q + ψ.
  Matter moves toward overdensities; for δ = A cos kx, ψ_x = −(A/k) sin kx.
- `peculiar_velocity(delta, f, L, a, H)` gives v = a H f ψ in km/s, with
  f(k) applied per mode.
- `linear_growth(k, L, redshifts)` yields P(k) and the scale-dependent growth
  rate f(k) = ½ dlnP/dlna, a central difference (Δln a = 0.01) of CAMB's
  own δ_tot spectrum at extra output redshifts, so no redshift interpolation
  enters.
- `build_field --ics` writes `ics.npz` (psi_z*, vel_z*, growth_z*, float64,
  about 49 MB for the default 64³ grid) and records RMS values and SHA-256 of
  each array in FIELD.json. `check_field` then recomputes all three and
  checks −∇·ψ = δ on the exported data. The density field and the viewer are
  unchanged; the example folder was not regenerated.

For seed 42 on the default grid (run on Linux, Python 3.13.18, same CAMB,
NumPy and SciPy versions as above):

| Redshift | f range over grid | ψ RMS (Mpc) | v RMS (km/s, 3D) |
|---:|---|---:|---:|
| 99 | 0.98172 – 0.99381 | 0.1882 | 70.886 |
| 49 | 0.98935 – 0.99274 | 0.3732 | 99.265 |
| 19 | 0.99386 – 0.99531 | 0.9267 | 155.915 |
| 9 | 0.99443 – 0.99585 | 1.8468 | 219.771 |

ψ grows as D and v roughly as a^½, as linear theory requires. The largest
displacement is far below the 12.5 Mpc cell, so no shell crossing occurs.

Evidence: tests/test_displacement.py, 14 tests. Besides spectral identities
(divergence, curl, plane-wave sign, v = aHfψ), it moves a particle lattice by
ψ, deposits it with cloud-in-cell and checks the result against the
first-order prediction, with the residual scaling as second order. The
growth rate is checked against an independent growth ODE for CDM+baryons on
the Immortalis background: within 3e-4 for k ≥ 0.045 Mpc⁻¹ at z = 9. On the
box scale they differ by up to 1.5e-3 (z = 9) and 1.4e-2 (z = 99); see
OPEN_QUESTIONS Q11. Full suite on Linux: 144 tests passed (SUITE.linux.txt),
legacy suite 5 passed. These have not been re-run on Windows.

Rebuilding seed 42 on Linux reproduced the Windows density arrays to
4e-16 relative, but not bit for bit, so the stored hashes differ. This is
the cross-platform case already flagged as open.

Not done: second-order (2LPT) displacements, so starting a simulation at
z = 9 would carry first-order transients; separate CDM and baryon fields
(this is total matter, including neutrinos); particle masses; resolution and
box-size convergence; a second transfer code.

## How the field is built

On a 64³ grid with side L = 800 comoving Mpc, the spacing is 12.5 Mpc. The cut is 0 < k < πN/L. The zero mode is removed, and the corners beyond the spherical cutoff are excluded. The assumed scalar pivot is 0.05 Mpc⁻¹. The parameters come from the supplied planck18_TTTEEE_lowE_lensing_BAO set.

For unit Gaussian white noise, the unnormalized forward FFT has mean squared modulus N³. Multiplying each mode by sqrt(P(k) N³ / L³) gives the requested ensemble power in Mpc³. The estimator is L³ |FFT(δ)|² / N⁶. The expected grid variance is sum(P)/L³. RMS here is for the band-limited grid, distinct from σ₈. The target curve averages the same discrete modes as the sample. Shell counts include both conjugate partners. No arbitrary amplitude matching is applied.

| Redshift | Age (Myr) | Sample RMS | Ensemble RMS |
|---:|---:|---:|---:|
| 99 | 16.69 | 0.014260 | 0.014212 |
| 49 | 48.00 | 0.028247 | 0.028153 |
| 19 | 191.71 | 0.070103 | 0.069868 |
| 9 | 544.04 | 0.139666 | 0.139199 |

example/field.npz contains float64 arrays delta_z99, power_z99 and corresponding pairs for the remaining epochs. Power arrays use NumPy FFT ordering. example/FIELD.json records inputs, dependency versions, epoch diagnostics, SHA-256 of each little-endian density array and shell spectra. H is in s⁻¹. The HTML packs signed 16-bit approximations. The largest absolute preview error across this example was about 1.05e-5 in δ.

The export checker recomputes the same model and validates files. This tests consistency. It cannot independently validate CAMB. Phase replay across library or hardware changes is not guaranteed. Before moving to particles, compare an independent transfer calculation and test resolution and finite volume effects. Velocities now come from the linear growth rate (see above); they are first order only.

## References

- [NIST CODATA listing](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)
- [IAU 2015 resolution B3](https://www.iau.org/static/resolutions/IAU2015_English.pdf)
- [CAMB matter spectrum API](https://camb.readthedocs.io/en/latest/results.html)
- [Planck 2018 VI, supplied fit attribution](https://arxiv.org/abs/1807.06209)
