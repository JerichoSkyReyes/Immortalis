# Immortalis 8.3 dev | Gravity and verification

12 December 2026 · Windows AMD64 · seed 42

## How much confidence to place in the result

The run demonstrates gravitational growth in a periodic comoving box. Its largest modes were less sensitive to resolution than its smaller modes. At the final time, differences for wavelengths of about 20–40 Mpc reached **17.62%** in the band comparison. The output is exploratory. Do not read individual peaks as galaxies or infer precise small-scale statistics from this grid.

The comparison doubled the particles and mesh nodes per axis from 32 to 64, kept the same 160 Mpc box, time steps, phases and initial bandwidth, and shifted the interpolated fields to the finer cell centres. Both outputs were deposited onto the same 32³ analysis grid. The table measures the L² norm of the complex Fourier coefficient differences divided by the corresponding fine-run norm, not a percentage error against physical truth. The bands are in units of the fundamental wavenumber 2π/L.

| Band | Approximate wavelength | Initial difference | Final difference |
|---|---|---:|---:|
| 0 < k/k₀ ≤ 2 | 80–160 Mpc | 0.21% | 2.41% |
| 2 < k/k₀ ≤ 4 | 40–80 Mpc | 0.96% | 5.08% |
| 4 < k/k₀ ≤ 8 | 20–40 Mpc | 3.49% | 17.62% |

Some differences exist at initialization because changing particle sampling also changes the deposited field. Two resolutions do not establish a continuum limit. This run does not test finite box effects or cosmic variance.

## Solver and assumptions

The 800 Mpc linear explorer uses CAMB delta_tot, including massive neutrinos. Its four displacement and velocity snapshots reproduced the supplied rounded RMS figures on Windows. The gravity experiment separately uses CAMB delta_nonu for the combined CDM and baryon contrast. The initial field keeps 0 < k < 0.3141593 Mpc⁻¹. The longest mode has aH/(ck) ≈ 0.0144 at initialization. Choosing the shorter box and starting at z = 19 reduces sensitivity to horizon-scale corrections but does not implement a relativistic gauge conversion.

The starting positions are x = q + ψ with ψ(k) = i k δ(k)/k². The physical peculiar velocity is aH f(k) ψ(k) in Fourier space. The growth rate comes from a centred difference of half the log power over ln a with step 0.01. First-order initial conditions can introduce transients. This release does not implement 2LPT.

Positions are comoving Mpc. For peculiar velocity v in km/s, define u = a v/H₀ and E = H/H₀. With F = −∇∇⁻²δ and a as the independent variable, the integrated equations are

    dx/da = u / (a³ E)
    du/da = (3/2) Ω_cb,0 F / (a² E)

Each of the 48 logarithmic scale-factor steps uses kick–drift–kick with six-point Gauss–Legendre integration of the expansion factors. Cloud-in-cell deposition and interpolation share weights. A periodic FFT solves Poisson's equation, removing the mean and zeroing each derivative at its own Nyquist plane. There is no short-range force correction. The gravitational normalization uses Ω_cb,0 and equal particle weights. Ordinary mechanical energy is not a conserved quantity in this expanding background. No energy-balance test was performed.

## Measurements from this run

| Quantity | Result |
|---|---:|
| Age range | 0.192–3.277 Gyr |
| Mesh density contrast RMS | 0.07969 → 0.55813 |
| 3D peculiar speed RMS | 155.50 → 391.04 km/s |
| Largest fractional mass discrepancy | 1.11 × 10⁻¹⁶ |
| Largest change in the mean vector a v, by norm | 2.37 × 10⁻¹⁵ km/s |
| Largest single-step motion | 0.110 mesh cells |
| Final RMS position difference, 12 vs 24 steps | 0.02105 Mpc |
| Final RMS position difference, 24 vs 48 steps | 0.00530 Mpc |

In a separate Einstein–de Sitter single-wave test, the relative displacement error decreased from 2.169% to 0.561% to 0.145% for 8³, 16³ and 32³ grids with 32 steps. A separate 24-step evolution to z = 9 differed by 0.969% in relative L² on the longest modes from a first-order particle field using CAMB at z = 9. The comparison shares the same seed and CAMB inputs. It is not a comparison to another N-body solver.

All 25 stored states were checked by reintegrating the initial positions and velocities. Viewer coordinates use 16-bit bins with a maximum measured difference below 0.002442 comoving Mpc per component. Trail lines skip periodic jumps. The browser tests covered both viewers, including replay, rotation, time selection and mobile layout.

## Tests and source data

All ten changed paths in the supplied patch applied with matching context and checksums. The initial Windows run passed 144 tests. A subsequent Windows run passed 60 tests covering changed and added modules, including 11 additional cases. The two logs cover all 155 distinct discovered tests. The 155 were not run as one batch. The supplied Linux log is kept separately. The prior background report still has two SciPy quadrature roundoff warnings.

The offline NIST check covered 20 entries. The 2024 and 2025 PDG SQLite files were downloaded and checked against their snapshots. Seven displayed 2024 entries matched, including the direct top mass. Six also matched the 2025 edition. The top mass remains explicitly pinned to 2024. In both editions row S043M shows 80.3692 ± 0.0133 GeV while numeric columns contain 80.377 ± 0.012. The registry retains the displayed W mass. The discrepancy remains unresolved. The two databases' URLs, hashes and both readings are in validation/pdg_summary.json. This audit does not verify the entire registry or the neutron lifetime alternatives.

## Next priorities

1. Test another resolution and box size with matched large modes. Compare against an independent gravity solver before calibrating the force or extending to smaller scales.
2. Add second-order displacements, vary the initial redshift, and quantify neutrino and gauge approximations. Add a cosmological energy-balance diagnostic.
3. Complete remaining source checks and add an independent CLASS comparison. The background validity floor has not changed.

## Technical references

- [CAMB transfer variables](https://camb.readthedocs.io/en/latest/transfer_variables.html)
- [Springel, The cosmological simulation code GADGET-2, section 4](https://arxiv.org/pdf/astro-ph/0505010)
- [PDG 2025 programmatic access and database editions](https://pdg.lbl.gov/2025/api/index.html)
- [NIST CODATA table](https://physics.nist.gov/cuu/Constants/Table/allascii.txt)
