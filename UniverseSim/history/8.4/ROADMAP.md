# 8.4 development build

Item 4 now includes 2LPT, finer mesh tests, independent engine checks and a controlled gas experiment. Convergence below 20 Mpc, full cosmological hydrodynamics and cooling remain open.

---

# 8.3 development build

Items 1 and 4 advanced. Particle mesh, leapfrog, step and resolution checks now run. See GRAVITY_REPORT.md for the outstanding work. Earlier plans follow.

---

# 8.2 progress

Item 1 remains partial. 20 of 53 entries checked with NIST. PDG remains open.
Item 4 is now partial. A periodic Gaussian grid uses CAMB linear spectra, with
first-order (Zel'dovich) displacement and linear velocity from CAMB's f(k).
Next steps are 2LPT, resolution and box convergence, an independent transfer
comparison, then a periodic N-body integrator.
Particle dynamics and hydrodynamics remain open. Below is the inherited v8 plan.

---

# Research and engineering roadmap

Updated 12 December 2026. The original is preserved verbatim as
`ROADMAP.original.md`; its ten items and acceptance criteria are unchanged in
substance below, with status added. External links are research starting
points and were not independently checked in this pass.

Status key: **DONE** / **PARTIAL** / **NOT STARTED**.

---

1. **Constants registry — PARTIAL.**
   Exact SI, measured CODATA with uncertainties, PDG data, correlated
   cosmological parameter sets. Audit primary references. Do not mix
   independently fitted parameters.
   *Done:* `immortalis/constants.py` (63 entries with value, unit, standard
   uncertainty, provenance status, source) and `immortalis/parameters.py`
   (frozen hashed parameter sets that refuse to be mixed; `variant()`
   re-flags and clears derived values). Over-determined relations are tested.
   *Outstanding:* values were transcribed, not fetched from
   https://physics.nist.gov/constants or https://pdg.lbl.gov . See
   OPEN_QUESTIONS Q1 — the highest-priority open item in the project.

2. **Background — DONE for the homogeneous background; PARTIAL overall.**
   FLRW, distances, redshift, neutrino transition, thermal history.
   *Done:* `immortalis/cosmology.py`. Species-resolved (photons, massless and
   massive neutrinos via the exact Fermi-Dirac energy integral, baryons, CDM,
   curvature, CPL dark energy). Compared against CAMB 2.0.5: H(z) to 2.7e-6
   out to z = 1e8, distances to 9.6e-7, r_drag to 1.7e-6. See
   `VALIDATION_REPORT.md`.
   *Outstanding:* CLASS not run (Q3). Thermal history with g_*(T) not
   tabulated, so the validity floor sits at a = 1e-9 (Q6).
   Compare CLASS https://github.com/lesgourg/class_public and
   CAMB https://camb.info/ .

3. **Early chemistry — NOT STARTED.**
   Import validated BBN and recombination results; track abundance
   uncertainties. Do not infer pre-inflation physics. Use PRIMAT, AlterBBN,
   HyRec.
   *Note:* `z_star` and `z_drag` are currently **inputs** from Planck, not
   solved. The sound horizon given them is validated, which is a strong test
   of H(a) but not a recombination calculation.

4. **Structure — NOT STARTED.**
   Initial density field from transfer functions, periodic comoving N-body,
   leapfrog, convergence and conservation diagnostics; then hydrodynamics.
   Study GADGET-4 https://wwwmpa.mpa-garching.mpg.de/gadget4/ and
   IllustrisTNG https://www.tng-project.org/ .
   *Note:* this is where the measured primordial spectrum
   `P(k) = A_s (k/k_*)^(n_s-1)` enters, and it is the honest substitute for
   simulating inflation (OPEN_QUESTIONS Q7).

5. **Stars — NOT STARTED.** Stellar evolution tracks, mass and metallicity,
   enrichment and feedback. MESA https://docs.mesastar.org/ .

6. **Planets — NOT STARTED.** Accretion, orbital dynamics, interiors,
   atmospheres, climate, energy budgets. NASA Exoplanet Archive
   https://exoplanetarchive.ipac.caltech.edu/ ; JPL Horizons
   https://ssd.jpl.nasa.gov/horizons/ .

7. **Chemistry — NOT STARTED.** Validated nonbiological reaction networks,
   elemental and charge balance, thermodynamics, equilibrium and kinetics.
   NIST Chemistry WebBook https://webbook.nist.gov/chemistry/ ;
   Cantera https://cantera.org/ ; KIDA https://kida.astrochem-tools.org/ .

8. **Biology — NOT STARTED.** Abstract non-pathogenic cellular and ecological
   models, resource constraints and uncertainty. Origin of life is
   unresolved; no guaranteed emergence or human lifespan prediction. Keep
   longevity research isolated.
   *Status:* the longevity material remains isolated in `research/` and is
   wired into nothing.

9. **Time — DONE.**
   Physical seconds, adaptive subsystem steps, checkpoint + deterministic
   replay, branch IDs, seed and RNG state, solver version and parameter hash.
   No negative integration as universal rewind. Rendering independent of
   solver.
   *Done:* `immortalis/clock.py`. Time is a pure function of an integer step
   index, so pause/resume is bit-identical to a straight run (tested through
   eight serialise/restore cycles). PCG32 with a two-integer JSON-safe state
   replaces `random.Random`, whose Mersenne state is 625 ints and not
   guaranteed stable across versions. Checkpoints carry solver version,
   parameter hash and schedule hash, plus a digest, and refuse to restore
   across a mismatch. Rewind restores a checkpoint and replays forward.
   `Snapshot` is a frozen view with no reference back to the clock.
   *Caveat:* determinism is proven for the clock and RNG, **not** for any
   physics subsystem, because none exists yet (OPEN_QUESTIONS Q10). Do not
   let the stronger claim be read into the weaker one.

10. **Visualization — NOT STARTED, deliberately deprioritised.**
    Adaptive spatial detail, real catalogs separate from synthetic
    predictions, provenance overlay. Benchmark scientific accuracy,
    performance and visual quality separately.
    *Note:* a 3D inflationary-epoch viewer was requested earlier and was not
    built. The reason is in OPEN_QUESTIONS Q7: the primordial spectrum is
    measured but the inflaton potential, energy scale, duration and reheating
    temperature are not, so such a view would render a model choice as if it
    were data. The provenance overlay called for in this item is the right
    mechanism and should come first.

---

## v6 audit (unchanged from the original, and still accurate)

Legacy code uses `Math.random` during evolution despite deterministic seed
claim, frame-dependent time, invented element transmutation, downward
gravity, asymmetric forces, in-place updates, toroidal wrapping without
minimum-image distances, occupancy proxy for clusters, element Shannon
entropy not thermodynamic entropy. Preserve UI as legacy toy, not a validated
physics engine. Aging model has assumed transfer factors and invented
physics-to-biology mapping; keep separate.

*v8 note:* `research/universe-generator-v6.jsx` was not re-audited this pass
and is wired into nothing. The assessment above stands.

## v7 audit

See `AUDIT.md`. Ten code findings (F1-F10) and five research-document
findings (R1-R5). The substantive one is F1: Planck's `Omega_m = 0.3111`
includes the massive neutrino, so pairing it with `Omega_r = 9.1e-5` counted
that neutrino twice and never let either species change regime, giving H(z)
errors up to 2.1e-3.

## Acceptance criteria (unchanged)

Every module documents units, validity domain, source and numerical
tolerance. Check analytic limits, convergence, conserved quantities where
appropriate, and independent reference outputs. Observational uncertainty is
not the same as numerical error. Use model-specific tolerances rather than a
universal 0.1% rule.

*v8 compliance:* `immortalis/cosmology.py` states its validity domain in the
module docstring and enforces it in code. Analytic limits (Einstein-de
Sitter, de Sitter, flat matter+Lambda) agree to <= 5.6e-16. Convergence is
swept and cross-checked against SciPy QUADPACK on identical H(a). Every
validated quantity reports numerical reproduction and observational offset
separately. Tolerances are argued per quantity at the point of assertion,
not set globally.
