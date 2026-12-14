# 8.4 development build

The new matter-only tests do not settle Q11 on the largest cosmological modes. See RESULTS.md for numerical and modeling limits.

---

# 8.3 development build

Q1 has partial PDG coverage. Q11 remains open. The experimental gravity run uses CDM plus baryons, z=19 and a 160 Mpc box. See GRAVITY_REPORT.md for residual uncertainties.

---

# 8.2 update to the historical questions below

Q1 partially addressed by validation/check_nist.py. Q7 now has a seeded field
viewer using CAMB. Q10 includes local field replay checks. Cross-platform
determinism remains open: seed 42 rebuilt on Linux matched the Windows arrays
to 4e-16 relative, not bitwise. Q11 is new. Consult README.md for current evidence and limits.

---

# Open scientific and engineering questions

Questions this pass could not settle, with what it would take to settle
each. Written for the next reviewer, human or machine.

Status key: **OPEN** (nobody has done it) / **BLOCKED** (needs something not
available here) / **UNDECIDED** (a choice that should be made deliberately)
/ **UNKNOWN TO SCIENCE** (not a project problem).

---

## Q1. The constants have not been verified against primary databases
**Status: OPEN. Priority: highest of this list.**

Every value in `immortalis/constants.py` was transcribed from the project
research document and standard references. Nothing was fetched from
`physics.nist.gov/constants` or `pdg.lbl.gov` in this pass. The research
document carries the same caveat for CODATA masses, Planck units, stellar
burning timescales, bond enthalpies and SEMF coefficients.

Mitigation in place: the registry is over-determined and 20 tests check the
algebraic relations between entries (`alpha` vs `a_0` vs `R_inf`, kg vs
MeV/c^2 for each particle, `Q_np` vs the nucleon masses, the Higgs vev vs
`G_F`, Planck units vs `hbar, G, c`). These catch a mistyped digit in any
single entry. They cannot catch an error that is consistent across several
entries, nor a value that is self-consistent but out of date.

To close: fetch the CODATA 2022 ASCII table and the PDG tables
programmatically, diff against the registry, and record the fetch date and
checksum. PDG 2026 drafts already shift some values (`m_s = 92.9 +/- 0.7`
MeV, `M_W = 80.3625 +/- 0.0077` GeV) — unverified, and noted in the registry.

## Q2. DESI and SH0ES parameter sets are not complete posteriors
**Status: BLOCKED on obtaining the published chains.**

`desi_dr2_cmb_LCDM` and `desi_dr2_des_dovekie_w0waCDM` carry `H0`, `Omega_m`,
`w0`, `wa` from their papers but `omega_b` and `omega_cdm` carried over from
Planck+BAO. That is exactly the parameter-mixing the ROADMAP forbids. They
are marked `INCOMPLETE` and their derived values are withheld, so they can
exercise the code path without being quotable. `planck18_BAO_with_SH0ES_H0`
is worse and is marked `USER_MODIFIED`: it grafts a local-ladder `H0` onto a
CMB fit whose densities were inferred assuming `H0 = 67.66`.

To close: ingest the published covariance or MCMC chains so each set is a
genuine correlated posterior.

## Q3. Only one Boltzmann code was used
**Status: OPEN.**

CAMB 2.0.5 was installed and run. CLASS was not: `classy` was unavailable
and was not built from source. Agreement with one code is good evidence;
agreement with two independent implementations is much stronger, and the
ROADMAP asks for CLASS *or* CAMB but the stronger claim needs both.

To close: build CLASS, run the same parameter set, add `test_class_comparison.py`
alongside the CAMB one.

## Q4. The N_eff temperature correction is an approximation
**Status: UNDECIDED (a modelling choice that should be made deliberately).**

`N_eff > 3` arises because neutrinos decouple incompletely before e+e-
annihilation, which leaves their spectrum slightly **non-thermal** (Froustey
et al. 2020; Bennett et al. 2021). This engine, like CAMB, approximates that
with a temperature rescaling `T_nu -> T_nu (N_eff/3)^(1/4)`, which
reproduces the right total energy density in the relativistic limit but not
the true spectral distortion.

Observable consequence found here: `sum(m_nu)/(Omega_nu h^2)` comes out
92.99 eV against the textbook 93.14 eV, a 0.16% difference. That is below
current sensitivity but it is a known approximation, not a rounding.

To close: implement the distorted spectra, or document the rescaling as a
permanent, stated approximation with its error budget.

## Q5. Which definition of z_eq?
**Status: UNDECIDED.**

Matter-radiation equality can be defined with "radiation" meaning photons
only, photons plus all neutrinos, or by a pressure split. The three differ
at the percent level. This engine implements all three and compares the
`planck` one (photons + total neutrino density) against Planck's 3387,
agreeing to 1.1e-4 — which is evidence that it is the right convention, but
not proof. CAMB's `zeq` differs from ours by the same 1.1e-4.

To close: read CAMB's and CLASS's source for their exact definition and
match it, or state explicitly which convention Immortalis publishes.

## Q6. The validity floor a = 1e-9 is a judgement call
**Status: UNDECIDED.**

It corresponds to T ~ 0.5 MeV, roughly e+e- annihilation. Above it the
constant-`g_*` perfect fluid is fine; below it `g_*(T)` runs from 10.75 to
106.75 and photons are reheated. The research document recommends starting a
thermal solver at T ~ 10 MeV instead, which is a *higher* temperature and so
a *smaller* `a`. The two are not in conflict — a `g_*(T)`-aware solver can
go earlier than a constant-`g_*` one — but the floor should move once
`g_*(T)` is tabulated.

To close: tabulate `g_*(T)` and `g_{*,s}(T)` and lower the floor to the
reheating temperature, which is itself only bounded (T_RH >~ 4-5 MeV from
BBN and N_eff).

## Q7. Inflation cannot be simulated from measured inputs
**Status: UNKNOWN TO SCIENCE, in part. Also a product decision.**

Earlier in this project a 3D viewer was requested that would "go through the
inflationary epoch". It was not built, and the reason is scientific rather
than a question of effort.

What is measured: the primordial spectrum that inflation is supposed to have
left behind — `n_s = 0.9649 +/- 0.0042` (Planck) or `0.9743 +/- 0.0034`
(ACT DR6), `A_s ~ 2.1e-9`, and the bound `r < 0.036`. Scale invariance is
excluded at high significance, and the perturbations are adiabatic and
Gaussian. That is real evidence for something like inflation.

What is not measured: the inflaton potential, the energy scale (bounded only
above, `V^(1/4) < 1.4e16` GeV, with no lower bound beyond ~MeV), the
duration, the start time, the reheating temperature (4 MeV to 1e16 GeV), and
anything about the pre-inflationary state. Primordial B-modes have not been
detected. ACT DR6's higher `n_s` puts Starobinsky and Higgs inflation under
2-sigma pressure, so even the favoured model class is unsettled.

A simulation that animates "the inflationary epoch" would therefore be
displaying a choice of potential, not a consequence of data. The research
document's own recommendation is the honest route: **seed the initial
conditions from the measured primordial spectrum `P(k) = A_s (k/k_*)^(n_s-1)`
and do not simulate the microphysics that produced it.**

This is implementable and worth doing. It is item 4 on the ROADMAP and
requires a transfer function from CAMB/CLASS, which exists. What should not
be done is to render a specific inflaton potential's evolution and let a
viewer believe it is what happened.

## Q8. Are these the right numerical tolerances?
**Status: UNDECIDED, deliberately.**

The ROADMAP rejects a universal 0.1% rule and asks for model-specific
tolerances. This pass sets: machine precision (<1e-13) for analytic limits
and identities; 1e-6 for CAMB background agreement; 1e-3 to 1e-4 for
published Planck derived values, limited by the significant figures Planck
prints; 1.5% for the 93.14 eV rule, limited by Q4. Each is argued at its
test. They are defensible but not canonical and a reviewer should push back
where they disagree.

## Q9. The checkpoint format is unversioned against future physics
**Status: OPEN.**

`Checkpoint` carries `format_version`, `solver_version`, `parameter_hash`
and `schedule_hash`, and refuses to restore across any mismatch. That is
right for safety but there is no migration path: a checkpoint written by
2.0.0 is simply unusable by 2.1.0 even if nothing relevant changed. Once
subsystems carry real state (particles, fields, abundances) this will matter.

To close: decide on a migration policy before the first long run anyone
cares about.

## Q10. Determinism is proven for the clock, not for the engine
**Status: OPEN, and the claim should not be overstated.**

What is tested: 118 tests including bit-identical replay from a checkpoint
through eight serialise/restore cycles, independent and reproducible RNG
branches, and reproducible subsystem substep counts.

What is **not** tested, because it does not exist yet: determinism of any
actual physics subsystem. Floating-point reduction order, threading, GPU
kernels and library versions all break bit-reproducibility, and none of
those are in play yet. The current guarantee is "the clock and the RNG are
deterministic", not "the simulation is deterministic". Do not let the second
claim be read into the first.

## Q11. Which growth rate belongs in Newtonian initial conditions?
**Status: UNDECIDED.**

`linear_growth` takes f(k) from CAMB's synchronous-gauge δ_tot. Inside the
horizon that is the Newtonian growth rate, and it agrees with an independent
CDM+baryon growth ODE on the Immortalis background to within 3e-4 for
k ≥ 0.045 Mpc⁻¹ at z = 9. Toward the 800 Mpc box scale (k ≈ 0.008) the two
separate smoothly, up to 1.5e-3 at z = 9 and 1.4e-2 at z = 99, where
(aH/k)² is a few percent. Part of that is the neutrino free-streaming
transition and, at z = 99, baryons still catching up with CDM; part is gauge.
A Newtonian N-body code started from these fields would be slightly
inconsistent on the largest modes.

To close: either use the N-body gauge (Fidler et al. 2015-2017) for initial
conditions, or start late enough and in a small enough box that (aH/k)² is
negligible, and state which. Also decide whether particles represent total
matter or CDM+baryons, since the current fields include neutrinos.

---

## Questions that are not the project's to answer

These come from the research document and belong on the roadmap only as
"things the engine must not pretend to know":

- What happened at or before the Planck time. General relativity predicts a
  singularity, which signals the theory's breakdown, not a fact.
- The nature of dark matter. Gravitationally measured, identity unknown; LZ
  (2025) excludes `sigma_SI > 2.2e-48 cm^2` at 40 GeV.
- Whether dark energy evolves. DESI DR2 + CMB prefers `w0 > -1, wa < 0` at
  about 3 sigma, reduced to 3.2 sigma and "only a weak preference" (Bayesian
  odds ~5:1) after the DES-Dovekie recalibration. Default stays `w = -1`.
- The Hubble tension. 67-68 from the CMB against 73 from the local ladder,
  with CCHP/TRGB at 70.4 putting it nearer 3 sigma than 5. Unresolved.
- Why the constants have the values they do.
- The origin of life. Monomers form abiotically — that is established, from
  Miller-Urey through Murchison to the Bennu samples. The path from
  chemistry to a replicator is not. No laboratory has produced life from
  non-living chemistry. The engine must not imply emergence is guaranteed.
