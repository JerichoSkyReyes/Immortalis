# Sources and attribution

The original files reside under [Originals](Originals/README.md). The project retains their existing attribution. No new blanket license is applied to the project, user contributions, third-party code or scientific data.

## UniverseSim

| Resource | Role |
|---|---|
| [CAMB](https://camb.info/) and [CLASS](https://github.com/lesgourg/class_public/tree/9c8c7f6fa9db61d82859cd381b62ecfd360eb554) | Independent linear transfer calculations. |
| [RAMSES](https://github.com/ramses-organisation/ramses/tree/7050a55b57a71ab85d7cae0710254c80aaaa403e) | External coupled hydrodynamics and gravity in a controlled common expansion. |
| [pmwd](https://github.com/eelregit/pmwd/tree/0552bc0131755367574d8d51ae4fc08d6c29ecf1) and [JaxPM](https://github.com/DifferentiableUniverseInitiative/JaxPM) | Independent gravity and initial-condition comparisons, with different coverage for each package. |
| [Second-order initial conditions](https://arxiv.org/abs/0910.0258) and [growth calculations](https://arxiv.org/abs/astro-ph/9510137) | Numerical and theoretical context for the quadratic displacement tests. |
| [RECFAST](https://arxiv.org/abs/astro-ph/9909275) with the [helium](https://arxiv.org/abs/0711.1357) and [hydrogen](https://arxiv.org/abs/0910.4383) corrections, as in [CAMB 2.0.5](https://github.com/cmbant/CAMB); [HyRec 2020](https://arxiv.org/abs/2007.14114) through CLASS | Recombination model and comparison codes. The solver was written from the equations; constants and fit coefficients are cited in [RECOMBINATION.md](UniverseSim/RECOMBINATION.md). |
| [Planck 2018 VI](https://arxiv.org/abs/1807.06209), Table 2; [AME2020](https://doi.org/10.1088/1674-1137/abddaf); [D/H of Cooke et al. 2018](https://doi.org/10.3847/1538-4357/aaab53) | Reference parameters and derived scales, atomic masses and the deuterium abundance used in the mean hydrogen mass. |
| [PRIMAT](https://arxiv.org/abs/1801.08023) (weak rates, corrections, Tables 1, 2, 5 and 8), [PArthENoPE](https://arxiv.org/abs/0705.0290) (neutrino heating fit) and its [2021 deuterium rates and fits](https://arxiv.org/abs/2011.11537); rate fits of [Serpico et al. 2004](https://arxiv.org/abs/astro-ph/0408076) and [Cyburt and Davids 2008](https://arxiv.org/abs/0809.3240); radiative corrections of [Czarnecki, Marciano and Sirlin 2004](https://arxiv.org/abs/hep-ph/0406324); neutron lifetime and g_A from [PDG 2024](https://doi.org/10.1103/PhysRevD.110.030001) | Nucleosynthesis physics and nuclear rates, written from the papers. See [BBN.md](UniverseSim/BBN.md). |
| [PRyMordial](https://arxiv.org/abs/2307.07061) ([repository](https://github.com/vallima/PRyMordial/tree/725d8a8db3ad5ea2630580d825c9d0d69ed76533), GPL-3); PRIMAT 2024 and PArthENoPE tables in CAMB 2.0.5; `sBBN_2025.dat` in CLASS | Comparison values. PRyMordial's rate tables and abundance table are fetched at run time and checked by SHA-256; none of its code or data is stored here. |
| [Aver et al. 2021](https://arxiv.org/abs/2010.04180) helium; Cooke et al. 2018 deuterium; Bania et al. 2002 helium-3 and Sbordone et al. 2010 lithium-7, as quoted in PRIMAT Table 8; [n_TOF ⁷Be(n,α)⁴He](https://arxiv.org/abs/1606.09420) | Measured primordial abundances and a rate measurement used to bound an error. |
| [Enzo hydrodynamics](https://enzo.readthedocs.io/en/enzo-2.5/parameters/hydro.html) and [entropy evolution](https://arxiv.org/abs/0901.4107) | Context for experimental cold-gas tests. The switches implemented here are local experiments. |

See [pinned upstream sources](UniverseSim/validation/source_files.json), [pmwd source hashes](UniverseSim/validation/pmwd_sources.json) and [crosschecks](UniverseSim/CROSSCHECK.md). The third-party source trees, dependency caches and Windows binaries are omitted. Install or build them separately under their respective terms.

## WorldSim

The [source ledger](WorldSim/DATA_SOURCES.md) records PREM, element tables, JPL GM and ephemerides, GRAIL, LOLA, interior reference profiles, site maps and regolith sources. The [GRAIL notice](WorldSim/GRAIL_NOTICE.md) describes derivatives of the original crust data. The [Moon report](WorldSim/MOON_REPORT.md) identifies model assumptions and discrepancies. Large external map, ephemeris and soil caches stay outside the repository. Previous AI-generated notes are historical project records, with numerical claims checked separately where possible.
