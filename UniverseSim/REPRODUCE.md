# Reproducing the UniverseSim 8.5 development experiments

Start in **UniverseSim**. The first section checks the supplied evidence. The later sections describe a fresh integration, which takes considerably more CPU time, memory and disk space.

## Review the recorded experiments offline

Use a separate Python environment. The recorded Windows run used 64-bit CPython 3.15 and the versions in [requirements-field.txt](requirements-field.txt). Package installation may require network access. Once the dependencies are present, the two checks below work locally.

    python -m pip install -r requirements-field.txt
    python -m validation.verify_release
    python -m unittest discover -s tests -t .

The [numerical verifier](validation/verify_release.py) checks the HTML digest, the compact RAMSES allocation control, CLASS transfers, the pilot, spectral and volume comparisons, plane collapse, entropy controls and cold-volume sensitivity. It recomputes decisions from reduced measurements. It also recomputes the [recombination solution](RECOMBINATION.md), the [nucleosynthesis solution](BBN.md), the [reionization history](REIONIZATION.md), the [gas temperature after reionization](IGM.md), [reionization by measured galaxies and quasars](IONIZING_SOURCES.md), [the ultraviolet background](UV_BACKGROUND.md), [the source fit](SOURCE_FIT.md), [the helium fit](HELIUM_FIT.md), [the quasar light check](QUASAR_LIGHT.md) and [the hydrogen rate check](RATE_SHAPE.md) with the standard library and checks them against the stored records, Planck 2018 and PRIMAT. It does not integrate the large three-dimensional trajectories again.

The [test log of 19 December](TESTS_RESEARCH.txt) records 401 passing tests with the native library and the offline replay. The [test log of 18 December](TESTS_EARLY.txt) records 375 passing tests on Windows with native kernels enabled. The [force and transport test log](TESTS_FORCE.txt) records the 242 tests before the early-universe solvers. The expected result includes 28 successful pilot checks, a failed 20–40 Mpc band and unqualified cold pressure. The [original Windows run](TESTS_85.txt) passed 219 tests with the native library available. The [follow-up log](TESTS_REFINEMENT.txt) records a full 226-test run and an eight-test rerun with one new cell-average check, covering 227 distinct tests. The two optional native tests skip without that library. On 2 January 2027 the offline replay and all 926 tests, two of them with that library, passed on Linux and on Windows. One test is for Linux only and skips on Windows. [GitHub repeats them](../.github/workflows/checks.yml) for every change.

To repeat the comparison with the stored pmwd fields, use the following command in a working copy. It rewrites the summary in [runs/lpt_check.json](runs/lpt_check.json).

    python -m validation.lpt_check

If the six uncompressed local series are available under `runs/arrays/`, the following additional check reads all density frames and reconstructs the endpoint statistics. See the [data inventory](../DATA.md) for archive layouts. The offline HTML replay works without those files.

    python -m validation.verify_release --archives

## Rebuild the independent codes

Use a disposable copy of UniverseSim with an empty `runs/` directory. Leave the supplied evidence intact in the original checkout. The commands below write new measurements and assume a fresh sibling directory named `scratch`. RAMSES creates a directory for each case and refuses to overwrite it. Keep the case directories through the tracking and endpoint checks.

The examples use PowerShell on Windows. Keep GNU Fortran, GCC, G++ and their OpenMP runtime on the command search path. The recorded builds used MSYS2 GCC 16.2.0. The download step checks pinned upstream archives and the [source file hashes](validation/source_files.json) for RAMSES and CLASS. Build dates and compilers may change the executable hashes.

    $env:OMP_NUM_THREADS = '2'
    $env:PYTHONUTF8 = '1'
    $exe = '../scratch/bin/ramses3d.exe'
    $lib = '../scratch/bin/imm.dll'
    $cases = '../scratch/cases'
    python -m validation.upstream ../scratch
    python -m validation.ramses.build ../scratch/ramses ../scratch/bin
    python -m validation.class_build ../scratch/class
    python -m immortalis.native $lib
    $env:IMMORTALIS_KERNELS = (Resolve-Path $lib).Path
    python -m unittest discover -s tests -t .

## Establish the pilot and transfer checks

Run the sections in order and stop on an unexpected error. The reducer records the rejected 16³ and 32³ cold controls. The [pilot decision](validation/qualification.py) uses the smooth waves and forced cold-matter response. Keep the rejected cases for the separate pressure analysis.

    python -m validation.ramses.cases $exe $cases
    python -m validation.ramses.cases $exe $cases --tests pilot forcing --grids 64 --slow
    python -m validation.ramses.cases $exe $cases --tests cool --pressure-fix
    python -m validation.bench --out runs/check
    python -m validation.bench --out runs/check --tests pilot forcing --grids 64 --slow
    python -m validation.bench --out runs/mc --limiter mc --tests cool pilot
    python -m validation.linear_gas
    python -m validation.ramses.reduce $cases --local runs/check
    python -m validation.ramses.reduce $cases --local runs/check --tests pilot forcing --grids 64 --slow
    python -m validation.ramses.reduce $cases --local runs/check --tests cool --pressure-fix
    Copy-Item ../scratch/bin/build.json runs/ramses/build.json
    python -m validation.qualification
    python -m validation.class_check --camb --class-root ../scratch/class
    python -m validation.recombination_check --class-root ../scratch/class
    python -m validation.bbn_check --class-root ../scratch/class
    python -m validation.reionization_check --class-root ../scratch/class
    python -m validation.igm_check
    python -m validation.ionizing_sources_check
    python -m validation.uv_background_check
    python -m validation.source_fit_check
    python -m validation.helium_fit_check --cache ../scratch/helium_fit.jsonl
    python -m validation.quasar_light_check --cache ../scratch/quasar_light.jsonl
    python -m validation.rate_shape_check --cache ../scratch/rate_shape.jsonl
    python -m validation.gas_cloud_check --cache ../scratch/gas_cloud.jsonl
    python -m validation.small_cloud_check --cache ../scratch/small_cloud.jsonl
    python -m validation.early_cloud_check --cache ../scratch/early_cloud.jsonl
    python -m validation.early_path_check --cache ../scratch/early_path.jsonl
    python -m validation.photon_count_check --cache ../scratch/photon_count.jsonl
    python -m validation.island_size_check --cache ../scratch/island_size.jsonl
    python -m validation.rate_gap_check --cache ../scratch/rate_gap.jsonl
    python -m validation.rate_temperature_check --cache ../scratch/rate_temperature.jsonl
    python -m validation.gas_mix_check --cache ../scratch/gas_mix.jsonl
    python -m validation.helium_end_check --cache ../scratch/helium_end.jsonl
    python -m validation.helium_spectra_check --cache ../scratch/helium_spectra.jsonl
    python -m validation.front_heat_check --cache ../scratch/front_heat.jsonl
    python -m validation.jwst_sources
    python -m validation.hyrec_check
    python -m validation.early_view
    python -m validation.parity $lib --reference
    python -m validation.spectral --native $lib

The [JWST scenarios](JWST_SOURCES.md) use the stored fiducial source solution. The [HYREC-2 check](HYREC.md) replays the pinned samples. To regenerate those samples, follow the build instructions there. The IGM and UV background commands integrate independent SciPy Radau references for the gas slopes.

The last of the early-universe commands, `validation.early_view`, rebuilds [the viewer](runs/EarlyUniverse.html) and [its data files](runs/early_universe/README.md) from the records above and the solvers. It takes about a minute. `--check` recomputes and compares without writing.

## Run the 160 comoving Mpc volumes

The primary run starts at redshift 19 with an artificial 400 km/s sound speed and ends at redshift 2. Use the matched background for comparisons with RAMSES. The full background is a separate local experiment. The shorter thermal controls end at redshift 9. The quoted decimal below preserves the sound speed in the recorded RAMSES settings.

    python -m validation.cosmic $exe $cases --grids 32 64 128
    python -m validation.cosmic $exe $cases --grids 64 --label volume_slow --courant .15
    python -m validation.cosmic $exe $cases --grids 32 --label compact --compact
    python -m validation.cosmic $exe $cases --grids 32 64 --label thermal --cs '0.308098757501136' --z1 9 --pressure-fix
    python -m validation.cosmic $exe $cases --grids 32 64 --label thermal_slow --cs '0.308098757501136' --z1 9 --pressure-fix --courant .04
    python -m validation.cold --native $lib
    python -m validation.volume --native $lib --archive
    python -m validation.volume --native $lib --matched --label matched --archive
    python -m validation.sensitivity --native $lib --tests time first zelmap combined earlier mc band lower
    python -m validation.sensitivity --summarize
    python -m validation.volume_check --raw $cases --archives
    python -m validation.sampling --native $lib
    python -m validation.tracks $cases
    python -m validation.energy

The sensitivity command reuses the existing archived matched run. Including `matched` in the rerun would replace its 64³ record without the array hashes. Keep the archive and corresponding metadata together.

## Run the box on to today

[The run to today](TODAY.md) moves 256³ particles under gravity from redshift 19 to the present, with twelve smaller runs beside it. It needs the native library, a second small library that finds halos, the RAMSES executable from above and 10 GB of memory, and takes about three hours with four threads. `--store` keeps every finished part, and the state of a running box every 20 steps, so that a stopped run goes on from there. The last command builds [the page](runs/Today.html) and [its files](runs/today/README.md) with the maps from that folder. Without `--maps` it takes them from the page that is there.

    $halos = '../scratch/bin/halos.dll'
    python -m validation.halos $halos
    python -m validation.today_check --native $lib --halos $halos --ramses $exe --store ../scratch/today --threads 4
    python -m validation.today_view --maps ../scratch/today/n256_m512_s0.02_z19_r42.npz

The recorded run was made on Linux, where the libraries end in `.so`. There RAMSES was built with GNU Fortran 13.3.0 from the same source files.

## Run one halo again in fine detail

[The halo up close](MILKY_WAY.md) starts from the finished run to today, whose folder `--store` from the last section holds the particles and the halos of the box. It needs the library that finds halos, two more small libraries for the gravity and for the small clumps, RAMSES built for several processes, [Rockstar](https://bitbucket.org/gfcstanford/rockstar), which searches for the small clumps a second time, and [GIZMO](https://bitbucket.org/phopkins/gizmo-public), which carries one start on with gravity of its own. On Linux:

    python -m validation.halos ../scratch/bin/halos.so
    python -m validation.tree ../scratch/bin/tree.so
    python -m validation.clumps ../scratch/bin/clumps.so
    python -m validation.ramses.build --mpi ../scratch/ramses ../scratch/ramses-mpi
    git clone https://bitbucket.org/gfcstanford/rockstar.git ../scratch/rockstar
    git -C ../scratch/rockstar checkout 36ce9eea36eeda4c333acf56f8bb0d40ff0df2a1
    python -m validation.rockstar ../scratch/rockstar ../scratch/bin/rockstar
    git clone --branch FIRE3_production_runs_Sept2021code https://bitbucket.org/phopkins/gizmo-public.git ../scratch/gizmo
    git -C ../scratch/gizmo checkout 7182434ce2b0266f2941e28befad3dcdaa914091
    python -m validation.gizmo ../scratch/gizmo ../scratch/bin/gizmo
    python -m validation.milky_way_check --box ../scratch/today --halos ../scratch/bin/halos.so --tree ../scratch/bin/tree.so --clumps ../scratch/bin/clumps.so --ramses ../scratch/ramses-mpi/ramses3d --rockstar ../scratch/bin/rockstar --gizmo ../scratch/bin/gizmo --store ../scratch/milky_way --threads 4
    python -m validation.milky_way_view --maps ../scratch/milky_way/maps.json

The run takes about 8 hours with four threads, 10 GB of memory and 26 GB of disk. The store keeps every start, every finished part and each run at every date, so that a stopped run goes on from there. RAMSES and GIZMO cannot go on. If one of them was stopped, remove its folder from the store (`ramses` or `runs/GIZMO/gizmo`) and it starts again. `--only PART ...` works out single parts, such as `--only "150 million suns" plain`. Drawing the maps needs [Pillow](https://pypi.org/project/pillow/) (13.0 was used), which no other command does. RAMSES was built with GNU Fortran 13.3.0 and Open MPI 4.1.6, and GIZMO with that, the GNU Scientific Library 2.7.1 and FFTW 3.3.10. Without `--maps` the last command takes the maps from the page that is there.

The libraries were built and run on Linux only. They use OpenMP and the sorting of GNU C++.

## Give the halo a galaxy and its clumps stars

[The small galaxies in the halo](SATELLITES.md) go on from the finished runs of the last section, whose folder `--store` holds them at every date. They need the libraries for halos and for small clumps, and one more with the pull of the galaxy in it:

    python -m validation.galaxy ../scratch/bin/galaxy.so
    python -m validation.satellites_check --before ../scratch/milky_way --halos ../scratch/bin/halos.so --clumps ../scratch/bin/clumps.so --galaxy ../scratch/bin/galaxy.so --store ../scratch/satellites --threads 4
    python -m validation.milky_way_view --skies ../scratch/satellites/pictures.json

On four processor cores this took about 7 hours, up to 5 GB of memory and 9 GB of disk. The finest run alone took 3.3 hours. A stopped run goes on from its last date. Without `--skies` the last command takes the two maps of the small galaxies from the page that is there. The library was built and run on Linux only, like the others.

The list of the 67 known satellites, [satellites.csv](validation/satellites.csv), is in the repository. It was made with `python -m validation.satellites_sky dwarf_mw.csv` from the file of that name in the [Local Volume Database](https://github.com/apace7/local_volume_database), release 1.1.3.

## Refine the grid, time step and seed comparison

The first two runs isolate spatial and temporal changes for seed 42 in the full background. The remaining pairs extend the matched comparison to three seeds. The final command writes [extended_128.json](runs/extended_128.json).

    python -m validation.volume --native $lib --threads 4 --grids 192 --steps 288
    python -m validation.volume --native $lib --threads 3 --grids 128 --steps 384 --label fine_time --fixed
    python -m validation.cosmic $exe $cases --grids 64 128 --seed 43 --label seed43
    python -m validation.volume --native $lib --threads 3 --grids 64 128 --matched --seed 43 --label seed43
    python -m validation.cosmic $exe $cases --grids 64 128 --seed 44 --label seed44
    python -m validation.volume --native $lib --threads 3 --grids 64 128 --matched --seed 44 --label seed44
    python -m validation.extended --through128

## Separate the effects of particle count and mesh size

The [refinement study](REFINEMENT.md) adds three 64³ volumes with the same 128³ particle count as the fine mesh runs. The generation command recomputes those three trajectories. The projection command reads the original matched seed-42 endpoint from the local array archive. Both commands replace the corresponding measurements. A checkout with the compact data can skip both and run just the final command to rebuild the summary.

    python -m validation.refinement_split --generate 42 43 44 --native $lib --threads 3
    python -m validation.refinement_split --project runs/arrays
    python -m validation.refinement_split

## Test force resolution and gas transport

The [force study](FORCE_STUDY.md) reuses the dense particle runs above. The new integrations hold their 64³ transport grid and 128³ particle count fixed. These PowerShell commands assume the library and case paths defined above. Each command writes its own named measurements.

    $common = @('--native', $lib, '--threads', '3', '--grids', '64', '--steps', '192', '--matched', '--particle-n', '128')
    python -m validation.volume @common --seed 42 --label force42 --force-factor 2
    python -m validation.volume @common --seed 42 --label retain42 --force-factor 2 --retain-gas-self
    python -m validation.volume @common --seed 42 --label mcdense42 --limiter mc
    python -m validation.volume @common --seed 42 --label mcforce42 --limiter mc --force-factor 2
    foreach ($s in 43,44) {
        python -m validation.volume @common --seed $s --label "retain$s" --force-factor 2 --retain-gas-self
        python -m validation.volume @common --seed $s --label "mcdense$s" --limiter mc
    }
    foreach ($s in 42,43,44) {
        python -m validation.volume @common --seed $s --label "mcretain$s" --limiter mc --force-factor 2 --retain-gas-self
    }

The particle projection requires both RAMSES outputs 00003 and 00005 from **all three** 128³ cases. The optional archived RAMSES ZIP has only the seed-42 primary cases. Regenerate the other two cases as described above if repeating the raw projection. For an offline replay the compact file is already in the checkout. Skip the first command in that case.

    python -m validation.force_study --project $cases
    python -m validation.force_study
    python -m validation.transport_isolation
    python -m validation.oblique
    python -m unittest tests.test_force_mesh tests.test_force_factorial tests.test_transport_isolation tests.test_oblique

The first analysis recomputes the force comparisons from the compact spectra. The [transport study](TRANSPORT.md) integrates 64 controlled variations of a smooth flow. The [oblique experiment](OBLIQUE.md) adds 36 runs varying shear, orientation, limiter, spacing and time step. These commands rewrite the corresponding reports. To compare against the saved reports without rewriting them, run `python -m validation.verify_release`.

## Check second-order growth

The 64³ experiment varies the common quadratic coefficient. The independent pmwd field comparison concerns a single pressureless component. To regenerate those fields, install [the additional dependencies](requirements-crosscheck.txt), put the unmodified [pinned pmwd checkout](https://github.com/eelregit/pmwd/tree/0552bc0131755367574d8d51ae4fc08d6c29ecf1) on `PYTHONPATH` and preserve its original line endings. The generator checks the imported package against [the source manifest](validation/pmwd_sources.json).

    python -m validation.volume --native $lib --threads 2 --grids 64 --label ratio --kernel flat_ratio
    python -m pip install -r requirements-crosscheck.txt
    python -m validation.lpt_check --generate

## Stress the pressure treatment

The first command retains a rejected switch as a control. The plane test compares the local symmetry reduction, a separate moving-layer method and three-dimensional RAMSES. The finest moving-layer run uses 4,096 layers. The final group follows unheated gas through redshift 2 and varies the time step, pressure correction and energy treatment.

    python -m validation.dual_check --native $lib --peculiar-only
    python -m validation.dual_check --native $lib
    python -m validation.dual_check --native $lib --incoming
    python -m validation.pancake $exe $cases
    python -m validation.pancake $exe $cases --grids 64 --slow
    python -m validation.pancake $exe $cases --grids 32 64 --variants pc_b001 pc_b100 pc_energy
    python -m validation.pancake_check --native $lib
    python -m validation.layer_check
    python -m validation.plane_controls
    python -m validation.cold_volume --reference $exe --scratch $cases
    python -m validation.cold_volume --reference $exe --scratch $cases --beta
    python -m validation.cold_volume --native $lib --local cold_late cold_slow cold_dual cold_energy
    python -m validation.cold_volume --summarize --through64

## Rebuild and check the replay

The viewer builder reads the archived local frames and RAMSES density maps produced above. The final browser check is optional and requires Python Playwright and Chrome. Compare the newly generated values with [the recorded results](RESULTS.md) separately. A successful self-check only establishes consistency within the selected output folder.

    python -m validation.lab
    python -m validation.verify_release --archives
    python -m validation.browser_check --shots ../scratch/screenshots

## Unfinished extensions

The following commands describe proposed follow-up runs. No completed three-seed 192³ matched refinement or late cold 128³ comparison is claimed in this snapshot. The 192³ extension adds local refinement only. The independent RAMSES volumes in the seed comparison remain at 64³ and 128³.

    python -m validation.volume --native $lib --grids 192 --steps 288 --matched --seed 42 --label matched
    python -m validation.volume --native $lib --grids 192 --steps 288 --matched --seed 43 --label seed43
    python -m validation.volume --native $lib --grids 192 --steps 288 --matched --seed 44 --label seed44
    python -m validation.extended
    python -m validation.cold_volume --reference $exe --scratch $cases --fine
    python -m validation.cold_volume --native $lib --local cold_late --fine
    python -m validation.cold_volume --summarize
