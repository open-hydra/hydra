# Changelog

All notable changes to Hydra are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- `hydra-MI2` builds with `--use-mpi`: MOSE and ICE run on MPI ranks, both on MOSE's partition of the blocks, each
  rank with its OpenMP threads. The coupler works on the cells of a block on the rank that owns it, and its sums over
  the blocks run in block order, so the results do not depend on the number of ranks. Rank 0 writes the log; the
  other ranks write theirs to `MI2-rank<r>.log` (`figaro clean` removes them). The ranks stop together, naming the
  file, when they did not all read the same `input.ini`, `filelist.txt`, phase file or coupling file at set-up; a
  re-read of `input.ini` during the run is rank 0's text on every rank. Test cases `mpi-ice`, `mpi-shared`,
  `mpi-channel`, `mpi-levels` and `mpi-stops`. See [MPI ranks](docs/user/mi2.md#mpi-ranks).
- `hydra-MI2` with `--use-mpi`: a time-accurate IGLOO runs on the ranks too (IGLOO 2.4), on MOSE's partition. Each rank
  integrates the parcels in the cells of its blocks and hands a parcel on to the rank of the block it enters; each rank
  hands IGLOO the gas and the inlet records of its own blocks, and any partition of the blocks is allowed. A coupled run
  on ranks is not bit-identical to one rank when parcels share cells. Test cases `mpi-igloo`, `mpi-three` and
  `mpi-injection`. See [MPI ranks](docs/user/mi2.md#mpi-ranks).
- `hydra-MI2` with `--use-mpi`: a steady IGLOO runs on the ranks too (IGLOO 2.4). A rank stops a parcel where it
  enters another rank's block and hands it over at the end of the sweep; on a gas that does not change, the sweeps
  equal one rank's from the (K + 1)-th on, K the most hand-overs of one parcel. IGLOO's generated mass, its law
  channels and its births work on the blocks of each rank; the under-relaxation store is gathered on rank 0 with
  MOSE's field and read back on any number of ranks, used on every rank or on none. Give the last cycle that runs
  IGLOO at least K + 1 coupling steps. Test cases `mpi-steady` and `mpi-births`. See [A steady IGLOO on ranks](docs/user/mi2.md#a-steady-igloo-on-ranks).
- `hydra-MI2` with `--use-mpi`: MOSE's grid levels (a start on its coarse grids, its multigrid cycle) with ICE and with
  IGLOO on several ranks. Each rank restricts ICE's rates and IGLOO's Eulerian fields on its own blocks (IGLOO's rates
  on every block, which its sweep leaves summed on every rank), and rank 0 prints the restriction's totals. Test case
  `mpi-levels`. See [MOSE's grid levels](docs/user/mi2.md#moses-grid-levels).
- Tests: in an MPI build ctest registers the rank cases (label `mpi`), each leg of a case with legs as its own test,
  with the ranks it starts as its `PROCESSORS`; `test/MI2/run.sh -l <legs>` runs some legs of a case.
- `[HYDRA-IO] atomic-output` (`true`, `nosync`, `false`; default `true`): the coupler's whole files, the coupled walls
  of `hydra-MF` and `hydra-AF` (`hydra-wall`) and `hydra-MI2`'s `coupling.tec`, `igloo-relaxation.bin` and
  `population.bin`, are written under a temporary name `<name>.part.<ext>`, synced and renamed over the final name
  (`nosync`: without the sync; `false`: in place), through ORION's `Lib_AtomicFile`; the value is also the default of
  each solver whose own `[<solver>-IO] atomic-output` is absent (MOSE and FUSS in `hydra-MF`, ARES and FUSS in `hydra-AF`, MOSE, ICE and IGLOO in `hydra-MI2`), handed over
  before its set-up. Another value stops the run. The temporary files of the coupler's files a stopped run left are removed at the start of every run, the
  restarts included, and at its normal end. On MPI ranks rank 0 writes the coupler's files (IGLOO's population, which
  IGLOO gathers on it, and the under-relaxation store, whose blocks it gathers), warns when one cannot be written and
  removes their temporary files: no rank stops (`mpi-stops` legs `unwritable`, `cleanup`, `invalid`, `relax`,
  `relax-full`). See
  [How the files are written](docs/user/mi2.md#how-the-files-are-written).
- `hydra-MI2`, `[MI2-Channels]`: the end of the run counts the (species, cell, iteration) in which the channels whose
  mass IGLOO already holds got less than they asked while other channels of the species asked too, and those of them
  in which the others took mass: none, as the first are served first.
- `hydra-MI2`, `[HYDRA-IO]`: outputs the solvers write together. `sol-dcoupling` sets the coupling steps of the run
  between those of MOSE, ICE and IGLOO in the cycles that do not share their steps; `sol-diter` and `sol-dtime` set the
  MOSE iterations and the physical time between those of MOSE and ICE in the cycles that do. `hydra-MF` and
  `hydra-AF` refuse the three keys. See [Output files](docs/user/mi2.md#output-files).
- `hydra-MI2`: IGLOO writes its particle and grid files at those outputs, at the end of each cycle in which it sweeps,
  at the sweep before each re-read of `input.ini` and at its last sweep, tagged with MOSE's output number or the
  coupling step when `[MOSE-IO] sol-overwrite = false`; the end of the run says which of its sweeps is on disk.
- `hydra-MI2`: MOSE and a time-accurate IGLOO (`[IGLOO-Numerics] time-accurate = true`) take each time step together,
  stage by stage at MOSE's stages; the books of such a step and IGLOO's relaxation time in the coupling report. IGLOO's
  parcels start at MOSE's time at the first step IGLOO shares, and their time advances with the steps it shares: ICE
  may share MOSE's steps in the cycles before, or after once IGLOO is frozen to the end of the run, and a cycle in
  which IGLOO would share steps again after steps it sat out is refused. The population of a time-accurate IGLOO, at
  its parcels' time, is written with MOSE's restart field and read back by a restart. Test case `igloo-exchange` and
  the IGLOO blocks of `shared-step`. See
  [MOSE and a time-accurate IGLOO](docs/user/mi2.md#mose-and-a-time-accurate-igloo).
- `hydra-MI2`: a time-accurate IGLOO's phase enters at its inlet faces (`[IGLOO-BC] parcels-per-cell`, IGLOO 2.2);
  the coupling report's `igloo-injected` line gives, per material, the mass released since the run's start and the
  mass the inlet faces hold. Test case `igloo-injection`. See
  [MOSE and a time-accurate IGLOO](docs/user/mi2.md#mose-and-a-time-accurate-igloo).
- `hydra-MI2`: MOSE, ICE and a time-accurate IGLOO take each time step of a cycle together, stage by stage at MOSE's
  stages, both condensed solvers on the gas of each stage; the step bounds the two loads together (1/dt = 1/ICE's
  relaxation step + 1/IGLOO's offer). Such a cycle needs ICE's time-scheme equal to MOSE's and `tau-factor` above 0,
  checked before each step too, with ICE's `time-accurate`, as ICE reads its own `input.ini` again during the run; the
  clocks of the solvers that share a step are checked after it. ICE and IGLOO exchange no mass with each other in
  such a cycle. Test case `three-exchange` and the three's blocks of `shared-step`. See
  [MOSE, ICE and a time-accurate IGLOO](docs/user/mi2.md#mose-ice-and-a-time-accurate-igloo).
- `hydra-MI2`: a time-accurate IGLOO writes its outputs (its source, its parcels in flight, with `[IGLOO-Erosion]` its
  wall file) at every common output of `[HYDRA-IO]`, also in a cycle it sits out, and at the end of the run, named as
  MOSE's fields by `[MOSE-IO] sol-overwrite`; its population is written after them, with each write of MOSE's restart
  field and at each of its outputs while that field holds the current state, so that a restart goes on with the wall
  window they leave open. Test case `igloo-outputs`.
- `hydra-MI2`: a pyrolysing fuel wall (MOSE `504`) loaded with IGLOO's phase injects it: on the cells whose section
  gives `<phase>-krho` (a particle inlet `401` there, ATLAS) the coupler hands IGLOO the gas mass flow the wall blows
  and its blowing velocity, and IGLOO injects `krho/(1 - krho_tot)` times that flow at kV times that velocity; nothing
  while the surface is inert. Before, a `401` on a `504` stopped the run. Needs MOSE 1.2.0, which sets the blown flux
  of a `504` for the couplers (with the binder volume fraction of a loaded fuel). ICE is not handed the wall's flow,
  and the heat that brings the particles to the wall temperature is not in MOSE's wall balance. Test case
  `pyrolysis-wall-inlet`. See [Gas to the condensed solvers](docs/user/mi2.md#gas-to-the-condensed-solvers).

### Changed

- `hydra-MI2`: a MOSE restart that cannot use IGLOO's under-relaxation store (missing, not whole, of another mesh, or
  written at another MOSE iteration than the restored field) says so with a `[WARNING] MI2:` line (before: an `[MI2]`
  note): its first relaxed block takes IGLOO's source whole, and the run does not continue the one it restarts.
- `hydra-MI2`: a coupler's file that cannot be written (`coupling.tec`, `igloo-relaxation.bin`, `population.bin`) is a
  warning, `[WARNING] <file> was not written (status N)`, and the run goes on with the previous file: before, the run
  stopped (`error stop 1`). Their temporary names are `<prefix>coupling.part.tec`, `<prefix>igloo-relaxation.part.bin`
  and `<prefix>population.part.bin` (before: `<file>.part`); every write and close of the relaxation store is checked.
- `hydra-MF` and `hydra-MI2` require MOSE 1.2 or a later 1.x release (`cmake/Releases.cmake`): the gas flux a
  pyrolysing wall `504` blows and its blowing velocity, which `hydra-MI2` hands IGLOO (with MOSE 1.1 `hydra-MI2` does
  not compile). A `deps.lock` that holds an older MOSE selects again.
- `hydra-MI2` requires IGLOO 2.2 or a later 2.x release (`cmake/Releases.cmake`): IGLOO's writes during the run,
  its time-accurate step and the time of its parcels; the offer and the relaxation time inside a step, taken in the
  cell of each parcel's stage state; the injection at its inlet faces in a time-accurate run and `injected_totals`,
  which the coupling report reads. A `deps.lock` that holds an older IGLOO selects again.
- Every application requires ORION 2.3 or a later 2.x release (`cmake/Releases.cmake`): its `Lib_AtomicFile`, through
  which `[HYDRA-IO] atomic-output` writes the coupler's files and the coupled walls (with ORION 2.2 hydra does not
  compile). A `deps.lock` that holds an older ORION selects again.
- `hydra-MF`, `hydra-AF` and `hydra-MI2` require MOSE 1.3, FUSS 1.3, ARES 1.4, ICE 3.2 and IGLOO 2.5 or a later release
  of the same major version (`cmake/Releases.cmake`): each solver's `[<solver>-IO] atomic-output`, whose default
  `[HYDRA-IO] atomic-output` sets (with the earlier releases hydra does not compile). A `deps.lock` that holds an
  older release selects again.
- `hydra-MI2`: a case directory without `filelist.txt` stops with `[ERROR] MI2: no filelist.txt in the case folder`
  and exit status 1; it printed `Error opening filelist.txt` and exited with status 0.

### Fixed

- `hydra-MI2` built with ifx: on several MPI ranks the output of the ranks other than 0 goes to their `MI2-rank<r>.log`,
  as with gfortran. It went to the output of rank 0's run, and those files were empty: ifx is now given
  `-assume noold_unit_star` (`cmake/SetFortranFlags.cmake`). A build folder made before keeps its old options until it is
  made anew (`figaro build`).
- `hydra-MF` and `hydra-AF`: the coupled wall written as vtk (`[HYDRA-IO] coupling-format = vtk ascii` or `vtk raw`)
  spans its blocks. The sizes of the wall's blocks were never set (since 1.0.0), and ORION's vtk writer sizes a block
  file by them: built with gfortran the run stopped at the first write of the wall (a segmentation fault), built with
  ifx every block file was written empty (extent 0 in every direction) without an error. The Tecplot wall, which
  takes its sizes from the mesh, is unchanged (`atomic-output` leg `vtk`: each block file's extent against the
  Tecplot wall's zone of the same name).
- `hydra-MI2`: IGLOO's under-relaxation store cut short by a full disk (or a quota, a file-size limit) is a store that
  was not written, `[WARNING] OUTPUT/<prefix>igloo-relaxation.bin was not written (status 5100)`, and the previous one
  stays. Built with gfortran, whose writes and close of the store gave no error when the data were still in its
  buffer, the cut file was taken as the store. The coupler compares the file's size after its close with what it
  wrote (`relax-restart` legs `full-1024`, `full-half`, `full-last`, `full-kept`; `mpi-stops` leg `relax-full`).
- `hydra-MI2`: a cycle in which MOSE and ICE take their steps together stops before its next step when ICE, reading its
  own `input.ini` again during the run (`[ICE-IO] ini-diter`), is no longer time-accurate; the cycle went on, MOSE
  in physical time and ICE in pseudo-time.
- `hydra-MI2`: a re-read of `input.ini` checks the running cycle and the later ones only; a finished cycle, which a
  later edit (or ICE's own re-read of its `input.ini`) made illegal, no longer stops the run.
- `hydra-MI2`, `[MI2-Channels]`: where the gas could not give the channels IGLOO holds all they asked, a round-off
  residue of the cell's species could go to the other channels; they now take nothing there.
- `hydra-MI2`, `[MI2-Channels]`: the part of what a channel asked that the gas gave over a block, by which the books
  hand the gas what the channel moved and the births in IGLOO and ICE are sized, is the sum of what the gas gave over
  the block's iterations. It was 1 minus the sum of what the gas could not give, which kept none of the digits of a
  small part (what the books handed the gas was off by about 1e-16 of the channel's rate) and could come out below 0
  where the gas gave nothing. The coupling report gives the least and the most of that part per channel
  (`channel-part`).

## [1.0.0] - 2026-12-14

The first release: from now on, a change that requires editing an input or a build raises the major version. No
earlier version was tagged, so this section lists what 1.0.0 contains.

Hydra 1.0.0 requires MOSE 1.1, FUSS 1.2, ARES 1.3, ICE 3.0, IGLOO 2.0, GROOT 1.0 and ATLAS 1.0, with ORION 2.2,
OSLO 1.1.1 and FLINT 2.1, or any later release of the same major version (`cmake/Releases.cmake`).

### Added

- Coupled applications:
  - `hydra-MF`: MOSE (ideal gas) and FUSS (solid), conjugate heat transfer through coupled walls; OpenMP, MPI or
    both. See [Parallel Execution](docs/user/parallel.md).
  - `hydra-AF`: ARES (real fluid) and FUSS, the same coupling; OpenMP, MPI or both.
  - `hydra-MI2`: MOSE and an Eulerian (ICE) or Lagrangian (IGLOO) condensed phase, or both. The coupler hands the
    condensed solvers the gas state and gives the gas back momentum, energy and, when a material evaporates or burns,
    mass and species; the condensed mass a burning material generates goes into an ICE family. OpenMP only. See
    [Multiphase Coupling](docs/user/mi2.md).
- One `input.ini` for every solver of a run: hydra's sections `[HYDRA-Parameters]`, `[HYDRA-IO]`, `[HYDRA-Multigrid]`
  and `[MI2-Coupling]` beside the solvers' own; the `[HYDRA-*]` keys are read again during the run every `ini-diter`
  coupling steps. See
  [Input](docs/user/input.md) and the [Input Reference](docs/user/registry.md).
- Time-accurate coupling: the solvers take one time step together, cut at `time-threshold`. With the same RK2 or RK3
  in both solvers the step is taken stage by stage, so it has the scheme's order for the coupled problem (`hydra-MF`,
  `hydra-AF`, and MOSE with ICE in `hydra-MI2`).
- `hydra-AF` and `hydra-MF`: grid levels of both solvers together, `[HYDRA-Multigrid] levels` and `level<n>-iter`,
  and the coupled FAS cycle of the gas solver and FUSS, `cycle = v` or `w`, for steady runs: about 3 times fewer steps
  on the conjugate flat plate with `hydra-AF`. See [`[HYDRA-Multigrid]`](docs/user/input.md#hydra-multigrid).
- Restarts: `hydra-AF` and `hydra-MF` go on at the grid level both solvers restore; a `hydra-MI2` restart goes on as
  the run in one go, within the rules of [Restart](docs/user/mi2.md#restart).
- Coupled-wall output, `coupling-wall` and its format and interval in `[HYDRA-IO]`.
- Run log in one layout for the three applications; its header gives the commit of every repository the executable
  was built from, with its release tag when it sits on one. See [Run output](docs/user/using.md#run-output).
- `figaro`, the command-line interface: `doctor`, `deps`, `build`, `compile`, `ATLAS` (pre-processing from the case
  directory), `<target> solve`, `clean` and `kill`; `bootstrap.sh` sets up the environment. See
  [Figaro CLI](docs/user/figaro.md).
- Components by release: the first build checks the solvers, ATLAS, ORION, OSLO and FLINT out at the newest release
  in hydra's range and records them in a local `deps.lock`, which later builds follow;
  `-DFETCHCONTENT_SOURCE_DIR_<NAME>` builds a checkout of one's own. FiNeR v2.3.0 is the only submodule. See
  [Installation](docs/getting-started/installation.md#components-and-their-releases).
- Verification and validation of the coupling. See [V&V](docs/vv/index.md):
  - Conjugate flat plate with `hydra-MF` and `hydra-AF` (`test/MF/flatplate-Tw`, `test/AF/flatplate-Tw`): three
    solid conductivities against an analytical correlation, the order in time of the coupled step, the coupled FAS
    cycle.
  - `hydra-MI2` (`test/MI2`, CTest tiers `light`, `medium`, `heavy`): gas–particle exchange in closed boxes, ICE
    against IGLOO, drop evaporation, aluminium combustion, time accuracy and restarts, and the JPL nozzle against
    Chang, Hourng and Chien (1996).
- Documentation site built with Zensical and published on GitHub Pages: getting started, user guide, theory overview,
  V&V and developer guide.
- `CITATION.cff`, and `AUTHORS.md` generated from `scripts/contributors.yml` and the git history.

[Unreleased]: https://github.com/open-hydra/hydra/compare/v1.0.0...HEAD
[1.0.0]: https://github.com/open-hydra/hydra/releases/tag/v1.0.0
