# Changelog

All notable changes to Hydra are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- `hydra-MF`: the coupled ablating wall, a FUSS face of type `307` coupled to a MOSE `103` face that blows the solid's
  pyrolysis gas (`[HYDRA-Ablation]`, `src/app/MF/MF_Lib_Ablation.f90`). At every coupling step, or at every stage when
  MOSE and FUSS advance stage by stage, hydra hands FUSS the wall pressure, the coefficient
  `rho_e u_e C_H = q_w / (h_r - h_ew)`, the recovery enthalpy `h_r` and `q_rad`, and hands MOSE the wall temperature
  and the gas mass flux FUSS computed; a report line per coupling step gives the mass and the energy the two sides
  exchanged. Also under MPI. It needs FUSS's branch `worktree-porous-pyrolysis` and MOSE's branch
  `feat/coupled-ablating-wall`, which no release holds yet (see
  [Installation](docs/getting-started/installation.md#components-and-their-releases)). Test cases `test/coupled-307`
  (the conjugate flat plate, stage by stage), `test/coupled-307-n2stag` (hot nitrogen on a TACOT plate, the loose
  coupling) and `test/mf-mpi` (one rank against four); `tools/hr_producer.py` writes `h_r` per face from an
  adiabatic-wall MOSE run, `tools/pyrolysis_gas_table.py` the blown gas's composition against the wall temperature.
- `hydra-AF`: built on the same FUSS branch (its boundary tables and the checked interface of its hook); a FUSS `307`
  face is refused (ARES has no blowing wall).
- Build: `src/lib/MORPH`, a submodule, is FUSS's mesh-motion library, handed to FUSS through `MORPH_PATH`;
  `-DHYDRA_EXE_SUFFIX=<suffix>` names the executable of a second build tree apart (`bin/hydra_MF-mpi`); with gfortran
  and MPI the build adds `-fallow-argument-mismatch` and keeps the MPI library's underscored names.
- `hydra-MF`: `[HYDRA-Ablation] stage-iterations` (default `30`): on the stage-by-stage path the coupled ablating
  walls' (FUSS `307`) exchange is iterated within each stage, a secant per face, until the coefficient is taken at the
  wall temperature FUSS computes with it (to `[FUSS-Ablation] seb-tol`); `0` keeps one exchange per stage. The report
  line gains the retries per face-stage (none on a coupling step that makes no exchange, which says `held 0`). Needs
  FUSS's `Shared_Step_Stage_Open`, `_Retry`, `_Update`. A value other than the default in a run without a `307` face
  is refused, as are the other keys of the coupled ablating wall. A trial wall temperature of the iteration, or FUSS's
  answer to it, that is not a finite number stops the run.
- `hydra-MF`: on the stage-by-stage path `[HYDRA-Ablation] env-dump` writes, per coupled ablating wall (FUSS `307`)
  face and step, the values handed before FUSS's step and the last handed at each of its stages, with the step's dt;
  FUSS's test program reruns the solid from that file (`test/unit/shared_step_check replay`), byte for byte on
  `test/coupled-307` (`test/coupled-307-n2stag/replay.py --stages`). A run that changes between that step and the one
  in which each solver takes its own stages while `env-dump` is set stops at the first exchange of the other kind.
- `hydra-MF`: `[HYDRA-Ablation] handover-dump` (default `none`): on the stage-by-stage path, the wall temperature and
  mass flux of every coupled ablating wall (FUSS `307`) face as FUSS's stage gave them and as MOSE's stage blows
  them, at every stage; `test/coupled-307` writes it and its check requires the two equal at every stage.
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

- `hydra-MF`, `hydra-AF`: the FUSS zones' `qw` in `hydra-wall*.tec` is the heat flux into the solid on every face (it
  was the flux along the face's growing index). The flat-plate decks drop `[FUSS-Numerics] irs`, a key FUSS does not
  register (`irs-beta > 0` switches IRS on).
- `hydra-MF`: `[HYDRA-Ablation] coefficient-relaxation` below `1` is refused in a time-accurate run (stage by stage or
  not), also when `time-accurate = true` is written into `input.ini` during a run started loose; it stays accepted
  when `[HYDRA-Parameters] time-accurate = false`, and there the first exchange prints a warning line: FUSS then
  advances in physical time, and the relaxed coefficient makes the wall history of a transient not the physical one;
  a steady state is not affected.
- `hydra-MF` and `hydra-MI2` require MOSE 1.2 or a later 1.x release (`cmake/Releases.cmake`): the gas flux a
  pyrolysing wall `504` blows and its blowing velocity, which `hydra-MI2` hands IGLOO (with MOSE 1.1 `hydra-MI2` does
  not compile). A `deps.lock` that holds an older MOSE selects again.
- `hydra-MI2` requires IGLOO 2.2 or a later 2.x release (`cmake/Releases.cmake`): IGLOO's writes during the run,
  its time-accurate step and the time of its parcels; the offer and the relaxation time inside a step, taken in the
  cell of each parcel's stage state; the injection at its inlet faces in a time-accurate run and `injected_totals`,
  which the coupling report reads. A `deps.lock` that holds an older IGLOO selects again.

### Fixed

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
