# Changelog

All notable changes to Hydra are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- `hydra-MI2`, `[MI2-Channels]`: the end of the run counts the (species, cell, iteration) in which the channels whose
  mass IGLOO already holds got less than they asked while other channels of the species asked too, and those of them
  in which the others took mass: none, as the first are served first.
- `hydra-MI2` on cut-overlap meshes (boundary codes 105/106: blocks ATLAS BCB joins by `chimera-cut` faces): the
  coupler takes from MOSE which cells are cut, merged in pairs or retired, and every sum it prints counts each point
  once (the gas content at set-up, the coupling report, the end-of-run balances); the set-up prints the counts and the
  volume. MOSE refuses more than one grid level there. Needs the cut-overlap branches of MOSE and ATLAS, not yet
  released. See [Cut-overlap meshes](docs/user/mi2.md#cut-overlap-meshes-105106).
- `hydra-MI2` on cut-overlap meshes: ICE runs with the gas. After ICE's set-up the coupler checks that ICE holds
  MOSE's cut cells (the class, the cell holding each, the volume of each pair and cut cell, to 1e-12) and stops at the
  first difference, naming the cell and the two cut files; ICE's sources and removals and the law channels with an ICE
  end are read and written at the cell holding a merged pair, with the pair's volume, and nothing at a retired cell. A
  restart whose hand-off holds other cut cells than ICE's set-up stops. ICE runs on one grid level there (its own
  refusal). Needs the cut-overlap branches of MOSE, ICE and ATLAS, not yet released.
- `hydra-MI2` on cut-overlap meshes: IGLOO runs too, at `gas-order = 1` in `[IGLOO-Numerics]` (IGLOO refuses
  gas-order 2 there, its default). The coupler checks IGLOO's cut cells against MOSE's as ICE's; IGLOO holds a pair's
  rates at the cell holding it, and the coupler reads IGLOO's sources there, hands ICE the mass IGLOO generates per unit
  volume of the pair and posts the law channels with an IGLOO end with the pair's volume. Needs the cut-overlap
  branches of MOSE, ICE, IGLOO and ATLAS, not yet released.
- `hydra-MI2`, `[MI2-Channels]`: the coupling report prints `channel-igloo <name>` for every channel IGLOO takes into
  or gives up from its parcels: the mass IGLOO's last sweep moved through it, as IGLOO returns it, beside the
  channel's books.

### Fixed

- `hydra-MI2`, `[MI2-Channels]`: where the gas could not give the channels IGLOO holds all they asked, a round-off
  residue of the cell's species could go to the other channels; they now take nothing there.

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
