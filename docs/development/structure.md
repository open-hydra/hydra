# Code Structure

This page documents the Hydra repository layout and the framework-level
architecture used to compose multiple solver libraries into a single
executable.

## Repository Layout

```text
hydra/
├── CMakeLists.txt                # Top-level CMake configuration
├── bootstrap.sh                  # Shell/bootstrap setup
├── scripts/                      # figaro CLI and task modules
│   ├── figaro.sh
│   └── modules/
│       ├── building/
│       ├── compile/
│       ├── simulations/
│       └── git.sh
├── src/
│   ├── app/                      # Framework executables
│   │   ├── common/
│   │   │   ├── base/             # Framework globals/utilities
│   │   │   └── config/           # HYDRA-* input registry and parsing
│   │   ├── MF/                   # Coupled MOSE+FUSS executable logic
│   │   ├── AF/                   # Coupled ARES+FUSS executable logic
│   │   └── MI2/                  # Coupled MOSE+ICE+IGLOO executable logic
│   └── lib/                      # Solvers, checked out at their releases (git-ignored)
│       ├── MOSE/
│       ├── FUSS/
│       ├── GROOT/
│       ├── ARES/
│       ├── ICE/
│       └── IGLOO/
├── lib/                          # Shared dependencies (ORION, FLINT, OSLO, FiNeR)
├── test/                         # Framework-level validation assets
│   ├── MF/flatplate-Tw/          # hydra-MF conjugate flat plate
│   ├── AF/flatplate-Tw/          # hydra-AF conjugate flat plate
│   └── MI2/                      # hydra-MI2: cases/ (run.sh), validation/
├── docs/                         # Framework documentation (Zensical, mkdocs.yml)
├── mkdocs.yml                    # Documentation site configuration
└── requirements-docs.txt         # Zensical version the site is built with
```

## Framework vs Solver Responsibilities

| Layer | Responsibility |
|-------|----------------|
| Hydra framework (`src/app`) | Runtime orchestration, coupling schedule, shared input handling, coupled I/O |
| solver libraries (`src/lib/*`) | Physics models, numerics, and solver-local input/output |
| shared dependencies (`lib/*`) | Common services (INI parsing, I/O backends, thermochemistry, ODE) |

A practical rule: put solver-specific math/physics in solver repos, and put cross-solver coordination in Hydra.

## Executable Model

The framework executable is selected by `EXE_NAME` in CMake: `MF`, `AF` or
`MI2`, producing `bin/hydra_MF`, `bin/hydra_AF` or `bin/hydra_MI2`.

```mermaid
flowchart LR
    A[hydra input.ini] --> B[hydra common config\nHYDRA-Parameters\nHYDRA-IO\nHYDRA-Multigrid]
    B --> C[hydra_MF main loop]
    C --> D[MOSE setup/solve/postprocess]
    C --> E[FUSS setup/solve/postprocess]
    D <--> F[Coupling exchange]
    E <--> F
    C --> G[hydra coupling outputs]
```

## Runtime Pipeline (`hydra_MF`)

At a high level, `src/app/MF/hydra_MF.f90` does the following:

1. Initialize parallel runtime (MPI/OpenMP through solver modules).
2. Read framework configuration (`HYDRA-*` sections).
3. Initialize solver objects and call both solver setup phases.
4. Build cross-solver coupling schedule for each active level.
5. Run the coupling loop:
   - choose per-solver iteration counts
   - optional synchronized time-accurate step control
   - alternate/sequence solver solves
   - exchange coupled boundary data
   - trigger intermediate/final postprocess
6. Finalize schedules and MPI state.

## Runtime Pipeline (`hydra_MI2`)

`src/app/MI2/hydra_MI2.f90` couples a gas with dispersed condensed phases
(see [Multiphase Coupling](../user/mi2.md)):

1. Print the header: the build stamp (`common/Build_Stamp.cmake` writes it at every build) and the execution
   (`common/base/Mod_Print.f90`, the print layout of every hydra executable).
2. Read the `HYDRA-*` sections and MI2's own keys (`MI2_Read_Ini.f90`,
   `MI2_Register_Params.f90`).
3. Find the phase files of `INPUT/`, check their names and give the gas to
   MOSE (`MI2_Mod_Import.f90`).
4. Set up MOSE, then ICE and IGLOO when enabled: each says which phase it
   runs. Read each condensed phase's `coupling.txt` and set the
   enthalpy-datum offsets (`MI2_Chemistry.f90`); set up the families that
   generated mass is born in. Then print the Coupling section: the schedule,
   the phases, the solvers' grids.
5. Run the cycles: per coupling step a MOSE block (the condensed sources
   applied at every Runge-Kutta stage through MOSE's external routine), an
   IGLOO solve, an ICE block.
6. Final postprocess of each solver and the end-of-run balances.

`hydra_MI2.f90` holds only that schedule. The rest of `src/app/MI2/`:

| File | Holds |
|---|---|
| `MI2_Read_Ini.f90` | the input, and what MI2 refuses in the solvers' own sections once their setup has read them |
| `MI2_Coupling.f90` | the exchange: each solver's coupling setup, the gas state to IGLOO and ICE, their sources into MOSE's residual (one cell kernel per source, shared with the books), and the channels of what lands between solver steps: ICE's removals, its mean source over a time-accurate block, the mass IGLOO's materials generate, born in ICE; when MOSE starts on its coarse grids, the finest grid filled from the level MOSE steps and the condensed sources restricted to that level |
| `MI2_Channels.f90` | the channel: a store per route of what a sender made over its clock, handed to the receiver as a rate or as amounts; it knows no solver |
| `MI2_Shared_Step.f90` | MOSE and ICE together in physical time: what such a cycle needs, their clocks and the step they share |
| `MI2_Restart.f90` | the restart rules and ICE's hand-off file |
| `MI2_Report.f90` | the setup notices, the `[MI2-report]` lines, the run's mass and energy books and the end-of-run balances |
| `MI2_MPI.f90` | MPI: its start and end, the stop of every rank and of one rank, the sums over the blocks in block order (passed from the owner of a block to the owner of the next), the gathers to rank 0, the checks that every rank read one file |

With `USE_MPI`, `hydra_MI2` runs MOSE and ICE on MOSE's partition of the blocks; the coupler works on the cells of a
block on the rank that owns it. IGLOO is refused on more than one rank at set-up.

## Configuration Subsystem

Framework input registration lives in `src/app/common/config`.
Registered sections are:

- `HYDRA-Parameters`
- `HYDRA-IO`
- `HYDRA-Multigrid`

These sections coexist with solver sections in the same `input.ini`
file. Hydra consumes only `HYDRA-*` keys; solver libraries consume
their own sections. `hydra_MI2` adds its keys to `HYDRA-Parameters`
(`src/app/MI2/MI2_Register_Params.f90`) and reads `[MI2-Coupling]`.

## Build and Task Orchestration

The user-facing entrypoint is `figaro` (defined by bootstrap shell
integration), implemented in `scripts/figaro.sh`.

Major task groups:

| Command family | Module |
|----------------|--------|
| `figaro build ...` | `scripts/modules/building/` |
| `figaro compile ...` | `scripts/modules/compile/` |
| `figaro <solver> ... solve` | `scripts/modules/simulations/solve.sh` |
| `figaro deps ...` | `scripts/modules/deps.sh` |
| `figaro doctor` | `scripts/doctor.sh` |

## Dependency Wiring

For `EXE_NAME=MF`, top-level CMake brings in:

- shared deps: ORION, FiNeR, FLINT
- solver libs: FUSS and MOSE
- framework executable sources from `src/app/common/*` and `src/app/MF`

For `EXE_NAME=MI2`:

- shared deps: ORION (linked explicitly, since ICE links it privately), FiNeR
- solver libs: MOSE, ICE and IGLOO
- framework executable sources from `src/app/common/*` (without the shared timers) and `src/app/MI2`

This keeps Hydra focused on composition while solver internals remain
in their dedicated repositories.
