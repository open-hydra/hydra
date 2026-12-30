# Running Solver Cases in Hydra

This page describes the Hydra-level runtime workflow: how to launch
solver executables from the framework and how to interpret the split
between framework and solver responsibilities.

For full command options and examples, see [Figaro CLI Reference](figaro.md).

**What Hydra controls**

Hydra-level behavior is configured in `input.ini` via `HYDRA-*` sections:

- Coupling iteration scheduling
- Runtime synchronization in coupled runs
- Coupling output cadence and format

See [Hydra Input](input.md) for the section-level reference.

**What each solver controls**

Physics models, numerics, and solver I/O remain solver-specific and are configured in solver-level sections. Use solver docs for complete parameter semantics.

## Typical execution modes

### A. Coupled Hydra executable

For coupled workflows (for example fluid-solid coupling):

```bash
figaro hydra-MF solve
```

This executes the Hydra application that coordinates multiple solvers
inside one coupling loop.

For a gas carrying drops or particles (MOSE with ICE and/or IGLOO):

```bash
figaro hydra-MI2 -p 8 solve
```

See [Multiphase Coupling](mi2.md) for its case directory, phases and coupling schedule.

### B. Single solver through Hydra CLI

You can also launch an individual solver from the same command surface:

```bash
figaro MOSE solve
```

## Case layout

A run directory typically contains:

```text
my_case/
├── input.ini
├── INPUT/
└── OUTPUT/
```

The exact content of `INPUT/` depends on the solver(s) in use. In `hydra-MI2` every phase has its own file set,
`INPUT/<name>-*`, named after its `[GPB-Phase*] name` (see [Case directory](mi2.md#case-directory)).

## Run output

The three executables print their own lines in one layout, that of the solvers' set-up: sections between rules, one
item per line, the value from column 35. A run prints, in order:

1. **The header**: the application, what it couples, the sources it was built from, and how it executes.
2. Each solver's set-up, in the solver's own words.
3. **Coupling**: the schedule (coupling steps, iterations of each solver per step, the time mode), and what each
   application adds: the coupled-wall output (`hydra-MF`, `hydra-AF`), the phases and the solvers' grids (`hydra-MI2`).
4. The iterations, with a marker line at each cycle and each output.
5. The end: the timings, and `GAME OVER`.

```text
 =========================================================================================
 hydra-MF  |  conjugate heat transfer: MOSE (gas) + FUSS (solid)
 =========================================================================================
   Built from                     hydra 4f2c1a9
                                  MOSE v0.2.1 6f5c684
                                  FUSS v1.0.0 4f5673c
                                  ...
   Execution                      OpenMP, 8 threads
 =========================================================================================
 ...
 =========================================================================================
 Coupling
 =========================================================================================
 Schedule
   Coupling steps                 100000
   Iterations per step            FUSS 1, MOSE 1
   Time                           one step shared, stage by stage (RK3)
   End time                       1.000E-04 s

 Output
   Coupled walls                  hydra-wall.tec (overwritten)
   Every                          20000 coupling steps
 =========================================================================================

 --- Output at coupling step 20000, t = 4.12000E-05 s -----------------------------------
```

`Built from` gives each repository's short commit, after its release tag when it sits on one, with `-dirty` when
tracked files were modified, or `unknown` without git. It is written again at every build.

Notes of the coupler start with the application's tag (`[MF]`, `[AF]`, `[MI2]`); warnings with `[WARNING]`,
errors with `[ERROR]`.

The coupler's whole files (`hydra-wall.tec`; in `hydra-MI2` also `coupling.tec`, `igloo-relaxation.bin` and
`population.bin`) are written under a temporary name, `hydra-wall.part.tec`, and renamed over the previous file when
complete (`[HYDRA-IO] atomic-output`, [Input](input.md#hydra-io)): a write that fails leaves the previous file, prints
`[WARNING] OUTPUT/hydra-wall.tec was not written (status N)`, and the run goes on. A run removes at its start and at
its normal end the temporary files of these files that a stopped run left.
