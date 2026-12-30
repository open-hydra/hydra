# Input File

Hydra is configured through a single **INI-format** file named `input.ini`, located in the run directory.

In coupled runs (for example `hydra-MF`), this file contains both:

- **Hydra-level sections** (`HYDRA-*`) controlling coupling orchestration
- **Solver-level sections** (such as `MOSE-*`, `ARES-*`, `FUSS-*`, `ICE-*` and `IGLOO-*`) consumed by each solver

Hydra-level parameters define how the solvers are coordinated, while
solver-level parameters define each solver's own physics and numerics.

## File Structure

```ini
[SECTION-NAME]
parameter = value
```

Example:

```ini
[HYDRA-Parameters]
N-coupling = 5000
FUSS-iter = 1
MOSE-iter = 2
time-accurate = false

[MOSE-Numerics]
cfl = 0.9
time-scheme = RK3

[FUSS-Numerics]
vnn = 0.8
space-reconstruction = second-order
```

!!! warning "Default values"
    If a parameter is not specified, the **default value** is used silently.

!!! warning "Parameter names are case-sensitive"
    Use the exact parameter names expected by Hydra and each solver.

---

## Hydra-Level Sections

Hydra-level input as well as solver-level input may be generated automatically inside each solver repository.

Hydra-level sections are reported in the [Hydra Input Reference](registry.md) and include:

### `[HYDRA-Parameters]`

Core coupling-loop controls.

| Parameter | Default | Meaning |
|----------|---------|---------|
| `N-coupling` | `1000000000` | Number of coupling iterations (array supported) |
| `FUSS-iter` | `1` | Number of FUSS iterations per coupling step (array supported) |
| `MOSE-iter` | `1` | Number of MOSE iterations per coupling step (array supported) |
| `ARES-iter` | `1` | Number of ARES iterations per coupling step (array supported, `hydra-AF`) |
| `time-accurate` | `false` | Enables synchronized time-accurate mode |
| `time-threshold` | `1e30` | Maximum simulation time |
| `iter-threshold` | `1000000000` | Maximum total iteration threshold |

`hydra-MI2` reads four more keys in this section; there a list holds one value per cycle, and the number of cycles
is the number of values of `MOSE-iter` (see [Multiphase Coupling](mi2.md#coupling-schedule)):

| Parameter | Default | Meaning |
|----------|---------|---------|
| `ICE-iter` | `0` | Number of ICE iterations per coupling step (array, one value per cycle; absent: ICE is not run, `hydra-MI2`) |
| `IGLOO-coupling` | `none` | IGLOO's coupling per cycle: `none`, `sources` or `euler` (one word per cycle; absent: IGLOO is not run, `hydra-MI2`) |
| `relaxation` | `false` | Under-relax IGLOO's source on the gas (`hydra-MI2`) |
| `relaxation-coeff` | `0.5` | Under-relaxation coefficient: one value, or one per cycle (`hydra-MI2`) |

In `hydra-MI2`, `time-accurate` only labels the end-of-run balances: MOSE and ICE take their time mode from
`[MOSE-Numerics]` and `[ICE-Numerics]`.

In `hydra-MF`, `time-accurate = true` makes MOSE and FUSS take one time step together, the smaller of the two
solvers' steps; the step that reaches `time-threshold` is cut there. With the **same RK2 or RK3** as `time-scheme` in
`[MOSE-Numerics]` and `[FUSS-Numerics]`, they take it **stage by stage**: before each stage the coupled walls are set
from the stage's state of both, so the step has the scheme's order for the coupled problem (halving the step divides
the error by 4 or 8). With `euler`, or different schemes, FUSS takes its whole step and then MOSE, and the coupling is
first order. Stage by stage needs one grid level, no multigrid cycle, no multirate stepping and no Strang splitting
of MOSE's chemistry: a run with one of them stops with a message.

In `hydra-AF` it is the same with ARES in place of MOSE: one common time step, cut at `time-threshold`, and with the
same RK2 or RK3 in `[ARES-Numerics]` and `[FUSS-Numerics]` the step is taken stage by stage. Stage by stage needs one
grid level and no multigrid cycle. ARES refuses, in any time-accurate coupling, IRS (`irs-beta > 0`), the FAS cycle
and the low-Mach preconditioning (`integration-variables = prec`): each changes the transient.

### `[HYDRA-IO]`

Coupling-output and runtime reload settings.

| Parameter | Default | Meaning |
|----------|---------|---------|
| `coupling-format` | `tecplot ascii` | Coupling-output file format |
| `coupling-diter` | `1000000000` | Coupling output frequency by iteration |
| `coupling-dtime` | `1e30` | Coupling output frequency by physical time |
| `coupling-overwrite` | `true` | Overwrite or append coupling wall output |
| `coupling-wall` | `false` | Enables coupled wall exchange/output |
| `atomic-output` | `true` | How each whole output file replaces the previous one: `true` written under a temporary name `<name>.part.<ext>`, synced to the disk and renamed over it (the file is always the previous complete one or the new one, also after a kill or a full disk); `nosync` the same without the sync; `false` written in place (no room for a second copy). The coupler's own files (`hydra-wall`, `hydra-MI2`'s `coupling.tec`, `igloo-relaxation.bin`, `population.bin`) and the default of each solver whose own `[<solver>-IO] atomic-output` is absent (MOSE and FUSS in `hydra-MF`, ARES and FUSS in `hydra-AF`, MOSE, ICE and IGLOO in `hydra-MI2`); another value stops the run. A file that cannot be written is a warning and the run goes on |
| `ini-diter` | `1000` | Coupling steps between re-reads of `input.ini` at runtime (> 0; a value beyond the run's steps: none); `hydra-MI2`: IGLOO's sweep before each re-read writes its files |
| `sol-dcoupling` | `1000000000` | `hydra-MI2`: coupling steps of the run, counted over its cycles, between the outputs MOSE, IGLOO and ICE write together, in the cycles that do not share their steps ([Output files](mi2.md#output-files)); refused by `hydra-MF` and `hydra-AF` |
| `sol-diter` | `1000000000` | `hydra-MI2`: MOSE iterations between the outputs MOSE and ICE write together in the shared steps; refused by `hydra-MF` and `hydra-AF` |
| `sol-dtime` | `1e30` | `hydra-MI2`: MOSE physical time between them [s]; refused by `hydra-MF` and `hydra-AF` |

### `[HYDRA-Multigrid]`

The grid levels of the coupled solvers, and in `hydra-AF` and `hydra-MF` the FAS cycle of the two solvers together.

| Parameter | Default | Meaning |
|----------|---------|---------|
| `levels` | `1` | Number of grid levels, the same for both solvers |
| `level1-iter`, `level2-iter`, ... | `0` | Coupling steps on each level; the run starts on the coarsest and moves one way, to level 1 |
| `cycle` | `none` | `hydra-AF`, `hydra-MF`: FAS cycle of the gas solver (ARES or MOSE) and FUSS together on the levels below the running one: `none` (grid sequencing only), `v`, `w` |
| `pre-iter` | `2` | Cycle: coupled smoothing steps on a coarse level before its coarse-grid visit |
| `post-iter` | `0` | Cycle: coupled smoothing steps on a coarse level after the coarse-grid correction |
| `coarse-iter` | `1` | Cycle: coupled smoothing steps on the coarsest level |
| `cycle-start` | `0` | Cycle: step of the running level from which the cycle acts (0: from the first) |
| `prolongated-diter` | `0` | Read by each solver: least steps of a coarse level between two prolongated outputs |

With `levels` above 1 the solvers take their levels from this section: `[ARES-Multigrid]`, `[FUSS-Multigrid]` and
`[MOSE-Multigrid]` give no levels and no cycle of their own (their `cycle` keys are not read).

**The coupled cycle (`hydra-AF`, `hydra-MF`).** With `cycle = v` or `w`, every coupling step on the running level is followed by
one FAS cycle of the two solvers together on the levels below it. On every level of the cycle the coupled walls are
set from both solvers' state of that level before each smoothing step, before the residuals that are restricted, and
from the restricted states before the forcing terms are built: the coarse problem is the coupled problem of that
level, and a converged fine solution makes every coarse correction zero, so the steady solution is that of the
running level. A coupled smoothing step is the one of the running level: walls, FUSS's step, the gas solver's step
(ARES in `hydra-AF`, MOSE in `hydra-MF`). A W cycle visits each coarse level twice, the coarsest once per visit of the
level above it. The transfers and the forcing terms are the solvers' own FAS parts. Four keys of the gas solver's
cycle stay in its own section, `[ARES-Multigrid]` or `[MOSE-Multigrid]`: `damp-restriction`, `damp-prolongation`,
`cycle-turbulence` and `cycle-turbulence-start` (counted from `cycle-start` above); see the
[ARES User Guide](https://open-hydra.github.io/ARES/user-guide/advanced/multigrid/) and the
[MOSE User Guide](https://open-hydra.github.io/MOSE/user-guide/advanced/multigrid/).

The cycle needs:

- a steady run (`time-accurate = false`), and `levels` of at least 2;
- FUSS with `integration-variables = cons` (FUSS's FAS acts on the conservative variables);
- in `hydra-MF`, MOSE without chemistry (`chemistry = frozen`), as MOSE's own cycle;
- the coarse boundary files of every level for both solvers (`[ATLAS-Parameters] MG-levels` = `levels`).

Set-up stops otherwise. `hydra-MI2` stops on `cycle` other than `none`. Every key of the section is
read again during the run (`ini-diter`): the cycle can be switched off and on again, but not on in a run started with
`cycle = none`, whose arrays were not allocated (the run stops). Each coupling step counts one step on the running
level, cycle included; the residual histories, the outputs and `level<m>-iter` count those steps. A step costs more
with the cycle (about 2.8 times on the 2-D wang2021 element, W on 3 levels, `hydra-AF`), and fewer steps reach the
same steady state: about 3 times fewer on the conjugate flat plate with `hydra-AF`
([V&V](../vv/conjugate-flat-plate.md#coupled-fas-cycle)).

Without this section (`levels = 1`) each solver reads its own `[*-Multigrid]`, and a solver's own cycle sees the
coupled walls on the running level only: on its coarse levels they are frozen as adiabatic walls. ARES's cycle runs
so (MOSE's too), but it does not reach the slow mode of a conjugate case (the heat the solid stores): on the 2-D wang2021 element it
took as many steps as one level to the same state. FUSS's does not work so: a solid whose faces are all adiabatic or
symmetric on the coarse levels has nothing there that fixes its temperature level (on that element it diverged at the
first step). Use the coupled cycle.

A restart of `hydra-AF` goes on at the grid level that ARES and FUSS take from their restart solutions (the level
of the run that wrote them: level 1 when it ended there), with that level's whole `level<m>-iter`, counted from the
restart as each solver counts it; the coarser levels are not run again. The two solvers must start on the same level:
set-up stops otherwise.

`hydra-MI2` runs on one level: `levels` above 1 stops it.

### `[MI2-Coupling]`

`hydra-MI2` only.

| Parameter | Default | Meaning |
|----------|---------|---------|
| `report` | `false` | Print the `[MI2-report]` lines (what the coupler hands the gas) at every coupling step |
| `datum-correction` | `true` | Apply the enthalpy-datum offsets of the converting materials; `false` is for diagnosis only |

---

## Solver-Level Sections

`input.ini` must also include sections required by each solver you run.

- For MOSE options and accepted values, see [MOSE User Guide](https://open-hydra.github.io/MOSE/user/)
- For ARES options and accepted values, see [ARES User Guide](https://open-hydra.github.io/ARES/user/)
- For FUSS options and accepted values, see [FUSS User Guide](https://open-hydra.github.io/FUSS/user/)
- For GROOT options and accepted values, see [GROOT User Guide](https://open-hydra.github.io/GROOT/user/)
- For ICE options and accepted values, see [ICE User Guide](https://open-hydra.github.io/ICE/user/)
- For IGLOO options and accepted values, see [IGLOO User Guide](https://open-hydra.github.io/IGLOO/user/)

In other words, Hydra orchestration keys and solver keys coexist in the same INI file.

The two fluid solvers take the flow model with the same keys, so a fluid block moves from `hydra-MF` (MOSE) to `hydra-AF` (ARES) by renaming the sections:

```ini
[MOSE-Physics]              ; [ARES-Physics] in hydra-AF
equations  = navier-stokes  ; euler, navier-stokes
turbulence = SST            ; none (default) = laminar

[MOSE-Turbulence]           ; [ARES-Turbulence] in hydra-AF
Prt = 0.9
```

