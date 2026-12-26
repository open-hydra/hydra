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
| `ini-diter` | `1000` | Coupling steps between re-reads of `input.ini` at runtime (> 0; a value beyond the run's steps: none); `hydra-MI2`: IGLOO's sweep before each re-read writes its files |
| `sol-dcoupling` | `1000000000` | `hydra-MI2`: coupling steps of the run, counted over its cycles, between the outputs MOSE, IGLOO and ICE write together, in the cycles that do not share their steps ([Output files](mi2.md#output-files)); refused by `hydra-MF` and `hydra-AF` |
| `sol-diter` | `1000000000` | `hydra-MI2`: MOSE iterations between the outputs MOSE and ICE write together in the shared steps; refused by `hydra-MF` and `hydra-AF` |
| `sol-dtime` | `1e30` | `hydra-MI2`: MOSE physical time between them [s]; refused by `hydra-MF` and `hydra-AF` |

### `[HYDRA-Ablation]`

The coupled ablating wall, hydra-MF: a FUSS face of type `307` coupled to a MOSE `103` face that blows the solid's
pyrolysis gas (`src/app/MF/MF_Lib_Ablation.f90`). Unused without a `307` face.

| Parameter | Default | Meaning |
|----------|---------|---------|
| `wall-file` | `none` | `INPUT/<file>`: one row `b i j k f h_r q_rad [y_1 .. y_nsc]` per FUSS `307` face (FUSS face indices; `//` or `#` comment lines): the recovery enthalpy [J/kg, in the datum of the FUSS B' tables], the radiative flux [W/m2] and, optionally on every row, the face's edge-gas mass fractions (MOSE species, `phase.txt` order). Made by `tools/hr_producer.py` from an adiabatic-wall MOSE run (below). Required with a `307` face |
| `edge-gas` | `none` | Mass fractions of the boundary-layer edge gas, one per MOSE species in `phase.txt` order: its enthalpy at the wall temperature is `h_ew`, on every face whose `wall-file` row has no `y` columns (refused together with them). `none` = the only species of a one-species gas |
| `enthalpy-datum` | `0.0` | `h(FUSS B' tables) - h(MOSE thermo.dat)` of the edge gas [J/kg], added to MOSE's `h_ew` so that `h_r - h_ew` is taken in one datum. `0` for a gas whose `thermo.dat` comes from species databases (ATLAS GPB, NASA-7/9: the formation datum of the B' tables); `-cp*298.15` for a fixed-property table (`h = cp T` from 0 K, e.g. `test/MF/flatplate-Tw`'s air). `hr_producer.py` prints `h_edge(298.15 K) + datum` in its header: about 0 for an undissociated edge |
| `report-diter` | `1` | Every that many coupling steps, print the largest relative change over the step of `T_w` and of `rho_e u_e C_H` on the `307` faces, the mass [kg/s] and energy [W] the faces and their MOSE partners exchanged (FUSS's energy is the gas enthalpy flux its pressure solve records on the face: 0 under the type-1 gas closure, which runs none) and, last, the change of MOSE's coefficient before `coefficient-relaxation` (`max dC_raw/C`) (0 = off) |
| `energy-mismatch-max` | `none` | Setup prints, per material under a `307` face, the largest `h_g(FUSS gas table, p_w, T) - h_MOSE(T, y_pg(T)) - enthalpy-datum` over the temperatures both tables cover [J/kg], `y_pg(T)` the blown gas (`[MOSE-Coupled-Wall] pyrolysis-gas`, or `pyrolysis-gas-file`'s composition at `T`): the enthalpy the pyrolysis gas leaves the solid with against the one MOSE blows it in with. A value refuses a larger mismatch; `none` = report only |
| `env-dump` | `none` | `OUTPUT/<file>`: the values hydra hands FUSS at every FUSS step, per `307` face, as a `[FUSS-Ablation] coupled-env-file` that a standalone FUSS run replays; when MOSE and FUSS advance stage by stage, those handed before every step and at every stage of it, which FUSS's test program replays (below); `none` = not written |
| `handover-dump` | `none` | `OUTPUT/<file>`: when MOSE and FUSS advance stage by stage, at every stage of every step and per `307` face, the `T_w` and `mdot` FUSS's stage gave (rows `F n k i T_w mdot`, read right after it) and those MOSE's stage blows with (rows `G n k i T_w mdot`, read right before it), 17 significant digits; `test/coupled-307/check.py` (g) requires them equal, bit for bit. No file on the per-solver path; refused without a `307` face; `none` = not written |
| `wall-pressure-file` | `none` | `INPUT/<file>`: one row `b i j k f p_w` per FUSS `307` face (FUSS face indices; `//` or `#` comment lines): the wall pressure [Pa] hydra hands FUSS on that face at every step instead of MOSE's, fixed in time (below). Made by `tools/hr_producer.py produce --pw-file`. Read at setup. `none` = MOSE's `p_w` of the coupling step |
| `coefficient-relaxation` | `1.0` | Under-relaxation `omega`, one number `0 < omega <= 1`, of the `rho_e u_e C_H` hydra hands FUSS: from the second coupling step on, `C = C_last + omega (C_MOSE - C_last)` on every face whose `C_MOSE` is not held (below). Read at setup. `1` = MOSE's coefficient as it is. Below `1` only when the coupling is not time-accurate (`[HYDRA-Parameters] time-accurate = false`: each solver on its own steps); refused in a time-accurate run, stage by stage or not; where it is accepted, the first exchange prints one line, `[WARNING] hydra 307: [HYDRA-Ablation] coefficient-relaxation = <omega> while FUSS advances in physical time (...)`: the coefficient FUSS is handed lags MOSE's while it changes, so the wall history of the transient is not the physical one; a steady state is not affected |
| `stage-iterations` | `30` | When MOSE and FUSS advance stage by stage (`[HYDRA-Parameters] time-accurate = true`, the same `RK2` or `RK3`): at most that many re-solves per stage of the `307` faces' surface energy balances, until each face's `rho_e u_e C_H` is taken at the wall temperature FUSS computes with it, to `[FUSS-Ablation] seb-tol` (below). `0` = one exchange per stage: where the coupling is stiff it can oscillate from stage to stage, and nothing damps it (`coefficient-relaxation` is refused there). Read at setup; not one integer `>= 0` is refused |

At every coupling step hydra hands FUSS `p_w`, `rho_e u_e C_H = q_w / (h_r - h_ew(T_w))`, `h_r` and `q_rad` from the MOSE
state (`q_w`: the heat MOSE's gas puts into the wall at `T_w`; the coefficient keeps its last value where `h_r - h_ew`
vanishes or the signs disagree, and the report counts those faces as `held`), and hands MOSE the wall temperature and the
gas mass flux FUSS computed. A case whose wall sits near the recovery temperature (`h_r - h_ew -> 0`, the coefficient held
for many steps) is better run with the decoupled `306` face and a measured coefficient. It needs `[FUSS-Numerics]
time-accurate = true` (FUSS refuses pyrolysis otherwise), `[HYDRA-IO] coupling-wall = true` and
`[MOSE-Coupled-Wall] pyrolysis-gas` (the blown gas's mass fractions) or `pyrolysis-gas-file` (its composition against
the wall temperature, read by MOSE at setup; each partner blows, and hydra values everywhere, the composition at the
partner's `T_w`; hydra refuses a file that does not cover the temperatures of the solid's gas table, within MOSE's
thermo; `tools/pyrolysis_gas_table.py` writes it: the gas-phase equilibrium of the material's pyrolysis elements among
MOSE's species). Under MPI each half runs on the rank that holds its block (the partner's wall state
where the MOSE block is, the coefficient where the face's FUSS block is), and the report's sums and the `env-dump` rows
are gathered on root, in FUSS's `bc.txt` order, so neither depends on the number of ranks. FUSS runs pyrolysis and its
ablating walls on any number of ranks (a 307 face's environment is read on the rank that
holds its block).
`[HYDRA-Parameters] time-accurate = true` runs both solvers on one shared step; `false`
is the loose mode: FUSS advances `FUSS-iter` steps of its own `dt` per coupling, MOSE `MOSE-iter` pseudo-time iterations
(`[MOSE-Numerics] time-accurate = false`), and the report's `t` is FUSS's clock. With a `307` face, `hydra-wall*.tec` gains
an 8th column, `mdot` (what each FUSS face emits and what its MOSE partner blew; the MOSE zones give `qw` and `mdot`
into the gas, as MOSE's own `wall.tec` does; the FUSS zones give `qw` into the solid on every face, 103, 104 and 307 alike); a partner's `y+` and `tauX tauY tauZ` are those of the wall flux it lays
down (MOSE's blowing wall: the velocity relative to the blowing velocity, the wall gas's viscosity at `T_w`; while nothing
crosses the face, the impermeable wall at `T_w`), the stress written as MOSE writes every wall row, the traction of the
gas on the wall with the normal into the gas. Test: `test/coupled-307/run_check.sh`.

On the stage-by-stage path the exchange runs at every stage: before FUSS's stage, hydra hands FUSS the coefficient of the
gas's stage taken at the wall temperature MOSE holds (FUSS's of the stage before); with `stage-iterations = N > 0` it
then re-solves the stage's surface energy balances, per `307` face, until the coefficient is taken at the wall
temperature FUSS computes with it: a secant on `f(T) = T_FUSS(C(T)) - T` in the bracket of the first two values, the
bracket's midpoint where the secant leaves it or stalls, stopped when `|f| <= seb-tol T` (`[FUSS-Ablation] seb-tol`, the
balance's own tolerance), at most `N` retries; MOSE's stage then blows at that wall temperature. The bracket reads
the side of the root from the sign of `f`, which holds while `m = dT_FUSS/dT < 1`; where `m > 1` a face-stage can
stop at the cap away from the root (`test/coupled-307/README.md`). Each retry is one more
FUSS stage residual and one exchange each way; a face that converged keeps its values. A trial wall temperature, or
FUSS's answer to it, that is not a finite number stops the run at once. Faces that reach `N` without the
tolerance go on with their last values: a warning the first time, and the report line counts them; a cap below what a
stage needs leaves most face-stages at the cap by design (`test/coupled-307` takes up to 4 retries at `seb-tol =
1e-8`; with `stage-iterations = 1`, 269998 of its 270000 face-stages stay at the cap). With the iteration the report
line ends with `iter max <n> mean <x> capped <n> res <r> m min <m>`: the most and the mean retries per face-stage of
the coupling step, the face-stages at the cap, the largest `|f|/T` left, and the most negative slope `m = dT_FUSS/dT`
of the secant's last pair of trials in each face-stage that retried (`0`: none was negative, or no face retried); a
coupling step that makes no exchange prints none, and `held 0`. With `stage-iterations = 0` the exchange runs
once per stage, each stage taking the coefficient at the wall temperature of the stage before: a fixed-point step of slope `m`,
which does not settle where `|m| > 1`: `m < -1` (a stiff coupling: a gas side that conducts much more than the solid,
its cell at the wall near the wall temperature) or `m > 1`, and nothing would damp it, since `coefficient-relaxation`
is refused in every time-accurate run; keep the iteration on there. That regime is derived, not measured: on the two
decks of `test/coupled-307` the most negative `m` is -5.6e-4 (type 2) and -0.12 (type 1), and its type-2 deck passes
the same gates with one exchange per stage.

`wall-pressure-file` and `coefficient-relaxation` are remedies for the loose mode on a case where that
exchange does not settle (`test/coupled-307-n2stag`). FUSS's Darcy solve opens the face at `p_w`, so the plate breathes
with MOSE's `p_w`, and MOSE answers with `p_w`; and MOSE's coefficient answers a change of `T_w` a coupling
step late. With `wall-pressure-file`, hydra hands each `307` face that file's `p_w`, constant in time: the
adiabatic reference's (`hr_producer.py produce --pw-file`, below); `q_w` and the coefficient stay MOSE's. With
`coefficient-relaxation = omega < 1`, hydra hands `C = C_last + omega (C_MOSE - C_last)`, `C_last` the coefficient of
the last coupling step, on every face whose `C_MOSE` passes the test above (a held face keeps `C_last`), from the second
coupling step on. The first coupling step hands `C_MOSE` as it is, and so does a restart's first: `C_last` is in no
restart file. Every FUSS step of a coupling step gets the same `C`. The report line ends with `max dC_raw/C`, the
largest `|C_MOSE - C_last| / C_last` over the faces (a held face counts 0): the `max d(rhoeUeCH)/rhoeUeCH` beside it is
`omega` times that jump, and equal to it at `omega = 1`. Both keys are read at setup: the run-time re-read of
`input.ini` (`ini-diter`) does not change them. Refused at setup: the file missing, a row of another length than six
values, a row naming no face of FUSS's `bc.txt` or a face that is not `307`, a `307` face with two rows or none, a `p_w`
not finite or not > 0; a `coefficient-relaxation` that is not one number in `(0, 1]` (hydra reads its text, so an
unreadable value is refused: a real key keeps its default); either key set without a `307` face. A
`coefficient-relaxation` below `1` is accepted only when the coupling is not time-accurate (`[HYDRA-Parameters]
time-accurate = false`, MOSE steady between the exchanges, as in `test/coupled-307-n2stag`, or on its own physical
step): it steadies the exchange there; in a time-accurate run, stage by stage or not, it would only lag the coefficient:
the setup refuses it, and so does the first exchange after a reading of `input.ini` during the run (`[HYDRA-IO]
ini-diter`) that finds `time-accurate = true` in a run started loose with it. Where it is accepted FUSS advances in
physical time on its own step (a `307` face needs `[FUSS-Pyrolysis]`, which FUSS refuses without `[FUSS-Numerics]
time-accurate = true`), and the relaxed coefficient lags MOSE's while it changes: by `(1 - omega)/omega` coupling steps
on a coefficient that changes at a constant rate (3 at `omega = 0.25`; derived, not measured). The wall history of a
transient is then not the physical one; a steady state, where MOSE's coefficient no longer changes, is not affected. The
first exchange of such a run says so in one line, `[WARNING] hydra 307: [HYDRA-Ablation] coefficient-relaxation =
<omega> while FUSS advances in physical time`, followed by `(MOSE steady between the exchanges)` or `(MOSE in physical
time on its own step)` ([MOSE-Numerics] time-accurate) and that statement; once per run, as the factor and the solvers'
own `time-accurate` keys are read at their setups.

`h_r` per face comes from an adiabatic-wall run of the same gas deck, MOSE's discrete adiabatic wall temperature `T_aw` of
each partner (`tools/hr_producer.py`):

```bash
python3 tools/hr_producer.py prepare CASE ADIABATIC     # a steady MOSE-only deck: the partners as 301 walls, q = 0
(cd ADIABATIC && mkdir -p OUTPUT && <standalone MOSE of the commit hydra pins>)   # to convergence; judge it by its log
python3 tools/hr_producer.py produce CASE ADIABATIC [--qrad W | --qrad-file F] [--composition adiabatic|ini] [--pw-file OUT]
```

`produce` writes `INPUT/<wall-file>` with `h_r = h_MOSE(T_aw, y) + enthalpy-datum`, the tables, composition and datum of
`h_ew`, so `h_r - h_ew` is exactly 0 at `T_w = T_aw`. `--composition adiabatic` (the default) writes each partner's boundary
cell composition as the face's `y` columns; `ini` takes `edge-gas`. The tool pairs the faces by their connectivity records
and refuses a deck with conjugate (`103`) faces beside the `307` ones; `produce` refuses a run on other inputs than
`prepare` wrote (md5) and a `T_aw` outside the thermo table or different from the boundary cell's temperature.
`--pw-file OUT` also writes a `wall-pressure-file`: each partner's `pw` in the adiabatic run's `wall.tec` (`[MOSE-IO]
wall-variables` with `mech`), in the wall-file's face order. It is one snapshot, the run's last output, of a wall pressure
that may still oscillate about its mean (`test/coupled-307-n2stag`: a decaying +-95 Pa, about 1e-3 of `p_w`): a constant
reference, which the file's header names as such. Without `--pw-file`, `produce` writes what it wrote before.
Test: `test/coupled-307/hr_producer_check.py`, `regen_hr.sh`.

`env-dump` records what FUSS was given, so that the solid side of a coupled run can be rerun alone. Per
`307` face, in FUSS's `bc.txt` order, a line `// face b i j k f` (the face's `bc.txt` indices) opens its block of rows
`t p_w rhoeUeCH h_r q_rad`: first a row at FUSS's start time (0, or the `SOLUTIONTIME` a restart starts from) holding
zeros, since FUSS's setup runs before hydra hands anything (the face keeps `p-wall`); then one row per FUSS step
(`FUSS%solve`; `FUSS-iter` of them per coupling step in the loose mode), with FUSS's clock after the step and the values
handed before it, which FUSS takes once per step after advancing its clock. The values have 17 significant digits:
read back, each is the same double. The rows are kept in memory and the file is rewritten whole at every coupling output
(`coupling-diter`, `coupling-dtime`) and at the end of the run; a run that stops on an error loses the rows since the
last output. The file name is read at setup. The replay is FUSS standalone on the run's solid deck (its `[FUSS-*]`
sections, the `<phase>-` input files without the prefix) with the file in its `INPUT/` as `[FUSS-Ablation]
coupled-env-file`, `[FUSS-Numerics] time-accurate = true` and `[FUSS-Parameters] iter-threshold` = the number of steps
(the file's second line). It takes FUSS's own step, as the loose mode does (`[HYDRA-Parameters] time-accurate =
false`), so its steps land on the rows: built with hydra's compile flags, FUSS reproduces the run's solid byte for byte.
A time-accurate run in which each solver takes its own stages (e.g. FUSS `RK2` under MOSE `RK3`) imposed hydra's
shared step on FUSS, which a standalone FUSS does not take: that dump records the values but replays nothing (its
third line says so). Refused without a `307` face and without `[FUSS-Numerics] time-accurate = true`. Under MPI root
gathers the rows and writes the file.

When MOSE and FUSS advance stage by stage the file has another form, since FUSS takes new values at every stage. After
four `//` lines (the third is `// stages S steps M`), the block of each face holds, for every step `n = 1 .. M`, the
rows `n k dt p_w rhoeUeCH h_r q_rad` with `k = 0 .. S`: `k = 0` the values handed before FUSS's step begins (its begin
takes all four), `k = 1 .. S` the last values handed for each stage (of a stage the iteration evaluated again, the
last), `dt` the step both codes took; 17 significant digits. FUSS's test program replays it on the solid deck alone
(`test/unit/shared_step_check replay <file>`: it checks the rows, then drives FUSS's stage-by-stage step with them);
`test/coupled-307-n2stag/replay.py --stages` makes that deck and compares every FUSS output with the coupled run's,
byte for byte (`test/coupled-307/README.md`, "The per-stage replay"). A file holds one form: a run that changes
between the two steps while running (`input.ini` read again) stops at the first exchange of the other kind
(`test/coupled-307/switch_mid_run.sh`).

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

