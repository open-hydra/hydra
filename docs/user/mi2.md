# Multiphase Coupling (`hydra-MI2`)

`hydra-MI2` couples a gas with one or two dispersed condensed phases (drops or particles) in one executable:

| Solver | Solves | Phase it takes | Documentation |
|--------|--------|----------------|---------------|
| **MOSE** | the gas (Euler/Navier-Stokes, ideal-gas mixture) | the `ideal-gas` phase | [MOSE User Guide](https://open-hydra.github.io/MOSE/user/) |
| **ICE** | an Eulerian condensed phase (moment closures per family) | the condensed phase named by `[ICE-Parameters] phase` | [ICE User Guide](https://open-hydra.github.io/ICE/user/) |
| **IGLOO** | a Lagrangian condensed phase (parcels tracked through the gas) | the condensed phase named by `[IGLOO-Parameters] phase` | [IGLOO User Guide](https://open-hydra.github.io/IGLOO/user/) |

Either condensed solver can be switched off: a case runs MOSE + ICE, MOSE + IGLOO, or all three. The coupler hands
each condensed solver the gas state, takes back what the condensed phases do to the gas (momentum, energy and, when a
material evaporates or burns, mass and species), and moves the condensed mass a burning
material generates (its oxide, for instance) into an ICE family. Each
solver keeps its own models, numerics and `[<solver>-*]` sections; this page documents what `hydra-MI2` itself reads,
checks and prints.

---

## Build

```bash
figaro build hydra-MI2 --compilers=intel --use-openmp
figaro compile hydra-MI2          # incremental rebuild of an existing build/MI2
```

The executable is written to `bin/hydra_MI2`. The build checks MOSE and the two condensed-phase solvers, ICE and
IGLOO, out at their releases (`src/lib/<NAME>`, see
[Installation](../getting-started/installation.md#components-and-their-releases)). ICE is a private repository,
cloned over SSH: the build needs access to it.

### MPI ranks

`figaro build hydra-MI2 --compilers=intel --use-openmp --use-mpi` builds an executable that runs MOSE, ICE and IGLOO on
MPI ranks, each rank with its OpenMP threads: in the case directory, after `filelist.txt` (see [Run](#run)), `mpirun -n
<r> <path>/hydra_MI2`. The three take MOSE's partition of the blocks, a block whole on one rank: ranks beyond the number
of blocks have no work. Each rank's IGLOO integrates the parcels in the cells of its blocks and hands a parcel on to the
rank of the block it enters; the coupler hands each rank's IGLOO the gas of that rank's blocks only, and at gas order 2
a ghost value whose source block another rank owns is computed by that rank and sent. IGLOO's files are written under
the names of a run on one rank. The coupler's sums over the blocks run in block order, so a run of MOSE and ICE does not
depend on the number of ranks; IGLOO adds the sums of its ranks in rank order, so with one thread per rank a run on a
given number of ranks repeats bit for bit (IGLOO's threads add a cell's deposits in no fixed order). A coupled run on
ranks is not bit-identical to one rank in general: when parcels share cells, the deposits of several parcels in one cell
are summed in another order on ranks, also where all the parcels of each cell belong to one rank, and from some step on
the clock moves by an ulp; at gas order 2 on curved faces between ranks, one parcel per cell started on the centre lines
of the cells differed at round-off too in one population (every row at +40 m/s: 5.5e-13 of the gas velocity's scale,
measured on `test/MI2/cases/mpi-igloo`) and not in another (that deck's, its rows alternating and their numbers varied
by row and block), and that deck, one parcel per cell off those lines, is bit-identical (measured, not proven). IGLOO's
totals in the coupling report (`[MI2-Coupling] report`) are summed on each rank, then over the ranks, and can differ
from one rank's at round-off. Rank 0 writes the log of the run; the other ranks write their output, their errors
included, to `MI2-rank<r>.log` in the case directory, as rank 0's log says at start.

IGLOO's own set-up stops on more than one rank at a 103 connection between two ranks' blocks, and at a chimera face
(102) whose donor block another rank holds (`chimera across ranks is not supported`), not at one whose donor block the
same rank holds. Any other partition of the blocks is allowed, at both gas orders: MOSE's partition balances the cells,
and a block-to-rank map (`[MOSE-IO] decomposition-map`, a file of `INPUT/`; MOSE's guide) sets another, one that keeps a
chimera face's blocks on one rank, or one that balances IGLOO's parcels, which each rank integrates in its own blocks.
IGLOO follows its boundary file and MOSE its own, on any number of ranks: where IGLOO's file connects a face that the
gas file makes a wall, the run on ranks acts as on one rank (`test/MI2/cases/mpi-igloo`, measured at gas orders 2 and
1). Every rank reads `input.ini`, `filelist.txt`, the phase files and the coupling files at set-up, and the ranks stop
when they did not all read the same file, naming it; when `input.ini` is read again during the run, rank 0 reads it and
every rank takes its text. At an ICE restart the ranks read ICE's hand-off back together, or all go without it.

#### A steady IGLOO on ranks

A steady sweep integrates each parcel from its injection to its end. On ranks a rank stops a parcel where it enters a
block of another rank and hands it over at the end of the sweep: the parcel goes on from there in the next sweep, one
face between ranks per sweep. K, the most hand-overs of one parcel, is the lag of a ranked sweep: on a gas that does not
change, the particle files and the sources a sweep gives are one rank's from the (K + 1)-th sweep on (the files bit for
bit, the sources and the Eulerian field to the round-off of their sums). A parcel of an inlet starts on the rank of its
inlet cell's block; a stream of `[IGLOO-BC]` (`x`, `y`, `z` lists) starts on rank 0, so it counts one hand-over more
when it starts in another rank's block. On a nozzle cut along its axis into r blocks, one per rank, K is r - 1. IGLOO
prints the hand-overs at the end of each sweep, on rank 0:

```text
 [IGLOO] block mode: parcels handed over <h> (stages <a>, events <b>, sweeps <c>), the most of one parcel <m>
```

`<h>` counts every hand-over since the set-up, `<c>` those of the sweeps' ends. `<m>`, printed once a sweep has handed a
parcel over, is the largest hand-over count of one parcel since the set-up, over the whole run (each parcel's count
travels with it, the time-0 hand-over included; a burnout residue or a breakup child starts from its parent's): it is K
once every path has run. Read as the line stands after the sweep judged (m = 0 while there is no line), at least m + 1
sweeps since the gas, the births, the offers or the switch of IGLOO's Eulerian field last changed is a safe test that
the sweep is one rank's: it can come late, never early; a material that absorbs from an offer or loses mass to a removal
is the exception, its sweeps meet one rank's at the converged state of that iteration only: IGLOO shares an offer or a
removal among a cell's parcels by the mass the material held there in the previous sweep, which reaches a block as many
sweeps late as its parcels' hand-overs, and the shares then take sweeps of their own to settle. The largest `segment
<s>` of the zone titles of the last sweep's trajectory file (a parcel's piece after its s-th face between ranks) is C,
the most faces between ranks one path crosses; a hand-over at time 0 opens no segment, so K is C, plus one when a stream
of `[IGLOO-BC]` starts in another rank's block.

While the gas changes from sweep to sweep the ranked sweeps lag: the part of a path beyond its j-th face between ranks
starts from a state computed j sweeps before, on the gas of then. A ranked steady run is therefore not one rank's run
step by step: a run that converges reaches one rank's converged state, and IGLOO's sources, its Eulerian field and its
particle files equal one rank's once the gas has held for K + 1 sweeps (after a change of the gas, C + 1 sweeps are
enough: C, the most faces between ranks one path crosses, is K without a stream's hand-over at time 0, whose parcel goes
on from its injection state). A solver that integrates IGLOO's sources or its generated mass over the lagging sweeps
keeps the difference from one rank where nothing carries it out of the domain: on a closed periodic box in pseudo-time
ICE's field stayed off by a constant, the births the first sweep missed (measured on `test/MI2/cases/mpi-levels`, K = 1:
half of one step's generated mass, two of its four streams starting in the other rank's block). Where ICE's field is
wanted equal to one rank's, let ICE step only on sweeps that are one rank's: keep `ICE-iter` at 0 until IGLOO has swept
K + 1 times on a gas that is held (`MOSE-iter` = 0 in those steps), since a step hands ICE the mass of the sweep before
it; while the gas moves between IGLOO's sweeps every sweep lags, and the mass handed to ICE is not one rank's. hydra
switches IGLOO's Eulerian field on at the start of the last cycle that runs IGLOO (the moments enter the step control of
IGLOO's integration): that cycle's first sweeps lag the same way. On ranks give the last cycle that runs IGLOO at least
K + 1 coupling steps; a short closing cycle (`N-coupling = ... 1` with IGLOO) writes the fields of a lagging sweep. A
law channel with an IGLOO end makes the sweeps a fixed-point iteration even on a frozen gas (the books of one sweep set
IGLOO's rates in the next): on ranks the parcels handed over run that iteration behind by their hand-overs, and the runs
meet as the books converge. The lag can change whether a strongly coupled run converges at all: the part of a path
beyond a face between ranks feeds the gas back K sweeps late, so a coupling that settles on one rank may oscillate or
grow on ranks; under-relaxation (`[HYDRA-Parameters] relaxation`) is the remedy (by reasoning, not measured).

The under-relaxation store goes with MOSE's field as on one rank: each rank keeps its blocks' cells, rank 0 gathers
them and writes the file, and a restart reads it back on any number of ranks. IGLOO's refusals on ranks hold for a
steady IGLOO too; its sweep also stops on more than 1023 groups in one material and on a parcel that crosses more than
1023 faces between ranks.

---

## Run

```bash
cd my_case
figaro hydra-MI2 -p 8 solve
```

`figaro` lists `INPUT/*phase.txt` into `filelist.txt`, copies `bin/hydra_MI2` to the case's `bin/hydra-MI2` when the
master is newer, and runs it in the case directory (see [Running Cases](using.md)). To run the executable directly,
write `filelist.txt` first (`ls INPUT/*phase.txt > filelist.txt`): without it the run stops at once with
`[ERROR] MI2: no filelist.txt in the case folder` and exit status 1.

### Case directory

A case is prepared with ATLAS from the `[GRIB-*]`, `[GPB-*]`, `[BCB-*]` and `[ICB-*]` sections of its `input.ini`.
Each phase has its own file set, named after the phase (`<name>-`):

```text
my_case/
├── input.ini                 # [HYDRA-*], [MI2-Coupling], [MOSE-*], [ICE-*], [IGLOO-*] and the ATLAS sections
├── MESH/
└── INPUT/
    ├── gas-phase.txt         # the ideal-gas phase: MOSE
    ├── gas-thermo.dat  gas-transport.dat  gas-bc.txt  gas-ic.tec  ...
    ├── partE-phase.txt       # a condensed phase solved by ICE
    ├── partE-bc.txt  partE-ic.tec  partE-properties.dat
    ├── partE-coupling.txt    # what its mass becomes when it evaporates or burns, read by hydra-MI2
    ├── partL-phase.txt       # a condensed phase solved by IGLOO
    ├── partL-bc.txt  partL-ic.tec  partL-properties.dat
    └── partL-coupling.txt
```

The names (`gas`, `partE`, `partL`) are those of the `[GPB-Phase*] name` keys. The run writes `OUTPUT/`, each
solver's files carrying its phase prefix.

---

## Phases

Each solver runs one phase:

- **MOSE** takes the gas, the one `ideal-gas` phase among the `INPUT/*phase.txt` files that `filelist.txt` lists.
- **ICE and IGLOO** choose theirs, each with the key `phase` of its own section:

    ```ini
    [ICE-Parameters]
    phase = partE     ; the [GPB-Phase*] name of the phase ICE solves

    [IGLOO-Parameters]
    phase = partL     ; the [GPB-Phase*] name of the phase IGLOO solves
    ```

`hydra-MI2` does not read the sections of the solvers. After its setup, each solver says which phase it runs. The run
stops when ICE and IGLOO run the same one: the gas would receive its mass twice.

Line 1 of a condensed phase is `condensed-dispersed`, `liquid-dispersed` or `solid-dispersed`. A bulk solid stops the
run: `hydra-MI2` has no solid solver (use `hydra-MF`).

A solver runs only when its `-iter` key is present (see [Coupling schedule](#coupling-schedule)).

### Files

| Read by | Files of `INPUT/` |
|--------|--------------------------------------|
| MOSE | the files of the gas phase |
| ICE | [its files](https://open-hydra.github.io/ICE/user/case-directory/), with the prefix of its phase |
| IGLOO | [its files](https://open-hydra.github.io/IGLOO/user/case-directory/), with the prefix of its phase |
| `hydra-MI2` | `coupling.txt` of the phases of ICE and IGLOO ([Evaporation and combustion](#evaporation-and-combustion)) |

The models (evaporation, combustion, solidification, ...) are chosen in `[ICE-Physics]` and `[IGLOO-Physics]`. Their
constants come from the material lines of `phase.txt`, which ATLAS writes, or from the sections of `input.ini`, which
win.

### Boundary types of the condensed phases

ATLAS writes the boundary file of every phase from the face types of `[BCB-Block*]`. Two types give the gas the same
record and the condensed phases different ones:

| Face type in `[BCB-*]` | gas | condensed phases | ICE | IGLOO |
|------------------------|-----|------------------|-----|-------|
| `symmetry` | 300 | 300 | mirrors the drops (2.0.2 and earlier: as 301, see the note below) | reflects the parcels |
| `wall` without `q` or `T` | 300 | 301 | the drops moving out leave the domain, the others are mirrored | the parcels hitting it leave the domain |

A face the drops cross out of the domain, such as the contour of a nozzle with an inviscid gas, is a `wall`; a plane of
symmetry is a `symmetry`. ATLAS gives the same record to every condensed phase of a face (the per-phase
`<phase>-type` is read on an axisymmetric face only): a `wall` also takes IGLOO's parcels out where a `symmetry`
reflects them.

!!! note "Cases written for ICE 2.0.2 and earlier"
    ICE 2.0.2 and earlier lets the drops moving out leave through a 300 face too (face 3 excepted), as through 301. A face
    tagged `symmetry` that the drops reach and leave through (a nozzle contour, an outer or far-field face) must become
    a `wall` to keep that behaviour once ICE mirrors the drops at 300: otherwise they gather in the row of cells along
    it. With ICE 2.0.2 and earlier the change gives the same run byte for byte when no IGLOO phase reaches the face: the
    gas's records do not change, and ICE treats 300 and 301 alike.

### Naming rules

A phase file is `INPUT/<name>-phase.txt`, or `INPUT/phase.txt` for an unnamed phase. No name may contain `-` (the
prefix is split at the first dash), and the name of the gas must fit MOSE's prefix buffer. When a case has more than one
phase file, every phase must be named, names must be distinct and no name may be a substring of another (ATLAS
associates phases by substring).

### The phase table

After the setup, the run prints which solver runs each phase. One that no solver runs is `UNUSED`:

```text
 HYDRA-MI2 phases
 -  INPUT/gas-phase.txt  (ideal-gas)  --> MOSE
 -  INPUT/partE-phase.txt  (condensed-dispersed)  --> ICE
 -  INPUT/partL-phase.txt  (condensed-dispersed)  --> IGLOO
```

---

## Coupling schedule

`hydra-MI2` reads the common `[HYDRA-Parameters]` and `[HYDRA-IO]` keys (see [Hydra Input](input.md)) and four keys of
its own in `[HYDRA-Parameters]`. Lists hold one value per **cycle**; the number of cycles is the number of values of
`MOSE-iter`.

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `N-coupling` | `1000000000` | Coupling steps of each cycle (one value per cycle) |
| `MOSE-iter` | `1` | MOSE iterations per coupling step (one value per cycle; `0` = MOSE not advanced) |
| `ICE-iter` | `0` | ICE iterations per coupling step (one value per cycle). **Absent: ICE is not run.** `0` in a cycle: ICE is not advanced |
| `IGLOO-coupling` | `none` | IGLOO's coupling per cycle: `none` (not advanced), `sources` (source coupling) or `euler` (Eulerian coupling). **Absent: IGLOO is not run.** |
| `relaxation` | `false` | Under-relax IGLOO's source on the gas |
| `relaxation-coeff` | `0.5` | Under-relaxation coefficient: one value, or one per cycle |
| `time-accurate` | `false` | Labels the end-of-run balances only (see [Steady and time-accurate runs](#steady-and-time-accurate-runs)) |
| `time-threshold` | `1e30` | The end of a run that advances MOSE and ICE together [in physical time](#mose-and-ice-in-physical-time) [s] |

`ICE-iter` and `IGLOO-coupling` must hold as many values as `MOSE-iter`; with `relaxation = true`, `relaxation-coeff` holds
one value or one per cycle. The keys must be in `[HYDRA-Parameters]`, whose name is case-sensitive.

### One coupling step

Each coupling step runs, in this order:

1. **MOSE**: `MOSE-iter` iterations, with the sources the condensed solvers produced last applied to the gas at every
   Runge-Kutta stage.
2. **IGLOO** (when `IGLOO-coupling` ≠ `none`): the gas state is handed to IGLOO, which tracks its parcels through the whole
   field once and produces new sources.
3. **ICE** (when `ICE-iter` ≠ 0): the gas state is handed to ICE, which makes `ICE-iter` iterations and produces new
   sources.

A cycle ends after `N-coupling` coupling steps. A solver's own stopping condition (`res-threshold`, ...) ends only
the current block of its iterations, never the cycle
([MOSE and ICE in physical time](#mose-and-ice-in-physical-time) differ).

The run ends as a run of each solver alone ends. The last iteration the schedule gives a solver (the last of its
cycle's last coupling step, no later cycle advancing it) is its last: MI2 sets the solver's own iteration limit there.
After the last cycle each solver writes its end-of-run output once: the residual and probe rows of its last iteration,
the solution due there (with its output number), then its final solution, `OUTPUT/<prefix>field.tec`, whatever
`sol-diter`. Each solver's output number is then the number of outputs it wrote, and a run whose iterations are no
multiple of `sol-diter` can be restarted from its end. A solver that restarted and makes no iteration writes no
end-of-run output: its files are those it restarted from. A re-read of `input.ini` that takes a solver's later
iterations away after its last one ran (as an ordinary iteration) leaves that iteration's row written twice, and its
solution counted twice when one was due there: the end-of-run output repeats it (not detected).

### Frozen sources

A solver that has produced sources keeps them in force when a later cycle does not advance it (`ICE-iter = 0` or
`IGLOO-coupling = none`): the gas goes on receiving them. The run says so at the first coupling step of such a cycle, then
each time the cumulative MOSE iteration count crosses a multiple of `[MOSE-IO] shell-diter`:

```text
 [MI2] IGLOO source FROZEN this cycle (IGLOO-coupling = none): the gas keeps the sources produced in cycle 1, coupling step 3  [cycle 2, step 1, MOSE iter 150]
```

After an ICE [restart](#restart), ICE's sources not yet renewed are those read at the restart, and the notice says so.

### Under-relaxation

With `relaxation = true` and a coefficient \(r\) strictly between 0 and 1, IGLOO's source \(S\) on the gas is blended
with the one applied at the previous Runge-Kutta stage, \(S \leftarrow c\,S + (1-c)\,S_{\text{prev}}\). Over the
first \(1-r\) of a MOSE block of \(N\) iterations, at iteration \(i\),

$$
c = x\left(\frac{1}{1-r} - e^{-2x/r}\right),\qquad x = \frac{i}{N},
$$

clipped to \([0, 1]\); \(c = r\) when \(N = 1\), and \(c = 1\) otherwise. ICE's sources are never relaxed.

\(S_{\text{prev}}\) is a store the coupler keeps, cell by cell: the source the gas last received in a blended
stage. It is empty at the start of a new run, so the first source ramps up from zero, and it is left as it is by the
stages that do not blend (the second part of a block, a cycle with a coefficient outside \((0, 1)\)): the next
blended block starts from it. A new source therefore replaces the previous one over the first iterations of a block
(for \(N = 10000\), \(r = 0.5\) and two stages per iteration, 1 % of the previous source is left after about 210
iterations). The store goes with every field MOSE writes, and a [restart](#restart) reads it back.

### Steady and time-accurate runs

`hydra-MI2` has no time mode of its own: MOSE and ICE each take theirs from `time-accurate` in `[MOSE-Numerics]` and
`[ICE-Numerics]`. `[HYDRA-Parameters] time-accurate` only labels the end-of-run balances (with it off they are
pseudo-time integrals, not physical amounts).

- A cycle that advances MOSE and ICE together needs the same `time-accurate` in both. When both are time-accurate,
  they [share their time step](#mose-and-ice-in-physical-time).
- MOSE and IGLOO can run together with MOSE time-accurate. IGLOO's own solve has no time step: each sweep tracks the
  parcels through the gas as it is then. A time-accurate IGLOO (`[IGLOO-Numerics] time-accurate = true`) keeps its
  parcels in physical time and [shares MOSE's time steps](#mose-and-a-time-accurate-igloo).
- When MOSE or ICE steps in pseudo-time, what the coupler moves between ICE and the gas or IGLOO (ICE's burn-out
  removals, the mass IGLOO's materials generate) is handed as **rates**, so that a converged steady field does not depend on the local time
  steps. When both are time-accurate it is handed as **amounts**.
- A time-accurate ICE block of several steps hands the gas the mean of its steps' sources, each weighted by its time
  step.

A steady three-solver schedule (`test/JPL-3solver-20micron`):

```ini
[HYDRA-Parameters]
N-coupling    = 50
MOSE-iter     = 500
IGLOO-coupling = euler
ICE-iter      = 250
relaxation    = false
time-accurate = false
```

### MOSE and ICE in physical time

To run MOSE and ICE together in physical time, make both time-accurate and give each one iteration per coupling step:

```ini
[HYDRA-Parameters]
N-coupling     = 100000   ; the number of time steps, at most
MOSE-iter      = 1
ICE-iter       = 1
relaxation     = false
time-accurate  = true     ; labels the end-of-run balances
time-threshold = 5.0e-4   ; the end of the run [s]

[MOSE-Numerics]
time-accurate = true

[ICE-Numerics]
time-accurate = true
```

Both stay time-accurate through the cycle: ICE reads its own `input.ini` again during the run (`[ICE-IO]
ini-diter`), and a cycle in which only one of the two is then time-accurate stops before its next step, as at set-up.

Each coupling step is **one time step that both solvers take**:

1. ICE receives the gas at the start of the step.
2. The step is the smallest that MOSE and ICE allow.
3. ICE makes its step.
4. MOSE makes the same step, with what ICE's step gave it.

So over each step the gas receives exactly what the drops lost, and nothing is left over at the end of the run. The
one exception is a reaction that runs out of a gas species ([consumed species](#condensed-solvers-to-the-gas)).

**Accuracy.** With `time-scheme = euler` the coupling is first order in time: halving the step halves its error.

With the **same RK2 or RK3** in `[MOSE-Numerics]` and `[ICE-Numerics]`, the two take the step **stage by stage**, and
the coupled step has the scheme's order: halving the step divides the error by 4 (RK2) or 8 (RK3). At each stage:

1. ICE receives the gas of the stage.
2. ICE takes its stage, with the exchange of that stage.
3. MOSE takes its stage, with the same exchange.

Both solvers combine their stages with the same weights, so the gas still receives exactly what the drops lose. Drops
that burn out leave at the end of ICE's last stage, and the gas receives them in its own last stage.

Different schemes in the two solvers (say RK3 in MOSE and euler in ICE) are allowed: each takes its own stages within
the step, and the coupling is first order. The log says so once.

Stage by stage needs MOSE without Strang splitting of its chemistry, without multirate stepping and with no multigrid
cycle, and no `[MI2-Channels]`. A run with one of them stops with a message.

Set a smaller step with `dt-max` in `[ICE-Numerics]`, or with a smaller `cfl`.

**The time step.** It is limited by:

| Limit | Keys |
|---|---|
| MOSE's | `cfl`, `vnn` and `cfl-rise-threshold` in `[MOSE-Numerics]` |
| ICE's | `cfl`, `dt-max`, `tau-factor` and `cfl-rise-threshold` in `[ICE-Numerics]` |
| The gas and the drops relaxing to each other | `tau-factor` in `[ICE-Numerics]` |

The last one matters with a heavy load of drops. The more drops there are, the faster they change the gas. A longer
step makes the exchange oscillate and then grow, sometimes without stopping the run. For Stokes drag, the step is at
most

$$
\Delta t \le f\,\frac{\tau}{1 + \rho_p/\rho_g},
$$

with \(f\) the `tau-factor` (1 by default), \(\tau\) the relaxation time of the drops, and \(\rho_p/\rho_g\) the mass of
the drops over that of the gas. The heat exchange has its own limit
([ICE](https://open-hydra.github.io/ICE/development/coupling/#one-time-step-for-every-solver)). With
`tau-factor = 0` there are no relaxation limits: use it only for light loads of slow drops.

Small drops relax fast and can make the step very small for both solvers.

**The end of the run.** It ends at `[HYDRA-Parameters] time-threshold`, where the last step is cut to land on that
time, or after the schedule's steps. `iter-threshold` or `time-threshold` of either solver also ends the run, for
both. The run says so.

**Start and restart.** MOSE and ICE must start at the same time. ICE takes the time of MOSE when it has made no step
yet: drops can start in a gas that already runs, after a cycle of MOSE alone or from a MOSE restart. A restart with
`newrun = false` in both goes on as the run in one go.

**Not supported:** a steady IGLOO iterating in the same cycle (a time-accurate one
[shares the step too](#mose-ice-and-a-time-accurate-igloo); with `IGLOO-coupling = none` there IGLOO's last sources stay
in force, as any [frozen source](#frozen-sources)), more than one iteration per step, and `[MI2-Channels]` with an ICE
end.

### MOSE and a time-accurate IGLOO

A time-accurate IGLOO (`[IGLOO-Numerics] time-accurate = true`) keeps its parcels from one step to the next and starts
from the population file of `[IGLOO-Parameters] population`. In each cycle where it iterates it shares MOSE's time
steps (`test/MI2/cases/igloo-exchange`):

```ini
[HYDRA-Parameters]
N-coupling     = 200      ; the number of time steps, at most
MOSE-iter      = 1
IGLOO-coupling = sources
relaxation     = false
time-accurate  = true     ; labels the end-of-run balances

[MOSE-Numerics]
time-accurate = true
time-scheme   = RK3

[IGLOO-Parameters]
population = INPUT/part-population.txt

[IGLOO-Numerics]
time-accurate = true
```

Each coupling step is **one time step that both take, stage by stage at MOSE's stages** (one with `euler`, two with
RK2, three with RK3: IGLOO has no time scheme of its own):

1. IGLOO receives the gas at the start of the step.
2. The step is the smaller of MOSE's and the one IGLOO offers for MOSE's stages (its bound on the fastest relaxation
   of a cell, `step-tolerance` in `[IGLOO-Numerics]`). The last step of the run, cut to land on `time-threshold`, is
   never longer than IGLOO's offer.
3. At each stage IGLOO receives the gas of the stage's state and takes its stage; MOSE then takes its own with IGLOO's
   rates of that stage. After the last stage IGLOO's parcels meet the boundaries.

The two weigh each stage's rates alike, so over each step the gas receives what the parcels lose, away from the
boundaries: the parcels that leave the domain in a step take their mass, momentum and energy out of the two, and a wall
that reflects a parcel takes twice its normal momentum; the report lines print neither. The coupled step has the order
of MOSE's scheme ([measured](../vv/mi2-time.md#mose-and-a-time-accurate-igloo)) while the parcels stay in their cells
(`gas-order = 1`) or in their dual cells, between cell centres (`gas-order = 2`): a parcel's source moves by a jump
where it crosses their edges, and parcels that do take the order down. The schedule says
`MOSE and IGLOO share each time step, stage by stage (<n> stages)`.

IGLOO's phase enters at its inlet faces (particle boundaries 401 to 403, 411 and 413) when `[IGLOO-BC]
parcels-per-cell` is above 0: each inlet face cell collects in every step the mass its inlet brings in (the rate of a
steady IGLOO's inlet, on the gas mass flow handed at the step's start) and releases it as one parcel at the start of a
step, at the cadence of IGLOO's rule ([IGLOO User Guide](https://open-hydra.github.io/IGLOO/user/)); the parcel takes
its stages in that step. A boundary file of IGLOO's phase with an inlet face needs the key (0: no injection); with
the key above 0 the set-up stops on a boundary file of IGLOO's phase that holds a particle code without an inlet
payload (404 to 410, 412, 414 to 420, 501, 502), or an inlet record that injects (a loading above 0) with a single
size (no spread) and a radius, field 6, not positive (its size law gives no positive diameter), and otherwise prints
` IGLOO: time-accurate injection: <n> sites, <p> points, parcels-per-cell = <N>`. Each group numbers its releases from a
base, its last ID when its sites start (0 in a run without a population file; a restart from IGLOO's own population
file keeps the base the file records): the k-th release (k from 0) of site s of its S sites takes the ID base + s + S k,
on any number of ranks. Parcel IDs are 64-bit integers: the run stops before an ID would
pass 9223372036854775807, or before a site's count of releases, a 32-bit integer of the population file, would pass
2147483647. IGLOO writes a row per released parcel to
`OUTPUT/<IGLOO prefix>injection-<material>.dat` (`.bin`) with `[IGLOO-IO] out-injection` (on by default), one file
for the run as its exit records, and the coupling report's `igloo-injected` line gives the mass released since the
run's start and the mass the inlet faces hold (`test/MI2/cases/igloo-injection`).

A cycle in which a time-accurate IGLOO iterates needs MOSE time-accurate (one clock), `IGLOO-coupling = sources`,
`MOSE-iter = 1`, `relaxation = false`, MOSE without Strang splitting of its chemistry, without multirate stepping and
with no multigrid cycle (MOSE refuses the last two itself under hydra), no `[MI2-Channels]` channel with an IGLOO end
(a time-accurate IGLOO takes no imported rate); with ICE iterating in it too, those of
[MOSE, ICE and a time-accurate IGLOO](#mose-ice-and-a-time-accurate-igloo). A run without one of them stops at set-up
with a message; one with `[MI2-Channels]` channels that have no IGLOO end stops at the first step such a cycle takes
(a channel hands the gas its amounts between the solvers' steps). IGLOO's parcels start at MOSE's time at the first
step IGLOO shares, whatever cycles came before it, and their time then advances only with the steps IGLOO shares: ICE
may share MOSE's steps in cycles before IGLOO's first shared cycle, or after it once IGLOO is frozen
(`IGLOO-coupling = none`) to the end of the run, and a cycle in which IGLOO shares steps again after steps it sat out
stops the run at its first step (a time-accurate IGLOO resuming after a gap is not available). A steady IGLOO beside a
time-accurate MOSE runs as before.

Once its parcels have a time, a time-accurate IGLOO writes its outputs at each common output of `[HYDRA-IO]`
([Output files](#output-files)) and at the end of the run: the source of its last stage
(`OUTPUT/<IGLOO prefix>source<tag>.tec`), its parcels in flight (`snapshot-<material><tag>.dat`, `.bin` with
`[IGLOO-IO] particle-format = binary`) and, with `[IGLOO-Erosion]`, the wall file of the impacts since its previous
output (`wall<tag>.tec`, rates averaged over the time its parcels advanced since then: in a cycle it sits out, up to
the end of its last shared step). The tag is that of MOSE's fields: none with `[MOSE-IO] sol-overwrite = true` (each
write replaces the last); with `false`, `-<n>` beside MOSE's `<gas>field<n>.tec` of the same step (written at MOSE's
own interval or at the common output), and none at the end of the run. A common output that finds MOSE's field of
that state already written at an earlier step (a cycle without MOSE iterations) takes `-step<n>`, the coupling step of
the run. Its exit records are one file for the whole run, `outloc-<material>.dat` (`.bin`), untagged: a restart that
reads the population back appends to it, so the records a stopped run wrote after the field the restart reads are
in it twice. In a cycle it sits out IGLOO writes at the common outputs too, until MOSE's last iteration of the
schedule: its parcels where they stopped, at the time of its last shared step; the first such output closes its wall
window, the later ones write it again (IGLOO says ` [IGLOO] wall window without a step: wall<tag> repeats the last
window`). A common output at MOSE's last iteration of the schedule or after it writes no IGLOO file: the end of the
run writes them. Its population goes with every write of MOSE's field a restart reads ([restart](#restart)), after
its outputs of the same step; a restart whose cycles all leave IGLOO frozen does not read it back, and writes no IGLOO
file.

### MOSE, ICE and a time-accurate IGLOO

ICE and a time-accurate IGLOO can share MOSE's steps in the same cycle (`test/MI2/cases/three-exchange`): give the
cycle `MOSE-iter = 1`, `ICE-iter = 1` and `IGLOO-coupling = sources`, make MOSE, ICE and IGLOO time-accurate, and use
the same `time-scheme` in `[MOSE-Numerics]` and `[ICE-Numerics]`:

```ini
[HYDRA-Parameters]
N-coupling     = 200
MOSE-iter      = 1
ICE-iter       = 1
IGLOO-coupling = sources
relaxation     = false
time-accurate  = true

[MOSE-Numerics]
time-accurate = true
time-scheme   = RK3

[ICE-Numerics]
time-accurate = true
time-scheme   = RK3

[IGLOO-Numerics]
time-accurate = true
```

Each coupling step is **one time step that the three take, stage by stage at MOSE's stages** (one with `euler`, also
for ICE):

1. ICE and IGLOO receive the gas at the start of the step.
2. The step is the smallest of MOSE's, ICE's, IGLOO's, and the step that bounds the two loads together: with
   \(\Delta t_{ICE}\) ICE's relaxation step (`tau-factor`) and \(\Delta t_{IGLOO}\) IGLOO's offer,
   $$
   \frac{1}{\Delta t} = \frac{1}{\Delta t_{ICE}} + \frac{1}{\Delta t_{IGLOO}}.
   $$
   Each solver's offer sees only its own drops; where both carry a load, the gas relaxes to both at once, and this
   step keeps that relaxation within the limit each solver's offer keeps alone, each limit applying to its share of the
   load. In a model of one cell with a linear drag and a gas of constant properties, the limit of ICE alone is
   `tau-factor` up to 2 with euler and RK2, 2.5 with RK3: limits of that model, not measured ones (the drag laws, the
   heat exchange and IGLOO's gas order 2 lie outside it). The step is shorter than either offer, down to half the
   smaller one when the two are alike.
3. At each stage ICE and IGLOO receive the same gas, of the stage's state, and take their stages; MOSE then takes its
   own with both exchanges of that stage, weighed alike.

After the step the three clocks are checked to agree. Drops that burn out in ICE leave after ICE's last stage, as with
ICE alone; IGLOO's parcels meet the boundaries after the last stage. The books add what each solver handed the gas
(`ice-to-gas`, `igloo-to-gas` report lines), and the gas receives what the drops and the parcels lose. The schedule says
`MOSE, ICE and IGLOO share each time step, stage by stage (<n> stages)`.

Such a cycle needs what each pair needs ([MOSE and ICE](#mose-and-ice-in-physical-time),
[MOSE and a time-accurate IGLOO](#mose-and-a-time-accurate-igloo)), the same time-scheme in MOSE and ICE, and
`tau-factor` above 0 in `[ICE-Numerics]`. ICE reads its own `input.ini` again during the run (`[ICE-IO] ini-diter`):
these and ICE's `time-accurate` are checked before each step, as at set-up and when `input.ini` is read again. A steady
IGLOO iterating in a cycle MOSE and ICE share is not available.
ICE and IGLOO exchange nothing with each other in such a cycle: a `[MI2-Channels]` channel between them is not
supported there.

### MOSE's grid levels

`[MOSE-Multigrid] levels` above 1 needs ATLAS's coarse boundary files (`[ATLAS-Parameters] MG-levels`) and
`level1-iter`, MOSE's iteration limit of the finest grid when `levels` is above 1 (the value `iter-threshold` would
have): without it the run stops after MOSE's set-up. IGLOO and ICE always see the finest grid. On MPI ranks each rank
restricts the sources of its own blocks (IGLOO's rates on every rank, its sweep leaving its deposits summed on every
rank) and rank 0 prints the restriction's totals: on `test/MI2/cases/mpi-levels` the run on 2 ranks is one rank's byte
for byte (with a steady IGLOO, once its hand-overs have run out).

- Start on the coarse grids (`level<m>-iter` > 0 for an m > 1; steady runs): MOSE steps its coarsest level first and
  works down to the finest, as it does alone (a level until its `level<m>-iter`, or until its density residual has
  fallen by `res-threshold`). `MOSE-iter` counts the iterations of every level. Before each hand-off, report and the
  end-of-run output the coupler fills the finest grid from the level MOSE steps: MOSE's prolongation level by level,
  then the finest grid's derived variables, local time step, ghost cells, fluxes and boundary records (the inflow mass
  flow IGLOO takes), with no time step and without the condensed phases' sources. On the level MOSE steps the coupler
  adds the finest grid's sources summed over each coarse cell's sub-cells: IGLOO's rates summed; ICE's per-volume
  rates times the sub-cells' volumes (on a curved mesh a coarse cell's own volume is not its sub-cells'); IGLOO's
  Eulerian field (`IGLOO-coupling = euler`) as density and number per volume, velocity and temperature per mass, evaluated with
  the coarse gas; the generated mass of an IGLOO material withheld from the gas with the rates of each sub-cell, summed (they
  are not linear in IGLOO's columns). The level's totals are the finest grid's (for a material whose cp varies with
  T, those of density x temperature, not of its enthalpy). A run that ends on a coarse level writes its final field,
  on the finest grid's cells (filled), as `<prefix>field-level<m>.tec`, the name MOSE gives that level's output (its
  diagnostic holds the filled grid's residual without the condensed sources); MOSE's restart reads
  `<prefix>field.tec`. Refused at set-up: a time-accurate run (MOSE does not carry the physical time from one level to
  the next), `relaxation = true` (it blends two steps' sources cell by cell of the stepped level), and a restart
  (`[MOSE-Parameters] newrun = false`: set `newrun = true`, or `level<m>-iter = 0` for every m > 1 to restart on the
  finest grid). `relaxation = true` read again during the run stops it the same way.
- Multigrid cycle (`cycle = v` or `w`, every `level<m>-iter` = 0 for m > 1; MOSE has it for steady runs without
  chemistry): MOSE steps its finest grid from the first iteration. A coarse level of the cycle takes IGLOO's and ICE's
  sources summed over its sub-cells in the residual MOSE restricts to it, and the converged gas is the one of a run
  without the cycle. With a coarse start, the cycle's levels below the one MOSE steps get nothing more either.

### Other refusals

- Multigrid: `[HYDRA-Multigrid] levels` above 1 stops the run (IGLOO has no grid levels), and so does `cycle` other
  than `none` (the coupled cycle is `hydra-AF`'s and `hydra-MF`'s).
- `[MOSE-Multigrid]`: a start on the coarse grids in a time-accurate run, with `relaxation = true` or with
  `newrun = false`, and `levels` above 1 without `level1-iter`, also when MOSE reads `input.ini` again during the run
  ([MOSE's grid levels](#moses-grid-levels)).
- `[ICE-Multigrid] levels` above 1 stops the run: the coupler hands the gas to ICE's finest grid and takes ICE's source
  from it, while ICE steps a coarse level on that level's own grid (and needs ATLAS's `<name>-bc<level>.txt` for it).
- `IGLOO-coupling = euler` in any cycle while an IGLOO material evaporates or burns: the Eulerian coupling hands the
  gas momentum and energy only. Use `sources` in every cycle that runs IGLOO.

### Reading `input.ini` again

Every `[HYDRA-IO] ini-diter` coupling steps (default 1000) the values of the `[HYDRA-*]` keys are read again, so a
long run can be steered without a restart; the number of values of a list is not. A key the file leaves out keeps
its value, so does a key whose value does not parse, and a file that cannot be read changes nothing: all three
without a message. The re-read checks the allowed
values of each scalar key again (a range, or a list of words). `[MI2-Coupling]` is read once, at start. The re-read checks the running cycle and
the later ones as at set-up; a finished cycle is not checked again.

### Restart

`newrun = false` in `[MOSE-Parameters]` and `[ICE-Parameters]` starts each solver from the files a run left in
`OUTPUT/`: MOSE from `gas-field.tec`, ICE from `<prefix>field.tec`, each with its iteration and output counters (with
the default `sol-overwrite = true` these are the solver's last output, also of a run that was killed). The
schedule of the restarted run is what remains of the run: a run of four coupling steps, and a run of two restarted for
two more, end with the same files, the output numbers and the residual histories included. ICE sets the components a mesh holds at zero (`w` on a 2-D mesh) to zero at every
set-up, so the round-off a run leaves there is not carried over.

What ICE's last coupling step hands the gas is not in its field file: it is the source of the stages of ICE's last step
(averaged over its last block when ICE is time-accurate), not a function of the state ICE writes; nor is what ICE's next
step starts from in a coupled run, the relaxation times that bound its steps and the birth rate of a generated mass. MI2
writes them to `OUTPUT/<prefix>coupling.tec` (Tecplot ASCII, 17 digits; per family the source, the heat, the generated mass's
birth, the removals' store, the relaxation time and, where they exist, the birth rate of a generated mass and the removals'
rate; ICE's iteration as `CYCLE`, MOSE's as `MI2_MOSE_ITERATION`) at the end of every coupling step after which both
solvers' fields on disk are of their current iteration, and at the end of the run. Each write goes to
`<prefix>coupling.part.tec`, then is renamed ([HYDRA-IO] `atomic-output`, [Output files](#how-the-files-are-written)):
a run killed during the write keeps the hand-off it had. An ICE restart reads it back before the first MOSE block:

```text
 [MI2] ICE restarts with what its last coupling step handed the gas, from OUTPUT/part-coupling.tec (ICE iteration 100, MOSE iteration 200)
```

A run stopped after such a coupling step (killed, out of wall time, an `error stop`) is so continued exactly: the
restart equals the run in one go, the residual histories included (each solver drops the rows the stopped run wrote
past the iteration it restarts from). Hand-offs are written only at step ends where both solvers write their fields:
make each solver's `sol-diter` divide its `X-iter`, or a stopped run may leave none. A new ICE run (`newrun = true`)
removes the hand-off an earlier run left, once every set-up check has passed.

**IGLOO's under-relaxation store.** With `relaxation = true`, the source the gas last received
([under-relaxation](#under-relaxation)) is not in MOSE's field file either. MI2 writes it to
`OUTPUT/<gas prefix>igloo-relaxation.bin` (unformatted, exact; MOSE's iteration, the cells of each block, the
variables that are not zero everywhere) each time MOSE writes the field a restart reads, and at the end of the run;
each write goes to `igloo-relaxation.part.bin`, then is renamed. A MOSE restart with IGLOO reads it back when it was written at the
iteration of the restored field:

```text
 [MI2] IGLOO's under-relaxation goes on from the source the gas had at MOSE iteration 132000, read from OUTPUT/gas-igloo-relaxation.bin
```

The first relaxed block of the restart then blends the source of IGLOO's new sweep with the one the restored gas had,
as the run in one go does at each sweep. Without the store (missing: an older binary, or a run without
`relaxation = true`; not whole; of another mesh; written at another iteration than the field: a run killed between
the two writes, a field restored from a copy) that block takes the new source whole:

```text
 [WARNING] MI2: IGLOO's under-relaxation store OUTPUT/gas-igloo-relaxation.bin is not used: it is missing. The first relaxed MOSE block takes the source of IGLOO's sweep whole, not ramped from zero: the restored gas had IGLOO's source
```

Either way the restored gas keeps IGLOO's source. Ramped from an empty store, as before this file existed, the gas
ran the first iterations of its first block almost without it: on a converged two-phase field the density
residual rose by four orders of magnitude at every restart
([measured](../vv/mi2-time.md#restarts)). A restart from a gas field that never had IGLOO's source (a gas-only
run) takes it whole too: to ramp it up from zero, start a new run from the field (`newrun = true`, the field as the
initial condition). A new MOSE run removes the store an earlier run left.

The store is not carried from one coefficient to the next: a cycle whose coefficient is outside \((0, 1)\) leaves
it as it was, so a first cycle run with `relaxation-coeff = 1` only moves the ramp from zero to the next relaxed
cycle.

On [MPI ranks](#mpi-ranks) IGLOO is time-accurate, and `relaxation = true` is refused wherever a time-accurate IGLOO
couples: the store is live there only when a re-read of `input.ini` turns relaxation on in a cycle IGLOO sits out
(`IGLOO-coupling = none`, its sources frozen), each rank holding the store of its own blocks; rank 0 gathers every
block's store and writes the whole file. No restart on ranks reads it: from that field IGLOO's population is of the
earlier time it sat out from, and the restart stops before (with IGLOO coupling in no cycle, the store is not read).

**A time-accurate IGLOO's population.** The parcels of a [time-accurate IGLOO](#mose-and-a-time-accurate-igloo) are
not in MOSE's field file either. Once IGLOO has shared a step, MI2 writes them with IGLOO's own writer to
`OUTPUT/<IGLOO prefix>population.bin` each time MOSE writes the field a restart reads (after a step IGLOO shares,
after a MOSE iteration of another cycle, at a common output), and at the end of the run; each write goes to
`population.part.bin`, then is renamed. The file holds the time the parcels are at: the field's while IGLOO shares the steps, the end of
its last shared step once it is frozen. A restart whose MOSE continues its run reads it back after IGLOO's set-up when
it is of the restored field's time (to $10^{-12}$):

```text
 [MI2] IGLOO restarts with its population from OUTPUT/part-population.bin (t =   1.107662472737148E-04 s)
```

and goes on as the run in one go: `shared-step`'s 30 + 30 steps end with the gas field and the population of the 60
steps in one go, byte for byte. With inlet faces that release (`parcels-per-cell` above 0) the file also holds what
each inlet face cell has collected and when it last released, and the release record goes on as the exit records
do; with `parcels-per-cell = 0` the file is the one of a run without inlet faces. The first step of a restart hands
IGLOO MOSE's face records evaluated on the restored field, where the run in one go hands those of the previous
step's last stage: a 401 or 411 face that releases at that step starts its parcel at another gas velocity of the
face, and a 401 or 411 face on a gas inflow MOSE computes (gas boundaries 401, 402, a grain, 504) collects another
mass in that step. `igloo-injection`'s 250 + 250 steps (a 403 gas inlet, no release at step 251) end with the bytes
of the 500 in one go. A new MOSE run removes the population an earlier run left. With `[IGLOO-Erosion]` the
file also holds the wall impacts since IGLOO's last output (it is written after IGLOO's outputs of its step), so a
restart writes the wall files of the run in one go (`igloo-outputs`).

With `sol-overwrite = false` in `[MOSE-IO]` or `[ICE-IO]`, a restart reads the unnumbered `<prefix>field.tec` that
the end of the last completed run wrote, not the numbered outputs that follow it. The hand-off of that end is the one
that matches, so the numbered outputs in between write none. A run that never ended (its first run stopped) has
numbered fields and no hand-off: the rule below applies to it.

#### A restart that cannot be continued exactly

Two things make a restart other than the run in one go:

- **IGLOO iterates** (`IGLOO-coupling` ≠ `none` in some cycle, and `newrun = false` in MOSE or ICE). A steady IGLOO keeps neither its
  parcels nor the sources it hands the gas from one run to the next, so it starts empty on the restored fields: the
  gas receives no source of IGLOO until IGLOO's first sweep of the restart (start the schedule with a cycle of
  `MOSE-iter = 0`, `IGLOO-coupling = sources`). Only the under-relaxation store is carried over (above). A
  time-accurate IGLOO goes on from its population (above); it starts from its initial population when that is not
  read back: the file is missing, is not a file IGLOO reads, is of another time than the gas field, or MOSE does not
  continue the run of its field.
- **ICE's hand-off cannot be used.** This happens when the file
  - is missing (a run stopped before its first step end with both outputs, or fields of an older binary);
  - is of another coupling step than the fields (the run stopped after a solver wrote its field in the middle of a
    step: ICE's field of another iteration than `CYCLE`, or MOSE's of another than `MI2_MOSE_ITERATION`);
  - is not a file MI2 wrote in full;
  - does not match ICE's set-up (blocks, dimensions, mesh coordinates, variables);
  - or a solver restarts without the counters of the run its field comes from (a time-accurate run from a steady
    field, the other way round, or a field without counters).

  The first MOSE block then runs without ICE's source.

Such a restart stops at set-up, before any iteration, when it **continues a time-accurate run**. That is, a cycle in
which IGLOO (or ICE) iterates is time-accurate and the solver that keeps that time resumes its counters:

- the gas the sources go to steps in physical time: `[MOSE-Numerics] time-accurate = true`, MOSE iterates in the
  schedule (sources stay in force until the next solve, whichever cycle MOSE iterates in) and MOSE resumes its
  counters; or
- ICE iterates in that cycle with `[ICE-Numerics] time-accurate = true`, and ICE resumes its counters.

`[HYDRA-Parameters] time-accurate` is not read for this (it only labels the end-of-run balances), nor is IGLOO's
coupling mode (`IGLOO-coupling` `sources` or `euler`): IGLOO's own solve has no time step. A time-accurate run started from a steady
field resumes no counters: it is a new run from that field, not a continuation.

- **Stop**, in a time-accurate continuation. The message names the cycle, the reason and the way out: a new run from
  the restored fields (`test/evap-box-ta` restarted):

    ```text
     [ERROR] MI2: newrun = false with IGLOO, and IGLOO iterates in cycle 1, a time-accurate cycle: the gas IGLOO hands its sources to steps in physical time ([MOSE-Numerics] time-accurate = true) and continues the restored run (MOSE resumes its counters). ... To go on from these fields, start a new run from them: keep a copy of INPUT/gas-ic.tec (the initial condition it replaces); copy OUTPUT/gas-field.tec to INPUT/gas-ic.tec; set newrun = true in [MOSE-Parameters]
    ```

  The way out is in the format each field was written in. A `.vtm` is copied with the block files it lists:
  `copy OUTPUT/gas-field.vtm to INPUT/gas-ic.vtm and OUTPUT/vtk/gas-fieldBlock*.vts to INPUT/vtk/`. When a solver's
  `ic-format` differs from its `sol-format`, the way out also says `set ic-format = <sol-format> in [MOSE-IO]` (or
  `[ICE-IO]`).
  With a time-accurate IGLOO the message begins `newrun = false with a time-accurate IGLOO, and its population is not
  read back: <why>`, e.g. `OUTPUT/part-population.bin (t =   7.378167899782469E-05 s) is not of the gas field restored
  (t =   1.478117808281397E-04 s): its parcels are of an earlier time: IGLOO sat out the steps since (...), ...` (a
  field written while IGLOO was frozen: a restart in which IGLOO shares steps again is a resume after a gap; or a run
  stopped between the write of MOSE's field and that of the population, which follows IGLOO's outputs) or
  `OUTPUT/part-population.bin is missing` (also a field written before IGLOO's first shared step). A restart in which
  IGLOO iterates in no cycle does not read the population.
- **Stop**, too, when ICE's hand-off cannot be used and ICE iterates in no cycle (`ICE-iter = 0` everywhere). The gas
  receives ICE's source only once ICE has solved or the hand-off was read, so the run would end without it.
- **One warning** otherwise (a steady schedule, or counters not resumed); the run goes on:

    ```text
     [WARNING] MI2: ICE's hand-off is not used: OUTPUT/part-coupling.tec is missing (...). The first MOSE block runs without ICE's source. No time-accurate run is continued here (a steady schedule, or counters not resumed): a steady run converges again, a time-accurate one is a new run from the restored fields
     [WARNING] MI2: newrun = false with IGLOO: IGLOO keeps no parcels and no sources from one run to the next, so it starts empty on the restored fields: a new IGLOO start. ...
    ```

  A steady restart without the hand-off converges to the state of the run in one go (measured on
  `steady-ice-smoke` and `steady-ice-burnout`: 20 coupling steps restarted for 60 against 80 in one go, the
  fields equal to 1e-13 and 7e-11 of their range).
- **Nothing** is said when nothing is lost: no cycle runs IGLOO and the hand-off is read.

Not checked: the order of the materials (two cases with the same families per material in another order are taken for
one) and, for a time-accurate ICE, the time of the hand-off.

---

## `[MI2-Coupling]`

| Parameter | Default | Meaning |
|-----------|---------|---------|
| `report` | `false` | Print the `[MI2-report]` lines at every coupling step (see [Coupling report](#coupling-report)) |
| `datum-correction` | `true` | Apply the enthalpy-datum offsets (see [Energy datum](#energy-datum)). `false` computes and prints them without applying them: diagnostic use only |
| `shortage-limit` | `0.01` | The largest share of a gas species a reaction consumes that a cell may lack before the run stops (see [Consumed species](#condensed-solvers-to-the-gas)). 0 stops at the first shortage, 1 never stops |
| `products-<material>` | — | No longer read: a non-empty value stops the run. A material's gas species come from `INPUT/<name>-coupling.txt` |

```ini
[MI2-Coupling]
report = true
```

---

## What is exchanged

### Gas to the condensed solvers

At each coupling step in which it runs, each condensed solver receives the gas state of every interior cell:

- **IGLOO**: the density of each gas species, the velocity, temperature, ratio of specific heats, gas constant,
  viscosity and conductivity; and, on the gas inlet faces, the gas mass flow \(\dot m\) [kg/s] of each face cell,
  which scales a particle inlet that injects in proportion to the gas (particle boundary 401, or 411: the same inlet whose
  speed comes from the acceleration length delta instead of the ratio kV). The mass flow is the
  one MOSE computes at the face for gas boundaries 401, 402, 405, 406 and 407, and the prescribed mass flux times the
  face area for 403, 404 and 420 (for a solid-propellant grain in its inflow mode, the burn law's flux at the cell
  pressure). A pyrolysing fuel wall (504) whose section gives the inlet keys of IGLOO's phase (`<phase>-krho` ...: a
  particle inlet 401 on those cells, ATLAS) hands the gas mass flux it blows times the face area, 0 while the surface
  is inert; its other cells hand nothing. The particle inlet injects `krho/(1 - krho_tot)` times that mass flow, and
  a 401 starts its parcels at kV times the gas velocity of the face: that of the face state MOSE's inflow flux takes
  on 401 to 404, the blowing velocity (the blown mass flux over the gas density at the wall, along the normal into
  the gas) on a 504. A particle inlet 401 or 411 on a gas boundary of another kind stops the run. When IGLOO solves
  before MOSE's first iteration of the run (`MOSE-iter = 0` in the first cycle, or a restart that runs IGLOO
  first), the coupler first has MOSE evaluate the finest grid as an iteration does before its update (fluxes and
  boundary records, no update, no condensed source): the mass flow is then that of the initial field.
- **ICE**: density, velocity, temperature, gas constant, ratio of specific heats, viscosity and conductivity.

Each material also reads the gas around its drops ([The local gas](#the-local-gas)): ICE receives the value of every
cell before each step, IGLOO reads it from the species densities it receives.

When IGLOO runs, the gas boundary records of `INPUT/<gas>-bc.txt` must be grouped by block, then by face 1 to 6.

### Condensed solvers to the gas

The sources are applied to MOSE's residual at every Runge-Kutta stage:

| Exchange | IGLOO, `IGLOO-coupling = sources` | IGLOO, `IGLOO-coupling = euler` | ICE |
|----------|-----------------------------------|---------------------------------|-----|
| Momentum, energy | IGLOO's source field | from IGLOO's Eulerian fields (velocity, temperature, density, number density of each family) at the current gas state | ICE's momentum and energy sources of every family |
| Mass, species | each converting material's mass through its reaction of `coupling.txt` | none (refused with a converting material) | each converting material's mass through its reaction of `coupling.txt` |
| Enthalpy datum | offset on the converted mass | — | offset on the converted mass |
| Generated mass | withheld from the gas, born in an ICE family | — | withheld from the gas, born in an ICE family |
| Burn-out | — | — | what ICE removes at burn-out, through the material's reaction ([Burn-out in ICE](#burn-out-in-ice)) |

A material **converts** when it evaporates or burns. A material that does neither hands the gas momentum and energy
only. A reaction of `coupling.txt` gives the kg of each gas species per kg converted (negative: consumed).
When IGLOO runs in the last cycle that runs it, IGLOO computes both its source field and its Eulerian fields, so its
output carries both; the gas receives the mode of that cycle's `IGLOO-coupling`.

**Consumed species.** A species a reaction consumes cannot leave a cell faster than the rate that empties the cell
over the stage's step (shared between the families, or the IGLOO materials, that consume a species). Where it would,
the whole reaction of that material is scaled down to what the cell can supply: the gas receives no product of a
species it did not hold, and none of the energy offset of those species. The condensed solver has lost the mass all
the same, so the run stops when a cell lacks more
than `shortage-limit` of what a reaction needs: the step burns more than the gas holds. A shortage below 1e-12 of the
cell's gas, at the level of MOSE's species floor, is scaled without being counted. Below the limit, the count and the
largest shortage are printed at the end of the run.

**Non-finite sources.** After each solve, a non-finite value in what IGLOO or ICE hands the gas stops the run,
naming the solver, block, cell and slot.

---

## Evaporation and combustion

### The coupling file

`INPUT/<name>-coupling.txt` says what the mass a material loses becomes. ATLAS GPB writes one for each condensed phase:
the vapour of an evaporating material, and the reactions of `particle-mechanism` for a burning one. Only `hydra-MI2`
reads it. For example, aluminium burns with steam, and its alumina is born as drops of the phase `part`:

```text
format 1
gas phase=gas
species H2 H2O N2

reaction AL(L) combustion h298=3.2133040798e+05
  gas H2O -1.0015181343e+00
  gas H2 1.1207663385e-01
  oxidiser H2O 0.6
  generated AL2O3(L) 1.8894415005e+00 h298=-1.6058800507e+07 phase=part
```

Each line is described in [ATLAS GPB](https://open-hydra.github.io/ATLAS/user-guide/gpb/output/#prefixcouplingtxt).
The `oxidiser` lines set the burning rate of a Beckstead material ([The local gas](#the-local-gas)).

The input of the solver chooses the model, and `hydra-MI2` takes the reaction that goes with it:

| The material | Takes |
|---|---|
| burns | `combustion` |
| evaporates, and does not burn | `evaporation` |
| burns and carries another material (IGLOO) | `combustion` and `carry`; `carry` alone when it keeps all it forms |
| is carried and handed to the gas at burn-out (IGLOO, `residue = off`) | `release` |

The run stops when:

- a reaction it needs is missing, or the whole file;
- the file is of another gas: another name, or other species or another order;
- a line is unknown, incomplete or repeated, or holds a value that is not a number;
- a generated mass has no phase, or one that ICE does not run;
- the masses of a reaction do not add up to 1 within 1e-8.

The message names the file and the line. After a change of the phases in `input.ini`, run ATLAS GPB again. At setup the
run prints the reactions it uses:

```text
 [MI2] IGLOO material -> gas species, per kg of material (INPUT/part-coupling.txt)
```

A material that ICE and IGLOO both run and burn with two models gets a warning.

### The local gas

A material reads the gas of the cell around its drops:

| Model | Reads | From the coupling file |
|---|---|---|
| evaporation | the mass fraction of its vapour: no drop evaporates into a gas saturated at its surface | the gas line of its `evaporation` |
| `combustion = Beckstead` | $X = \sum_s w_s X_s$, the effective oxidiser mole fraction: the drops burn at `K-burn` $X$, and not at all without oxidiser | the `oxidiser` lines of its reaction |
| `combustion = direct` | nothing | its reaction makes one gas species and consumes none |

A gas of one species holds no composition: evaporation sees it dry, and Beckstead burns at $X = 1$, as a solver alone
does. The setup prints what each material reads:

```text
 [MI2] IGLOO material AL(L) burns on Beckstead at K-burn X, X = 0.6000 X(H2O) of the local gas
```

The run stops on a Beckstead material whose reaction names no oxidiser in a gas of several species (give the
reaction `oxidisers: {<species>: <weight>}` and run ATLAS GPB again), and on `direct` with a reaction that consumes a
gas species or makes a condensed product.

### Carried material (IGLOO)

An IGLOO drop can carry part of what its burning forms (`carry` in `[IGLOO-Physics]`). The material then needs its
`combustion` reaction and its `carry` one, which says what the gas gives and receives for the carried part. With
`residue = off` the carried material needs its `release` reaction too. The run stops when IGLOO's `yield` and the
`carried` line differ by more than 1e-7.

A drop that keeps all it forms (`share = 1`, `carry = constant`) needs its `carry` reaction alone, which then holds the
oxidisers: the way to burn a metal in IGLOO without ICE. The oxide stays on the drop and, with `residue = on`, is a
parcel of its own at burnout; there is no smoke. The case then declares two materials in the IGLOO phase, the metal
and its oxide (`test/MI2/cases/igloo-al-keep`).

### Burn-out in ICE

When ICE removes the last drops of a burning family that leaves no residue, what they held (mass, momentum, energy)
is stored and handed to the gas through the material's reaction: as a rate in a steady run, spread over the next MOSE block
in a time-accurate one.

### Generated mass

The reaction of a burning material can make one condensed product, its oxide for instance. This **generated mass** is
born as new drops in an ICE family: the `generated` line of the reaction names its material, its kg per kg burnt and
the phase. It takes its mass, momentum and energy from what the burning material hands over, and the gas receives the
rest. What ATLAS asks for is in
[ATLAS GPB](https://open-hydra.github.io/ATLAS/user-guide/gpb/condensed-solid/#the-mass-a-burning-material-generates).
For a burning material of either solver the run stops unless:

- the generated material is a material of the phase ICE runs;
- it has exactly one family, of closure `MK`, and neither evaporates nor burns;
- the burning material has `d-gen` > 0, the diameter the new drops are born with.

When an IGLOO material generates it, the run also needs ICE, `relaxation = false`, and `IGLOO-coupling = sources` in every cycle
that runs IGLOO.

The mass an IGLOO material generates is born with the velocity and temperature of the parcels that burnt in the cell;
where no parcel gave them, at rest at 298.15 K, with a warning. It reaches ICE as a source of its family over ICE's own
steps (rates) or, when MOSE and ICE are both time-accurate, as the amounts each MOSE block made, added after the block.
The setup prints one line for each:

```text
 [MI2] ICE material AL(L) generates AL2O3(L) (family 2): ...
```

### Energy datum

MOSE's species enthalpies include their heats of formation; ICE and IGLOO hold a material's enthalpy on their own
datum (the property table's). For each converting material, `hydra-MI2` adds to the energy the gas receives a constant
offset per kg converted, evaluated at \(T_\text{ref} = 298.15\) K:

- evaporation: \(\Delta h = \sum_s \nu_s\, h_s(T_\text{ref}) - \left(h_\text{solver}(T_\text{ref}) + L_v(T_\text{ref})\right)\);
- combustion: \(\Delta h = h_{298} - h_\text{solver}(T_\text{ref})\), with \(h_{298}\) the material's formation-inclusive
  enthalpy of its reaction (`h298`);

and the same for a carried material and for a generated mass. The setup prints the table under
`[MI2] enthalpy-datum reconciliation [J per kg of material converted]`. Two warnings size what the offset cannot fix:
an evaporating material with a constant latent heat (give it as the `Lv` column of the property table), and a
Beckstead `q-comb` that differs by more than 5 % from the heat of the reaction from the material at its `T-ign`.

---

## Run output

### Setup

The run prints the [common layout](using.md#run-output). Its Coupling section holds the schedule as resolved, one item
per cycle (its coupling steps, the iterations of each solver that runs in it, and its time mode), the
[phase table](#the-phase-table), and the solvers' grids. Before it, each solver's set-up and the coupler's notes:
the reactions and datum offsets of each solver, and the generated masses. Each cycle starts with a marker line,
`--- Cycle <c> of <n>: ...`.

### Output files

Each solver writes its solutions at its own interval (`[MOSE-IO]`, `[ICE-IO]` `sol-diter`, `sol-dtime`) and its
end-of-run output. `[HYDRA-IO]` adds the outputs the solvers write together:

- In the cycles that do not share their steps (IGLOO sweeps there), `sol-dcoupling = K`: at the end of every K-th
  coupling step of the run, counted over its cycles, MOSE and ICE write their solutions, and IGLOO its files if it sweeps
  in that step, or its outputs if it is a time-accurate IGLOO frozen there. With `N-coupling = 1 5 20 20` and K = 15
  that is the 9th step of cycle 3, the 4th and the 19th of
  cycle 4. A solver whose solution of that state is already written (its own interval fell on the step's end, or it has
  not iterated since) writes nothing more, nor does a solver whose end-of-run output follows; MOSE writes no common
  output while it steps a coarse level. A
  multiple of K that falls in a cycle where MOSE and ICE share their steps writes nothing: `sol-diter` and `sol-dtime`
  time those cycles.
- IGLOO writes its particle and grid files only at those steps, at the end of each cycle in which it sweeps, and at its
  last sweep: with `N-coupling = 1 20 10 100`, at steps 1, 21, 31 and 131. The sweep before each re-read of
  `input.ini` (`[HYDRA-IO] ini-diter`) writes too, so a re-read that switches IGLOO off finds its last sweep on disk;
  with `ini-diter = 1` every sweep writes. Its other sweeps write nothing.
  `[HYDRA-IO] sol-diter` and `[MOSE-IO] sol-diter` do not time IGLOO's sweeps.
- In the cycles where MOSE shares its steps with ICE or with a time-accurate IGLOO, `sol-diter` (MOSE iterations) and
  `sol-dtime` (MOSE's time, its multiples from 0) make MOSE and its partner write at their multiples, beside their own
  intervals (a time-accurate IGLOO its outputs, [MOSE and a time-accurate IGLOO](#mose-and-a-time-accurate-igloo), also
  in a cycle MOSE shares with ICE while IGLOO is frozen): with `[MOSE-IO] sol-diter = 10000` and `[HYDRA-IO] sol-diter =
  11000`, MOSE writes at 10000, 11000, 20000, 22000, ..., ICE at 11000, 22000, ...
  In the other cycles they do nothing (the Coupling section says so). Both count MOSE's iterations from the start of the
  computation: a restart that resumes MOSE's counters (`newrun = false` from a field of a run of the same kind) goes on
  with the same multiples; any other restart starts both counts again from its first iteration.

IGLOO's file names: with `[MOSE-IO] sol-overwrite = true` one untagged set, replaced at each write; with `false` the
set of a step where MOSE wrote its solution takes MOSE's number (`outloc-<material>-<n>.dat` beside
`<gas>field<n>.tec`), another takes the coupling step of the run (`-step<n>`), and the last sweep's is untagged. A writing
sweep of a cycle before the last one with IGLOO writes the grid files of that cycle's coupling only (`source` with
`IGLOO-coupling = sources`, the Eulerian fields with `euler`). The counter of coupling steps starts at 1 in every run, a
restarted one included: a restarted run writes at its own K-th, 2K-th, ... coupling steps, not at those of the run it
continues; its `-step<n>` files replace the files of the same name the earlier run left in `OUTPUT/`, while MOSE's and
ICE's numbered files, and IGLOO's sets tagged with MOSE's number, go on from the restored output numbers. The Coupling
section's item `Outputs` lists what the run writes. When `input.ini`, read again,
removes the cycles with IGLOO after the one that held its last sweep, or the run ends before them (its end time or a
solver's stop in a shared cycle), that sweep's files keep their tag and the run's end says so (`IGLOO's files of its
last sweep carry the tag "<tag>"`). When it sets `IGLOO-coupling = none` in the cycle IGLOO sweeps in, before the
cycle's end, IGLOO's last sweep is the one before that re-read, which writes (`-step<n>`, or MOSE's number), and the
run's end names its tag in the same way.

### How the files are written

`[HYDRA-IO] atomic-output` (`true`, `nosync`, `false`; default `true`) decides how each whole file replaces the
previous one: written under a temporary name (`part-source.part.tec`, `part-coupling.part.tec`), synced and renamed
over the final name (`true`), the same without the sync (`nosync`), or written in place (`false`, no room for a second
copy; a write that stops leaves the file cut). With `true` and `nosync` a copy taken during a write, a run killed in it
or a full disk find the previous complete file. The value is the coupler's for its own files (`coupling.tec`,
`igloo-relaxation.bin`, `population.bin`) and the default of MOSE, ICE and IGLOO: a solver whose own
`[<solver>-IO] atomic-output` is set keeps its own. A file that cannot be written is a warning,
`[WARNING] <file> was not written (status N)`, and the run goes on with the previous file; the restart that follows
reads the previous one (a field and the coupler's files of different outputs then follow the restart rules above).
A full disk is such a write: gfortran does not report it at the write nor at the close when the data were still in
its buffer, so the coupler compares the size of the under-relaxation store on disk after its close with what it
wrote, and a store cut short is not written (status 5100).
Every run removes at its start, a restart included, and at its normal end the temporary files of the coupler's files a
stopped run left (a line counts them); each solver does the same for its own. On [MPI ranks](#mpi-ranks) rank 0 writes
the coupler's files (IGLOO's population, which IGLOO gathers on it, and the under-relaxation store, whose blocks it
gathers when a re-read turns relaxation on in a cycle IGLOO sits out), warns when one cannot be written and removes
their temporary files; a file that cannot be written stops no rank. Read again during the run
(`[HYDRA-IO] ini-diter`), the key sets the coupler's next writes; the solvers keep the default they took at set-up.

### End-of-run balances

After the marker `--- End of run: final output`, the section **Balances of the run** compares what the coupler handed the
gas against what the gas gained. It holds the mass group when a converting material handed mass to the gas, and the
energy and temperature groups when IGLOO's source coupling or a converting ICE material handed it energy:

```text
 Mass [kg]
   species              handed           gained           rel. error
   1 H2                3.44036507E-09   3.44036507E-09     7.574E-15
   2 H2O              -3.07431433E-08  -3.07431433E-08     2.611E-13
   3 N2                 untouched
   total              -2.73027782E-08

 Energy [J]
   Handed                         7.91163468E-01
   of which the datum correction  9.58121452E-01
   Gas gained                     7.91163468E-01
   Rel. error                     2.601E-11

 Gas temperature, mass-weighted [K]
   Start, end                     2791.000000 -> 2840.957290
   Change                         4.996E+01
```

A species whose change is round-off on the gas's inventory is `untouched`. With an enthalpy-datum correction, the
temperature group also gives the frozen $c_v$, the gas mass, the energy without the correction and the temperature
change it would give. The balances close only for a domain without flow through its boundaries; with
`[HYDRA-Parameters] time-accurate = false` they are pseudo-time integrals (the section says so). Coupling steps in
IGLOO's Eulerian mode are left out, with a warning. A run ends with `GAME OVER`.

### Coupling report

With `[MI2-Coupling] report = true`, each coupling step prints `[MI2-report]` lines (SI units; totals over the
interior cells):

| Line | Values |
|------|--------|
| `cycle <c> step <s> t0 <t> t1 <t>` | the MOSE block's start and end time |
| `gas-momentum` | gas momentum before and after the block (3 + 3) |
| `gas-energy` | gas total energy before and after the block |
| `igloo-to-gas` | IGLOO's force (3), energy rate, mass rate on the gas (source coupling); in a step a time-accurate IGLOO shares, each stage's rates weighed as MOSE's update weighs them, and IGLOO's relaxation time last |
| `igloo-parcels` | a step a time-accurate IGLOO shares: the mass, momentum (3) and energy (IGLOO's datum) of its parcels in flight at the start and at the end of the step; the parcels that leave in the step and the momentum walls take in reflections are not in it |
| `igloo-injected` | a step a time-accurate IGLOO shares: per material, the mass its inlet faces have released since the run's start (a restart from the population file of a run with `[IGLOO-BC] parcels-per-cell` above 0 goes on counting, from any other file it starts at 0) and the mass they hold; 0 and 0 for a material without inlet faces or with `[IGLOO-BC] parcels-per-cell = 0` |
| `ice-to-gas` | ICE's force (3), energy rate, and the range of its relaxation time |
| `ice-to-gas-mass` | ICE's mass rate on the gas (a converting material) |
| `ice-removed-stored` | what ICE's burn-out removals still hold for the gas: mass, momentum (3), energy |
| `ice-removed-rate` | at a block's start, steady run: the removals' rate the gas receives |
| `ice-removed-delivered` | after a block, time-accurate run: the removals delivered |
| `igloo-gen-withheld`, `igloo-gen-rate` | steady run: the generated mass kept out of the gas over the block; the rates handed to ICE (mass, momentum (3), energy, number) |
| `igloo-gen-delivered` | time-accurate run: the generated mass added to ICE after the block |
| `igloo-inlet-mdot` | the gas inflow handed to IGLOO [kg/s] and the number of face records |
| `channel-part <name>` | a `[MI2-Channels]` channel whose donor is the gas: the least and the most, over the cells, of the part of what it asked that the gas gave over the block |
| `restricted block <b> <quantity>` | start on the coarse grids, at each rebuild of the coarse level's sources: the finest grid's total, the coarse level's, the sum of magnitudes |
| `residual level <m> <routine> row <q>` | the same: what IGLOO's (`igloo-source`, `igloo-euler`) or ICE's (`ice`) per-stage routine subtracts from row q of the residual on copies of the finest grid and of level m, with the reaction guard off, and the sum of magnitudes on the finest grid |
| `ice-time` | steady run: ICE's time at the start and end of its block |

---

## Messages

A stop prints the message and ends the run with a non-zero exit status. Most messages begin with `[ERROR]`; the
table quotes their characteristic words.

| When | Message (start) | Cause |
|------|-----------------|-------|
| input | `"<key>" is not an option of section [HYDRA-Parameters], or it holds no value` | a list key outside `[HYDRA-Parameters]` or empty |
| input | `ICE-iter has <n> values but MOSE-iter has <m>` (same for `IGLOO-coupling`) | list lengths differ |
| input | `relaxation-coeff must have either 1 value or one per IGLOO-coupling cycle` | |
| input | `hydra-MI2 does not support multigrid` | `[HYDRA-Multigrid] levels` > 1 |
| input | `[HYDRA-Multigrid] cycle is available in hydra-AF and hydra-MF only: use cycle = none.` | `[HYDRA-Multigrid] cycle` ≠ `none` |
| phases | `no INPUT/*phase.txt listed in filelist.txt`; `cannot open phase file`; `phase file ... is empty` | |
| phases | `cannot parse phase file name`; `phase name ... contains "-"`; `is an UNNAMED phase but the case has other phase files`; `two phase files share the name`; `is a substring of`; `does not fit ...'s prefix buffer` | [naming rules](#naming-rules) |
| phases | `is a SOLID BULK phase`; `unknown phase type on line 1` | line 1 of a phase file |
| phases | `two ideal-gas phases`; `no ideal-gas phase file found` | |
| phases | `<solver> runs the phase of INPUT/<name>-phase.txt, which is not among the condensed phases` | `filelist.txt` is not of this case |
| phases | `ICE and IGLOO both run INPUT/<name>-phase.txt` | one phase for both solvers |
| coupling file | `[MI2-Coupling] products-<material> is no longer read` | retired key |
| coupling file | `material <m> converts and INPUT/<name>-coupling.txt is missing`; `has no ... reaction for the ... material` | [the coupling file](#the-coupling-file) |
| coupling file | `INPUT/<name>-coupling.txt line <n> ...`; `... is of another gas`; `... that does not close the mass` | the file is not of this case, or was edited: run ATLAS GPB again |
| coupling file | `the carry reaction of IGLOO material ... forms ... kg per kg, and IGLOO has yield = ...` | [carried material](#carried-material-igloo) |
| input | `IGLOO-coupling takes none, sources or euler, one per cycle` | a word that is none of them |
| input | `HYDRA-IO: sol-dcoupling, sol-diter and sol-dtime must be > 0.` | (read again, the registry's check stops first: `<key> must be > 0`) |
| `input.ini` read again | `IGLOO-coupling has <n> values; it had <m> when the run started` | |
| setup | `an IGLOO material evaporates or burns and a cycle has IGLOO-coupling = euler` | |
| setup, or `input.ini` read again | `[MI2-Channels] <name>: IGLOO absorbs and gives up mass with IGLOO-coupling = sources only` | a channel with `birth-d` into IGLOO runs with both |
| setup | `its combustion row gives no d-gen`; `cannot be born in ICE: ...`; `is born in the phase of INPUT/..., and ICE runs that of INPUT/...`; `born in ICE, and ICE is not run`; `relaxation = true blends two coupling steps` | [generated mass](#generated-mass) |
| setup, `input.ini` read again, or step (ICE read its own again) | `cycle <c> advances MOSE and ICE together, and only ... is time-accurate` | set `time-accurate` alike in both |
| setup, or `input.ini` read again | `cycle <c> advances MOSE and ICE together in physical time: ...`; `..., and IGLOO iterates in it too: a step the three share is not available with a steady IGLOO` | [MOSE and ICE in physical time](#mose-and-ice-in-physical-time) |
| setup, `input.ini` read again, or step | `cycle <c> advances MOSE, ICE and a time-accurate IGLOO together stage by stage at MOSE's <n> stages, and ICE's time-scheme has <m>`; `..., and [ICE-Numerics] tau-factor = 0` | [MOSE, ICE and a time-accurate IGLOO](#mose-ice-and-a-time-accurate-igloo) |
| step | `cycle <c>: the clocks of MOSE, ICE and IGLOO differ after the step` (or of a pair) | a fault of the coupler: report it |
| setup, or `input.ini` read again | `cycle <c> advances a time-accurate IGLOO ..., and MOSE steps in pseudo-time: the two need the same clock`; `... in the Eulerian mode (IGLOO-coupling = euler)`; `... Set MOSE-iter = 1 there`; `... relaxation = true would blend IGLOO's rates of each stage`; `... MOSE's Strang splitting of the chemistry`; `... MOSE's multirate stepping and multigrid cycles are not supported` | [MOSE and a time-accurate IGLOO](#mose-and-a-time-accurate-igloo) |
| setup | `<channel>: IGLOO is time-accurate ([IGLOO-Numerics] time-accurate = true) and takes no mass a channel moves` | the same |
| step | `IGLOO does not take the time step of MOSE and IGLOO: <why>`; `the time step of MOSE and IGLOO is <dt> s` | the same |
| step | `ICE does not take the time step of MOSE, ICE and IGLOO: <why>` (or IGLOO); `the time step of MOSE, ICE and IGLOO is <dt> s` | a fault of the coupler: report it |
| step | `MOSE and a time-accurate IGLOO advance together stage by stage, and [MI2-Channels] hands the gas amounts between solver steps` (or MOSE, ICE and a time-accurate IGLOO) | the same |
| setup | `newrun = false with a time-accurate IGLOO, and its population is not read back: <why>` | [restart](#a-restart-that-cannot-be-continued-exactly) |
| step | `MOSE is at ... s while ICE is at ... s. Start both from the same time` | the same |
| step | `cycle <c> advances MOSE and a time-accurate IGLOO together in physical time, and MOSE is at ... s while IGLOO's parcels are at ... s: ... is not available` (or MOSE, ICE and a time-accurate IGLOO) | IGLOO shares steps again after steps it sat out ([MOSE and a time-accurate IGLOO](#mose-and-a-time-accurate-igloo), [MOSE, ICE and a time-accurate IGLOO](#mose-ice-and-a-time-accurate-igloo)) |
| setup | `ICE restarts ([ICE-Parameters] newrun = false) and its hand-off cannot be used: ...` (a time-accurate continuation, or ICE in no cycle) | [restart](#a-restart-that-cannot-be-continued-exactly) |
| setup | `[MOSE-Multigrid] level<m>-iter > 0 (m > 1) starts MOSE on its coarse grids, and the run is time-accurate ...` | run steady, or set `level<m>-iter = 0` for every m > 1 |
| setup, step | `[MOSE-Multigrid] level<m>-iter > 0 (m > 1) starts MOSE on its coarse grids, and relaxation = true ...` | set `relaxation = false`, or `level<m>-iter = 0` for every m > 1 |
| setup | `[MOSE-Multigrid] level<m>-iter > 0 (m > 1) starts MOSE on its coarse grids, and newrun = false ...` | set `newrun = true`, or `level<m>-iter = 0` for every m > 1 to restart on the finest grid |
| setup, step | `[MOSE-Multigrid] level1-iter is not set: with levels > 1 it is the iteration limit of MOSE's finest grid ...` | set `level1-iter` (the value `iter-threshold` would have) |
| setup | `[ICE-Multigrid] levels = <n>: the coupler hands the gas to ICE's finest grid ...` | ICE's coarse levels are not coupled: use `levels = 1` |
| setup | `newrun = false with IGLOO, and IGLOO iterates in cycle <c>, a time-accurate cycle` | a cold IGLOO start does not continue a time-accurate run: start a new run from the fields ([restart](#a-restart-that-cannot-be-continued-exactly)) |
| step | `MOSExIGLOO: IGLOO gasblock <b> extends beyond MOSE's ghosted range` | the gas and particle meshes disagree |
| step | `record <i> of INPUT/<gas>-bc.txt is of block ...` | gas boundary records out of order |
| step | `particles injected in proportion to the gas mass flow (particle BC 401 or 411) on a gas boundary of kind ...` | |
| step | `particles injected at the gas velocity of the face (particle BC 401 or 411) on a gas boundary of kind ...` | only the inlets 401-404 and the pyrolysing wall 504 have a face state |
| step | `ICE family <g> (material <m>) loses mass and INPUT/<name>-coupling.txt has no reaction for its material` | |
| step | `ICE handed a non-finite source`; `IGLOO handed a non-finite source`; `IGLOO handed a non-finite Eulerian field` | |
| re-read | `[ERROR] Required parameter not set: <key>` | see [Reading `input.ini` again](#reading-inputini-again) |

Warnings and notes do not stop the run:

| Message (start) | Meaning |
|-----------------|---------|
| `[WARNING] MI2: <solver> material <name>: the latent heat is a constant` | a constant `Lv` against the property tables |
| `[WARNING] MI2: <solver> material <name>: q-comb = ... differs from it by more than 5 %` | Beckstead's retained heat taken from another heat |
| `[WARNING] datum-correction = false` | offsets printed, not applied |
| `[WARNING] MI2: material ... burns as ... in ICE and as ... in IGLOO` | the two solvers run the same material with two models |
| `[WARNING] MI2: in <n> cells ... ... born with no parcel's state` | generated mass born at rest, 298.15 K |
| `[MI2] ... source FROZEN this cycle` | [frozen sources](#frozen-sources) |
| `[MI2] ICE starts at MOSE's time` | drops that start in a gas that already runs |
| `[MI2] IGLOO's parcels start at MOSE's time, <t> s` | the first step a time-accurate IGLOO shares ([MOSE and a time-accurate IGLOO](#mose-and-a-time-accurate-igloo)) |
| `[MI2] the run ends at ... s` | `time-threshold` was reached, or a solver's own condition was met |
| `[MI2] ... has met its own stop condition` | MOSE and its partner (ICE or IGLOO) advance together, so it ends the run for both |
| `[WARNING] MI2: an overset mesh: <n> chimera (102) boundary cells on <b> block(s)` | set-up: the coupler makes no correction for a chimera overlap; every sum over the domain it prints (the gas content, what ICE and IGLOO hand the gas, the [coupling report](#coupling-report), the [end-of-run balances](#end-of-run-balances)) counts the overlap once per block that covers it |
| `[WARNING] MI2: input.ini, read again, advances <solver> after the iteration the schedule had made its last` | the rows and the solution due at that iteration were not written ([one coupling step](#one-coupling-step)) |
| `[WARNING] MI2: newrun = false with IGLOO` | IGLOO starts empty on the restored fields ([restart](#a-restart-that-cannot-be-continued-exactly)) |
| `[WARNING] MI2: newrun = false with a time-accurate IGLOO, and its population is not read back` | IGLOO starts from its initial population (a steady schedule, or counters not resumed) |
| `[MI2] IGLOO restarts with its population from OUTPUT/<prefix>population.bin` | a restart read the population of its gas field ([restart](#restart)) |
| `[MI2] MOSE starts anew: OUTPUT/<prefix>population.bin of an earlier run removed` | [restart](#restart) |
| `[WARNING] MI2: ICE's hand-off is not used: ...` | the hand-off cannot be used and no time-accurate run is continued: the first MOSE block runs without ICE's source ([restart](#a-restart-that-cannot-be-continued-exactly)) |
| `[MI2] ICE starts anew: OUTPUT/<prefix>coupling.tec of an earlier run removed` | [restart](#restart) |
| `[MI2] IGLOO's under-relaxation goes on from the source the gas had at MOSE iteration <n>` | a MOSE restart read the under-relaxation store of its field ([restart](#restart)) |
| `[WARNING] MI2: IGLOO's under-relaxation store ... is not used: ...` | the first relaxed MOSE block of the restart takes IGLOO's source whole: the run does not continue the one it restarts ([restart](#restart)) |
| `[MI2] MOSE starts anew: OUTPUT/<prefix>igloo-relaxation.bin of an earlier run removed` | [restart](#restart) |
| `[MI2] MOSE (ICE) made no iteration in this run` | a restarted solver writes no end-of-run output |
| `[WARNING] MI2: [MI2-Channels] <name>: IGLOO took in more <species> than the gas could give` | once per channel: IGLOO absorbs before the gas gives, and the gas ran short |
| `[WARNING] MI2: [MI2-Channels] <name>: ICE holds no drops where IGLOO's last sweep moved a mass` | once per channel, in a cycle with `IGLOO-coupling = none`: that mass is left out |
| `[MI2] WARNING: [MI2-Channels]: <n> (species,cell,iteration) limits` | end of run: the gas could not give all that the laws asked for |
| `[MI2] [MI2-Channels]: the channels whose mass IGLOO already holds were short in <n> ...; those took mass in <m> of them` | end of run: the gas serves the channels IGLOO holds first, so where it could not give them all they asked, the other channels of the species took nothing (`<m>` = 0) |
| `[MI2] WARNING: the reaction guard scaled <n> (cell, stage) reactions down` | end of run: a reaction short of a species it consumes, below `shortage-limit` |
| `[ERROR] MI2: a cell lacked <s> of a gas species a reaction consumes` | a shortage above `shortage-limit`: shorten the step |
| `[ERROR] MI2: <solver> material <name> burns on Beckstead in a gas of several species and its reaction names no oxidiser` | setup: give the reaction its oxidisers |
| `[ERROR] MI2: <solver> material <name> burns with combustion = direct ... consume none` | setup: a `direct` reaction that consumes a gas species |
| `[WARNING] <n> coupling step(s) used the EULERIAN branch` | end of run: those steps are not in the balances |

---

## Test cases

The cases of `test/MI2/` are listed in [Testing](../development/testing.md#hydra-mi2); what they verify, with the
measured results, is in [Verification & Validation](../vv/index.md).
