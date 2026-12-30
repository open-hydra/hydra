# hydra-MI2 tests

`cases/` holds one small case per path along which mass, momentum or energy moves among MOSE (gas), IGLOO
(Lagrangian) and ICE (Eulerian). Each case is judged by its `check.py` (or `check.sh`), which lists its claims in its
header and prints one PASS/FAIL line per claim. `validation/` holds the cases compared against references.

```bash
test/MI2/run.sh [-x exe] [-s scratch] [-t threads] [case ...]   # all of cases/ but fpe and the rank cases
test/MI2/run.sh fpe                                              # builds an -fpe0 binary first (FPE_EXE: use one)
test/MI2/run.sh [-l legs] mpi-<case>                             # a rank case (an MPI build), or some of its legs
```

The executable defaults to `bin/hydra_MI2`, the scratch directory to `/tmp/mi2-tests-$USER`; the scratch directory must
lie outside `test/`. Each case's PASS/FAIL lines are left in `<scratch>/<case>.check`.

## cases/

| Case | What moves | Judged |
|---|---|---|
| `igloo-evap` | IGLOO drops evaporate into the gas (an `evaporation` reaction) | mass, species, energy books |
| `igloo-evap-sa` | the same, the gas RANS (Spalart-Allmaras) | the books; the turbulence variable left alone |
| `igloo-two-materials` | two IGLOO materials, each into its own species (evaporation, combustion) | each material's mass to its species |
| `igloo-burn` | IGLOO drops burn into the gas (a `combustion` reaction) | mass, momentum, heat of reaction, energy against closed forms |
| `igloo-al` | IGLOO aluminium burns, carries its oxide, generates alumina in ICE | mass, species, momentum, energy across the three solvers; number; hand-off |
| `igloo-al-release` | as `igloo-al`, the carried oxide released into ICE at burnout (a `release` reaction) | the same |
| `igloo-al-keep` | IGLOO aluminium keeps all its oxide (`share = 1`), no ICE: an oxide parcel at burnout | the carry reaction alone, with its oxidiser; the residues; species, momentum, energy |
| `ice-evap` | ICE drops evaporate into the gas, MOSE and ICE together in physical time | mass, momentum, energy: the gas's gain against the drops' loss |
| `ice-exchange` | ICE drag and heat to the gas, no mass | the frozen source against closed forms |
| `igloo-exchange` | IGLOO drag and heat to the gas, no mass, MOSE and a time-accurate IGLOO in one step, stage by stage | the two-way exchange against an oracle of the same equations; the books of both solvers step by step |
| `three-exchange` | ICE and IGLOO drag and heat to the gas, the same particles in both in unequal amounts, MOSE, ICE and a time-accurate IGLOO in one step, stage by stage | the exchange against the two-way oracle of their total mass; ICE's force over IGLOO's in every step; the books of the three solvers |
| `ice-burn` | ICE drops burn into the gas | mass, heat of reaction, energy against closed forms |
| `ice-burnout` | ICE drops burn out; what is left at d-burnout is stored and handed whole to the gas | the books of the removal |
| `ice-burnout-steady` | `ice-burnout` in pseudo-time on a nozzle | the converged field independent of ICE's step |
| `ice-al` | ICE aluminium burns, generates alumina in another ICE family | one ICE step against closed forms; birth state; the gas's species |
| `ice-igloo-burn` | ICE and IGLOO burning in one gas | the books per phase |
| `ch-gas-ice` | `[MI2-Channels]`: gas → ICE, born as new drops | ICE's gain; the gas's rate |
| `ch-gas-igloo` | `[MI2-Channels]`: gas → IGLOO, absorbed (lagged books) | the lag; steady absorption; the gas's books against IGLOO's report |
| `ch-steady` | `[MI2-Channels]`: IGLOO → ICE, ICE → IGLOO, gas → ICE in pseudo-time | the rates of each channel |
| `ch-books` | `[MI2-Channels]`: channels that share IGLOO's total, cycles without a sweep of IGLOO, a gas short of the species | the same mass at both ends; a short gas serves the channel IGLOO already holds first, per cell and iteration |
| `refusals` | `[MI2-Channels]` lines refused at setup | the message, before any step |

The cases below test what is not a path of mass: the solvers against each other, the set-up, and the run.

| Case | What | Judged |
|---|---|---|
| `twins` | one burning material in ICE and in IGLOO (`twins/igloo`): direct, Beckstead, burnout | each its closed forms; the energy per kg and the law constant, ICE against IGLOO |
| `burnout` | `ice-burnout` with a long step, frozen (one and two ICE steps), cold; `d-stop` beside `d-burnout` | `ice-burnout/check.py` in each mode; the refusal |
| `routing` | the phase each solver runs, and the names of the phases | exit status and message of 18 decks |
| `shared-step` | MOSE and ICE together in physical time | first order in time, and the order of RK2 and RK3 taken stage by stage (slip, drop temperature, the gas inside one bin of its table); the books of both solvers with drag, heat, burning, burn-out and generated mass; a heavy load of drops; restart, start, stop; the refusals |
| `coupling-file` | `INPUT/<phase>coupling.txt`: one line wrong, missing or repeated at a time | the message, before any step |
| `ini-reread` | `[HYDRA-IO] ini-diter`: input.ini re-read during the run | OUTPUT byte-identical to the run without |
| `floor-guard` | the reaction guard on rates | no scaling of a legitimate sink; a reaction short of its species stops the run, or is scaled to nothing under `shortage-limit = 1` |
| `gas-fraction` | the vapour and the oxidiser each material reads of the local gas, in ICE and IGLOO | no evaporation into a saturated gas, less into a half-saturated one; no burning without oxidiser; the setup's refusals |
| `multigrid` | MOSE's start on its coarse grids and its V cycle, with IGLOO, ICE and the law channels | what each hands the gas on the coarse level against the finest grid; the refusals |
| `chimera` | an overset mesh | one warning with MOSE's chimera-cell count |
| `ice-bc` | ICE boundary types 301, 300 and 403; the population count | the drops leave at the 301 wall; 300 differs from it (300 reflects the drops, 301 lets them out); the prescribed inflow |
| `mass-flux-inlet` | the gas inflow handed to IGLOO at a 401 or 403 inlet, also before the first gas iteration | the report against g x area; IGLOO's injected flux |
| `inlet-face-velocity` | the gas velocity of the face handed to IGLOO (MOSE's `bc%u_face`): a grain of mode 2 before the first gas iteration, the same from a restart, a 404 with an angle | each parcel's first row against kV times the face state computed apart |
| `pyrolysis-wall-inlet` | a pyrolysing fuel wall (504, binder volume fraction 0.9) loaded with IGLOO's phase: the gas mass flow it blows and its blowing velocity handed to IGLOO (MOSE's `bc%g_gsi`, `bc%u_face`) on the cells of the patch with `<phase>-krho`; on the initial field, after 800 iterations, on an inert surface | the report against the wall file and the closed form of the blown column; the injected flow against krho/(1 - krho) times it; each parcel's first velocity against kV times the blowing velocity; nothing from the patch without the keys, nothing from the inert surface |
| `restart` | MOSE + ICE restarts (`newrun = false`), killed runs, IGLOO restarts | every value equal to the run in one go; the stops and their way out |
| `relax-restart` | IGLOO's under-relaxation across a MOSE restart (`relaxation = true`) | the gas field equal to the run in one go with the store read back; the first source taken whole without it, never ramped from zero; a store that cannot be written warned, the previous one kept, none renamed from the directory planted at its temporary name; the same with a full disk (every file the run writes limited to 1024 bytes, half the store's bytes or one byte less than the store), which gfortran does not report at the write |
| `output-cadence` | `[HYDRA-IO] sol-dcoupling` (MOSE, ICE and IGLOO every K coupling steps of the run; IGLOO at each cycle's end and its last sweep) and `sol-diter`, `sol-dtime` (the shared steps) | the files each solver leaves, their numbers, iterations and tags; the fields, histories and IGLOO's files against the run that writes every sweep, byte for byte; the solvers' own outputs against hydra's; a restart; the refusal of 0 |
| `igloo-outputs` | a time-accurate IGLOO's outputs at the common outputs of `[HYDRA-IO]` and at the end of the run: parcels that reach a wall of IGLOO's phase, `[IGLOO-Erosion]`, text and binary particle files | the names and tags of its files (`[MOSE-IO] sol-overwrite`, MOSE's own outputs beside the common ones); its snapshot against the population of the same step; each wall file's mass against the exit records at the wall in its window; a cycle it sits out, before its first shared step and after its last; ICE sharing the steps too; restarts at an output and between two: the wall file of the run in one go, byte for byte |
| `igloo-injection` | a time-accurate IGLOO's phase released at its inlet faces (`[IGLOO-BC] parcels-per-cell`): a channel of uniform gas between a 403 inlet and a 400 outlet, IGLOO's 401 inlet riding with the gas | each site's release times and masses against IGLOO's rule on the run's clock, the IDs, each parcel's state; the exits; every step, released + held = the inflow and in flight = released - exited (`igloo-injected`, `igloo-parcels`); a restart byte for byte; a slip run's books; 0 parcels per cell; the refusal without the key |
| `atomic-output` | `[HYDRA-IO] atomic-output` on `three-exchange`'s box, 20 steps: a directory at the temporary names of MOSE's and ICE's fields, IGLOO's source and the coupler's `coupling.tec` and `population.bin`; the key absent, `false`, `false` with `true` in `[MOSE-IO]`, `[ICE-IO]` and `[IGLOO-IO]`; leftover temporary files; temporary files planted while the run is held after its set-up; a value refused; the key without a value; `input.ini` read again at every step, the key set to `true` or emptied while the run is held | the files warned (`was not written`), the others byte for byte the run without directories; `false` reaches MOSE, ICE and IGLOO, their own keys take precedence; the coupler's leftovers removed before the first step, another file kept; the planted ones of the coupler and of IGLOO removed after the end-of-run marker; the refusal before any step; a key without a value is the absent key at the start and keeps its value at a re-read; a re-read sets the coupler's files, not the solvers' |
| `fpe` | `igloo-evap` at gas-order 2 under `-fpe0` | no trap |

A variant case holds its own `input.ini` and links to its base's `INPUT/` and `MESH/`. A `check.sh` builds its decks
from other cases with the helpers of `checklib.sh`. A channel case is judged
against its base's run (with the channel minus without), so the base runs first. The checks share the readers of
`mi2check.py`. ATLAS writes the inputs: `regen_case.sh` regenerates them; `run_case.sh` runs one case in a scratch
directory.

## The rank cases (an MPI build)

Each `mpi-*` case runs its decks on several MPI ranks and compares them with one rank (`MI2_MPIEXEC` names the
launcher, `IGLOO_TOOLS` IGLOO's `tests/tools`). In an MPI build ctest registers them with label `mpi`, a case with legs
as one test per leg (`MI2.mpi-steady.hold`), so that legs run side by side; each test's `PROCESSORS` are the most ranks
it starts at once (`ctest -j <cores>` keeps to them).

| Case | Legs | Judged |
|---|---|---|
| `mpi-ice` | | MOSE and ICE on 1, 2, 4 and 5 ranks: every output byte for byte |
| `mpi-shared` | | MOSE and ICE sharing each time step, as `mpi-ice` |
| `mpi-channel` | | a law channel on ranks, its limit and shortfall, byte for byte |
| `mpi-levels` | | MOSE's grid levels (a start on levels 3 and 2, a W cycle on the finest grid) alone, with ICE, a steady IGLOO (rates, Eulerian field) and IGLOO's generated mass, on 2 ranks byte for byte against one |
| `mpi-stops` | | the refusals and stops every rank takes together, and the files they read together |
| `mpi-igloo` | | a time-accurate IGLOO on 1, 2, 4 and 5 ranks: its parcels handed between ranks, the fields under the round-off floor |
| `mpi-three` | | MOSE, ICE and a time-accurate IGLOO sharing each step on 1, 2 and 4 ranks |
| `mpi-injection` | `train`, `slip`, `zero`, `across`, `curve`, `atrain` | a time-accurate IGLOO's inlet faces on ranks: release times, IDs, books, restarts |
| `mpi-steady` | `o1`, `o2`, `eu2`, `sw`, `hold`, `cs2`, `ce2`, `relax` | a steady IGLOO on 1, 2 and 4 ranks: its lag K against the closed form, the sweeps after it against one rank, gas orders 1 and 2, the Eulerian coupling, the last cycle, a channel, the relaxation store |
| `mpi-births` | `births`, `gen`, `steady`, `absorb` | births into IGLOO in passes and their IDs, IGLOO's generated mass and law channels on ranks, an absorption into IGLOO with a rank that offers nothing and with a rank that holds no block |

## validation/

| Case | Against | Run |
|---|---|---|
| `JPL-Lagrangian-20micron`, `JPL-Eulerian-20micron`, `JPL-3solver-20micron` | the JPL nozzle, Chang et al. (`JPL_chang.dat`) | `check_jpl.sh` |
| `JPL-3solver-hot-2micron`, `JPL-3solver-hot-20micron` | alumina freezing in the hot nozzle, ICE against IGLOO | `JPL-3solver-hot-2micron/check.sh` |
| `JPL-Lagrangian-20micron-4blocks` | `JPL-Lagrangian-20micron` cut into four blocks, on 1, 2 and 4 ranks of an MPI build: K and the coupling steps to converge, measured (its README) | by hand (README) |
| `evap-box` | an independent integration of the drop equations (`REFERENCE.md`) | `evap-box/check.sh` |
| `vortex-cloud` | ICE and IGLOO standalone against the exact solution | `vortex-cloud/compare.py` |

The results are reported in the docs (Verification & Validation). `make-vv-figures.py` redraws their figures from
`validation/jpl-mach-profiles.dat` (the three JPL runs' Mach profiles, frozen with `--freeze` from `check_jpl.sh`'s
runs) and vortex-cloud's reference figure.
