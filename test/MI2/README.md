# hydra-MI2 tests

`cases/` holds one small case per path along which mass, momentum or energy moves among MOSE (gas), IGLOO
(Lagrangian) and ICE (Eulerian). Each case is judged by its `check.py` (or `check.sh`), which lists its claims in its
header and prints one PASS/FAIL line per claim. `validation/` holds the cases compared against references.

```bash
test/MI2/run.sh [-x exe] [-s scratch] [-t threads] [case ...]   # all of cases/ but fpe
test/MI2/run.sh fpe                                              # builds an -fpe0 binary first (FPE_EXE: use one)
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
| `ice-burn` | ICE drops burn into the gas | mass, heat of reaction, energy against closed forms |
| `ice-burnout` | ICE drops burn out; what is left at d-burnout is stored and handed whole to the gas | the books of the removal |
| `ice-burnout-steady` | `ice-burnout` in pseudo-time on a nozzle | the converged field independent of ICE's step |
| `ice-al` | ICE aluminium burns, generates alumina in another ICE family | one ICE step against closed forms; birth state; the gas's species |
| `ice-igloo-burn` | ICE and IGLOO burning in one gas | the books per phase |
| `ch-gas-ice` | `[MI2-Channels]`: gas → ICE, born as new drops | ICE's gain; the gas's rate |
| `ch-gas-igloo` | `[MI2-Channels]`: gas → IGLOO, absorbed (lagged books) | the lag; steady absorption; the gas's books against IGLOO's report; every block the books equal IGLOO's own count (`channel-igloo`) |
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
| `cut-gas` | the gas alone on a cut-overlap mesh (boundary codes 105/106), a pressure pulse across the cut | the coupler's volume and the gas energy counted once, against the box and the one-block twin (merged pairs; a cut cell in no group); the energy conserved (a calorically perfect gas; the tabulated gas against its twin); no overset warning |
| `cut-ice` | ICE on a cut-overlap mesh: its frozen source (also on a box periodic in x around an interior owner), drops evaporating stage by stage, drops in ICE's retired cells, a gas -> ICE channel | what ICE hands the gas against the closed forms and the one-block twin; the momentum the gas gains; the balances close like the twin's; ICE's fold; the channel's rate |
| `cut-evap` | IGLOO on a cut-overlap mesh (gas-order 1): igloo-evap's drops evaporate in a closed box, a stream through the holder of a merged pair | igloo-evap's balances; the first sweep's sources and the starting energy against the one-block twin; IGLOO's cut-overlap counters lose no parcel |
| `cut-al` | igloo-al on a cut-overlap mesh: its box periodic in x around an interior owner (cut-ice/momentum's mesh and boundary files), the aluminium burns in IGLOO and its alumina is born in ICE, two streams born at the open centroids of cells that hold merged pairs (one whole, one cut); a guard leg, one strong stream in a pair whose holder is open by 0.9 % | igloo-al's closed forms (generated mass, species, momentum, energy, number, hand-off) with ICE's field counted once; a share of the alumina in merged pairs; IGLOO's counters lose no parcel; the reaction guard weighs the pair's steam and scales nothing |
| `cut-ch` | cut-al's deck with ch-gas-igloo's gas -> IGLOO channel, three streams in whole cells of merged pairs (one pair held by a cut cell), each path staying in its cell (a path that leaves its cell takes each cell's offer a sweep late: a stream born in a cut holder, whose residue drifts into the owner, is not used) | ch-gas-igloo's claims against the same deck without the channel; every block the books equal IGLOO's own count (`channel-igloo`); IGLOO absorbs the pairs' offer |
| `cut-refusals` | a cut-overlap mesh with MOSE's or ICE's grid levels, with IGLOO's gas-order 2, with a phase cut apart from the gas (ICE, IGLOO); a restart whose hand-off holds other cut cells; IGLOO and ICE together | the message, before any step; the restart that reads its own hand-off; IGLOO and ICE set up on the cut mesh, IGLOO's cut-overlap counters losing no parcel |
| `ice-bc` | ICE boundary types 301, 300 and 403; the population count | the drops leave at the 301 wall; 300 differs from it (300 reflects the drops, 301 lets them out); the prescribed inflow |
| `mass-flux-inlet` | the gas inflow handed to IGLOO at a 401 or 403 inlet, also before the first gas iteration | the report against g x area; IGLOO's injected flux |
| `inlet-face-velocity` | the gas velocity of the face handed to IGLOO (MOSE's `bc%u_face`): a grain of mode 2 before the first gas iteration, the same from a restart, a 404 with an angle | each parcel's first row against kV times the face state computed apart |
| `restart` | MOSE + ICE restarts (`newrun = false`), killed runs, IGLOO restarts | every value equal to the run in one go; the stops and their way out |
| `relax-restart` | IGLOO's under-relaxation across a MOSE restart (`relaxation = true`) | the gas field equal to the run in one go with the store read back; the first source taken whole without it, never ramped from zero |
| `fpe` | `igloo-evap` at gas-order 2 under `-fpe0` | no trap |

A variant case holds its own `input.ini` and links to its base's `INPUT/` and `MESH/`. A `check.sh` builds its decks
from other cases with the helpers of `checklib.sh`. A channel case is judged
against its base's run (with the channel minus without), so the base runs first. The checks share the readers of
`mi2check.py`. ATLAS writes the inputs: `regen_case.sh` regenerates them; `run_case.sh` runs one case in a scratch
directory.

## validation/

| Case | Against | Run |
|---|---|---|
| `JPL-Lagrangian-20micron`, `JPL-Eulerian-20micron`, `JPL-3solver-20micron` | the JPL nozzle, Chang et al. (`JPL_chang.dat`) | `check_jpl.sh` |
| `JPL-3solver-hot-2micron`, `JPL-3solver-hot-20micron` | alumina freezing in the hot nozzle, ICE against IGLOO | `JPL-3solver-hot-2micron/check.sh` |
| `evap-box` | an independent integration of the drop equations (`REFERENCE.md`) | `evap-box/check.sh` |
| `vortex-cloud` | ICE and IGLOO standalone against the exact solution | `vortex-cloud/compare.py` |

The results are reported in the docs (Verification & Validation). `make-vv-figures.py` redraws their figures from
`validation/jpl-mach-profiles.dat` (the three JPL runs' Mach profiles, frozen with `--freeze` from `check_jpl.sh`'s
runs) and vortex-cloud's reference figure.
