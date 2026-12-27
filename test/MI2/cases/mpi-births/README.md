# mpi-births

MOSE, ICE and a steady IGLOO with mass channels on 1, 2 and 4 MPI ranks (an MPI build of `hydra-MI2`): births into
IGLOO's phase, IGLOO's generated mass handed to ICE, and law channels that settle the cells of each rank's blocks.

| | |
|---|---|
| parent | `ch-gas-igloo` (`igloo-al`: liquid aluminium burning with the steam of the gas, the alumina it generates born in ICE's phase `partE`) |
| cut | four blocks of 5 cells along x (`test/MI2/make_blocks.py mesh` and `ini`): connections (101) between them, the periodic pair (201) on face 1 of block 1 and face 2 of block 4, the y pair of each block with itself |
| channels | `cond` (gas H2O to IGLOO's AL2O3(L), constant rate 1e-3) and `cond2` (the same at 5e-4), both born at `birth-d = 2e-6` m: births of IGLOO's phase in every cell of the gas |
| IGLOO | four streams, one per block (`[IGLOO-BC]` x = 0.0163, 0.0412, 0.0637, 0.0888 m), at 0.5 m/s |
| partition | MOSE's: block b on rank (b - 1) mod r (2 ranks: blocks 1 and 3 on rank 0, 2 and 4 on rank 1) |

The streams barely move: no parcel crosses a face between blocks; a stream starts on rank 0 (it has no injection
cell), so those of the blocks of other ranks are handed over once at time 0 (K = 1, C = 0).

## Legs (`check.sh <run-dir> <exe> [legs]`)

| leg | schedule |
|---|---|
| `births` | the deck as it is: six coupling steps of 50 MOSE iterations with IGLOO's sources, then one ICE step |
| `gen` | no channel: four sweeps on the frozen gas (`MOSE-iter = 0`), then two coupling steps of 3 MOSE iterations with IGLOO's last sources in force and IGLOO's generated alumina handed to ICE, ICE not stepped |
| `steady` | MOSE, ICE and IGLOO steady with `ch-steady`'s three channels `x1` (IGLOO to ICE, born), `x2` (ICE to IGLOO, relaxation) and `x3` (gas to ICE): seven sweeps on the frozen gas (MOSE and ICE not stepped; the channels settle after each sweep), three coupling steps of 20 MOSE and 5 ICE iterations with IGLOO not run (the channels whose mass IGLOO holds settle it), then six sweeps on the gas and ICE they left, both frozen (`x2` relaxes into IGLOO's parcels the alumina ICE took in). A channel with an IGLOO end makes the sweeps a fixed-point iteration (a sweep's books set IGLOO's rates in the next); a stream of another rank's block, handed over at time 0, runs one iteration behind, so the runs meet as the books converge: the leg compares the sweeps of converged books (the 7th, the 15th and 16th) and the files at the end |

## Claims

| claim | what |
|---|---|
| run, rank | each run ends, no `[ERROR]` and no `ABORT` in any rank's log; MOSE's partition line on several ranks |
| moved | `births`: `cond` and `cond2` moved mass on every run; `steady`: `x1`, `x2` and `x3` on every run (the report's `channel <name> moved` > 0 at some step) |
| births | `births` on 2 and 4 ranks: a line ` [IGLOO] block mode: births drained per pass (AL2O3(L)): ...` with births in two passes or more (a rank drains the births of its blocks pass by pass) |
| floor | `gen`, `steady`: F > 0 of the one-rank run and three twins at `[MOSE-Numerics] cfl` raised by k, 2k and 3k ulps, k the first of 1, 16, 256 that moves a resolved output |
| near | `gen`, `steady`: on 2 and 4 ranks every file of `OUTPUT/` but IGLOO's particle files (`steady`: and the grid files of sweeps 1 to 6 and 11 to 14), the report from step 3 on (`steady`: 15) and the balances, against one rank's under the floor (`test/MI2/rank_compare.py 10 --floor`, `roundoff.txt`; `steady`: `--resolved 1e-6`, and its own bound of 1e-5 for the one column a twin's adaptive steps move by more, material 1's parcels per volume in IGLOO's Eulerian field, 5.138e-6 of its scale), the channels' report lines among them |
| gen | the report's `igloo-gen-delivered` lines of steps 5 and 6 hold alumina (a step's line is printed before its header) |
| same | `steady`: IGLOO's particle files of the 7th sweep equal one rank's within 1e-10 of each column's scale (IGLOO's `tests/tools/rank_compare.py`; the born parcels' IDs among them); whether they are bit for bit, and those of the last sweep, on the gas MOSE moved, are measured and printed (their z velocity is round-off, which a tolerance times each column's scale cannot hold) |

`IGLOO_TOOLS` names IGLOO's `tests/tools`; `MI2_MPIEXEC` names the launcher (default `mpiexec`); one thread per rank.

## Inputs

`MESH/mesh.tec` is `make_blocks.py mesh <igloo-al's MESH/mesh.tec> 4`, `input.ini` is `make_blocks.py ini
<ch-gas-igloo's input.ini> 4` with `birth-d = 2e-6` on the channel `cond`, the channel `cond2` added and the streams'
x moved into the four blocks; the bc and ic files of `INPUT/` are ATLAS BCB's and ICB's for this mesh and INI
(`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`), the other files of `INPUT/` `igloo-al`'s.
