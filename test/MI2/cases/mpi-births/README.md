# mpi-births

MOSE, ICE and a steady IGLOO with mass channels on 1, 2 and 4 MPI ranks (an MPI build of `hydra-MI2`): births into
IGLOO's phase, IGLOO's generated mass handed to ICE, and law channels that settle the cells of each rank's blocks.

| | |
|---|---|
| parent | `ch-gas-igloo` (`igloo-al`: liquid aluminium burning with the steam of the gas, the alumina it generates born in ICE's phase `partE`) |
| cut | four blocks of 5 cells along x (`test/MI2/make_blocks.py mesh` and `ini`): connections (101) between them, the periodic pair (201) on face 1 of block 1 and face 2 of block 4, the y pair of each block with itself |
| channels | `cond` (gas H2O to IGLOO's AL2O3(L), constant rate 1e-3) and `cond2` (the same at 5e-4), both born at `birth-d = 2e-6` m: births of IGLOO's phase in every cell of the gas |
| IGLOO | four streams, one per block (`[IGLOO-BC]` x = 0.0163, 0.0412, 0.0637, 0.0888 m, y = 0.030685, 0.045685, 0.055685, 0.070685 m: 0.137 of a cell above a face, off the faces of the cells), at 0.5 m/s |
| partition | MOSE's: block b on rank (b - 1) mod r (2 ranks: blocks 1 and 3 on rank 0, 2 and 4 on rank 1) |

The streams barely move: no parcel crosses a face between blocks; a stream starts on rank 0 (it has no injection
cell), so those of the blocks of other ranks are handed over once at time 0 (K = 1, C = 0).

## Legs (`check.sh <run-dir> <exe> [legs]`)

| leg | schedule |
|---|---|
| `births` | the deck as it is: six coupling steps of 50 MOSE iterations with IGLOO's sources, then one ICE step |
| `gen` | no channel: four sweeps on the frozen gas (`MOSE-iter = 0`), then two coupling steps of 3 MOSE iterations with IGLOO's last sources in force and IGLOO's generated alumina handed to ICE, ICE not stepped |
| `steady` | MOSE, ICE and IGLOO steady with `ch-steady`'s three channels `x1` (IGLOO to ICE, born), `x2` (ICE to IGLOO, relaxation) and `x3` (gas to ICE): seven sweeps on the frozen gas (MOSE and ICE not stepped; the channels settle after each sweep), three coupling steps of 20 MOSE and 5 ICE iterations with IGLOO not run (the channels whose mass IGLOO holds settle it), then six sweeps on the gas and ICE they left, both frozen (`x2` relaxes into IGLOO's parcels the alumina ICE took in). A channel with an IGLOO end makes the sweeps a fixed-point iteration (a sweep's books set IGLOO's rates in the next); a stream of another rank's block, handed over at time 0, runs one iteration behind, so the runs meet as the books converge: the leg compares the sweeps of converged books (the 7th, the 15th and 16th) and the files at the end |
| `absorb` | steady, twelve sweeps on the frozen gas, the channels replaced by `h2abs` (the gas's H2 absorbed into IGLOO's alumina, relaxation k = 10, zero where the gas holds no H2): deck a, H2 = 0.01 of the steam in blocks 1 and 3 only (`make_blocks.py species`), on 1 and 2 ranks (the map `0 1 0 1`), the second rank holding blocks 2 and 4 offers nothing to absorb; deck b, H2 in every block, on 1 and 5 ranks, the fifth rank holding no block. On ranks a stream of another rank's block, handed over at each sweep's start, deposits a sweep late, its alumina is born a sweep late and the absorption it offers converges after (IGLOO shares the absorbed mass among a cell's parcels by what the material held there in the previous sweep): measured under gfortran, deck b's hydrogen moved at step 3 is a quarter of one rank's, 3.3e-4 off at step 4, 2.2e-14 at step 7, one rank's from step 8 on; deck a's one rank's from step 3 on |

## Claims

| claim | what |
|---|---|
| run, rank | each run ends, no `[ERROR]` and no `ABORT` in any rank's log; MOSE's partition line on several ranks |
| moved | `births`: `cond` and `cond2` moved mass on every run; `steady`: `x1`, `x2` and `x3` on every run (the report's `channel <name> moved` > 0 at some step) |
| births | `births` on 2 and 4 ranks: a line ` [IGLOO] block mode: births drained per pass (AL2O3(L)): ...` with births in two passes or more (a rank drains the births of its blocks pass by pass) |
| ids | `births` on 2 and 4 ranks: one rank's alumina parcels (IDs and parents), and each born parcel (parent 0) starts at one rank's position, diameter and mass, as text (`test/MI2/sweeps.py births`); the residues the streams leave when they burn out (parents 1 to 4) start where their stream ends, on a gas MOSE moves with sources that lag one sweep on ranks, so their states are not compared |
| floor | `gen`, `steady`: F > 0 of the one-rank run and three twins at `[MOSE-Numerics] cfl` raised by k, 2k and 3k ulps, k the first of 1, 16, 256 that moves a resolved output |
| near | `gen`, `steady`: on 2 and 4 ranks every file of `OUTPUT/` but IGLOO's particle files (`steady`: and the grid files of sweeps 1 to 6 and 11 to 14), the report from step 3 on (`steady`: 15) and the balances, against one rank's under the floor (`test/MI2/rank_compare.py 10 --floor`, `roundoff.txt`; `steady`: `--resolved 1e-6`, and its own bound of 1e-5 for three columns of material 1's Eulerian field, its parcels per volume, bulk density and y velocity: [below](#igloos-ode-tolerance-in-the-steady-leg)), the channels' report lines among them |
| gen | the report's `igloo-gen-delivered` lines of steps 5 and 6 hold alumina (a step's line is printed before its header) |
| same | `steady`: IGLOO's particle files of the 7th sweep equal one rank's within 1e-10 of each column's scale (IGLOO's `tests/tools/rank_compare.py`; the four streams and the residues they leave, IDs 1 to 4 of each material: no parcel is born in IGLOO in this leg); whether they are bit for bit, and those of the last sweep, on the gas MOSE moved, are measured and printed (their z velocity is round-off, which a tolerance times each column's scale cannot hold) |
| measured | `steady`: for each of material 1's three columns with their own bound, the twins' largest move, the ranks' distance and the bound (the `OWN` and `OWNCOL` lines of `rank_compare.py`) |
| absorb | each run ends within 120 s (no `[ERROR]`, no `ABORT`), the 5-rank run says 4 blocks over 5 ranks, the 2-rank run read its map, and deck a's blocks 2 and 4 hold no H2 while blocks 1 and 3 do; deck a on 2 ranks and deck b on 5: the books settled, the `[MI2-report]` lines of steps 10 and 11 alike as text on one rank and on the ranks (the last two whole steps: a step's channel lines print before the next step's header; else a failure of its own: the schedule is too short, or the books' last digits keep flipping, as they may under another compiler), then the lines of steps 11 and 12 one rank's as text (the first step from which they are is printed: 3 for deck a, 8 for deck b, measured under gfortran, not a bound), the hydrogen moved at step 12 is positive, and the last sweep's particle files are one rank's bit for bit (IGLOO's `tests/tools/rank_compare.py`); the leg compares no grid file |

`IGLOO_TOOLS` names IGLOO's `tests/tools`; `MI2_MPIEXEC` names the launcher (default `mpiexec`); one thread per rank.

## Inputs

`MESH/mesh.tec` is `make_blocks.py mesh <igloo-al's MESH/mesh.tec> 4`, `input.ini` is `make_blocks.py ini
<ch-gas-igloo's input.ini> 4` with `birth-d = 2e-6` on the channel `cond`, the channel `cond2` added and the streams'
x moved into the four blocks and y off the faces of the cells; the bc and ic files of `INPUT/` are ATLAS BCB's and ICB's for this mesh and INI
(`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`), the other files of `INPUT/` `igloo-al`'s.

## IGLOO's ODE tolerance in the steady leg

On the gas MOSE moved, a twin flips accepts and rejects of IGLOO's adaptive steps, whose size the ODE tolerance sets:
the report's IGLOO columns move with it, and so does the spread of the three twins' moves. The leg
runs at `[IGLOO-Numerics] relative-tol = absolute-tol = 1e-14`. The largest move a twin makes, of the column's scale,
of material 1's Eulerian columns (the files of the run's end and of the 15th sweep, every block: 8 columns of each
name) and of two report columns from step 15 on; in brackets the spread, the largest over those columns of the ratio
of the largest to the smallest of the three twins' moves (measured under gfortran with Open MPI; the Intel compilers
not measured):

| tolerance | n_p | rho_p | u_p | v_p | `igloo-to-gas` #3 | `igloo-gen-rate` #4 |
|---|---|---|---|---|---|---|
| 1e-10 (the default) | 5.310e-6 (348) | 3.510e-6 (352) | 6.242e-7 (98.9) | 4.592e-6 (141) | 2.475e-5 (4.31) | 3.178e-5 (4.33) |
| 1e-12 | 5.008e-6 (7.17) | 3.317e-6 (7.17) | 6.705e-7 (3.24) | 3.138e-6 (2.92) | 8.644e-7 (3) | 1.125e-6 (3.02) |
| 1e-14 | 1.799e-6 (2.17) | 1.191e-6 (2.17) | 1.397e-7 (2.36) | 9.769e-7 (4.01) | 6.509e-8 (7.82) | 9.796e-8 (34.2) |

At 1e-14 material 1's parcels per volume and bulk density move by more than the resolved 1e-6: material 1 is the four
streams' aluminium, one parcel each, which burns out in the cell where it starts (a residue left at burnout), and the
largest move of both columns is in the cell of block 4 where its stream ends, the next ones in the cells beside it
(the mollification spreads it). Its y velocity moves by 9.769e-7, in cells where no stream ends (cell 1,1 of blocks
1 and 3, cell 1,11 of block 1, where it is 3.2 % of its scale): that residual is not attributed. The three columns
get their own bound of 1e-5 in `roundoff.txt`.
