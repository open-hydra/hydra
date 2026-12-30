# mpi-steady

MOSE and a steady IGLOO on 1, 2 and 4 MPI ranks: an MPI build of `hydra-MI2` runs these decks on each rank count. A
steady sweep integrates each parcel from its injection to its end; on ranks a rank stops a parcel where it enters a
block of another rank and hands it over at the end of the sweep, so that the parcel goes on in the next sweep, one face
between ranks per sweep. K, the most hand-overs of one parcel, is the lag: on a gas that does not change, the sweeps
from the (K + 1)-th on are one rank's. After a change of the gas, or where hydra switches IGLOO's Eulerian field on, the
lag is C, the most faces between ranks one path crosses (a stream that starts in another rank's block is handed over
at time 0 too, and that parcel goes on from its injection state, which neither the gas nor the switch changes).

| | |
|---|---|
| parent | `mpi-igloo`'s mesh and gas, its four blocks of 5 x 20 x 1 cells along x (connections between them, the periodic pair on the outer faces, symmetry planes y and z) |
| gas | N2 at 101325 Pa and at rest, the blocks at 400 K and 450 K in turn, the density of row j of block b divided by 1 + 0.05 sin(0.9 j + b) at the same pressure (`make_blocks.py rowgas`): the temperature, hence the viscosity, varies by row and block |
| IGLOO | 400 injection streams of a steady IGLOO, one per cell (`make_blocks.py population`, then `streams`): the rows alternately at +40 and -40 m/s along x times 1 + 0.3 sin(1.3 j + b), each start moved by 0.137 of the cell off the cells' centre lines, the mass flow of each stream times 1 + 0.3 sin(0.7 j + b); Stokes drag and heat, `time-end = 5e-3`, `relative-tol = 1e-10`, a trajectory row at each cell crossing |
| partition | 2 ranks: the map `INPUT/gas-ranks-2.map` (blocks 1, 2 on rank 0, blocks 3, 4 on rank 1: two faces between ranks and one inside each rank); 4 ranks: block b on rank b - 1 |

Closed form of K and C (`test/MI2/steady_k.py`): each stream moves along x through the gas at rest by Stokes drag,
cell by cell along its row, its velocity decaying as exp(-t/tau) with tau = rho_p d^2 / (18 mu) and mu the viscosity of
the cell's temperature, until `time-end`; IGLOO integrates the streams first on rank 0. K = 2 and C = 1 on 2 ranks, K = 3
and C = 2 on 4 ranks; the one-rank trajectories give the same (each piece between two rows in the block of its
midpoint), and `steady_k.py` prints the smallest distance, in cells, from the stop of a parcel with K hand-overs to the
next face between ranks: 0.699 on 2 ranks, 0.205 on 4.

## Legs (`check.sh <run-dir> <exe> [legs]`)

| leg | schedule |
|---|---|
| `o1`, `o2` | the frozen gas (`MOSE-iter = 0`), gas order 1 and 2, IGLOO's sources, 6 sweeps |
| `eu2` | `hold`'s schedule with IGLOO's Eulerian coupling: in the cycle of MOSE alone MOSE takes IGLOO's last Eulerian field on ranks, and `near` compares the gas it leaves |
| `sw` | two IGLOO cycles of 5 sweeps on the frozen gas: hydra switches the Eulerian field on at the start of the second; `sw1`: the `hold` schedule with a last cycle of one sweep, on 4 ranks, measured and printed, not judged |
| `hold` | 5 sweeps on the frozen gas, MOSE alone for 2 coupling steps of 20 iterations (IGLOO's last sources in force), 5 sweeps on the gas MOSE left: gas order 2, IGLOO's ghost values across ranks computed again from the gas that moved |
| `cs2`, `ce2` | a channel (`channel/input.ini` on `mpi-injection`'s blocks and `igloo-injection`'s `injection.py deck`: a 403 gas inlet on face 1 of block 1, its mass flux times 1 + 0.3 sin(0.7 j + 1) in row j, an outlet on face 2 of block 4, IGLOO's parcels entering at a 401 inlet at half the gas speed): MOSE alone for 20 coupling steps of 100 iterations, then 6 sweeps on the gas it left, frozen, gas order 2, IGLOO's sources or its Eulerian coupling; every parcel crosses every face between blocks (K = 1 on 2 ranks, 3 on 4). Coupled, this channel does not settle (between steps 59 and 60 of 100 MOSE iterations each, the gas's density moved by 9.0e-3 of its scale, IGLOO's x force by 0.25) |
| `relax` | MOSE's under-relaxation of IGLOO's sources and its store (`OUTPUT/gas-igloo-relaxation.bin`, written by rank 0): 5 sweeps on the frozen gas, then 20 MOSE iterations, on 1 and 4 ranks; restarted for 4 sweeps on the gas it left and 20 MOSE iterations, the 4-rank store read on 2 ranks, and that restart with rank 1 in a copy without the store (its set-up only) |

## Claims

| claim | what |
|---|---|
| run, rank | each run ends (`GAME OVER`, no `[ERROR]`); MOSE's partition line on several ranks |
| depth | K and C of the closed form equal those of the one-rank trajectories; the run on ranks gives K as the most of one parcel on its hand-over line (a line without it fails), and its last trajectories' largest `segment` is C; each cycle holds its lag + 1 sweeps |
| witness | ` [IGLOO] block mode: parcels handed over <h> (stages <a>, events <b>, sweeps <c>)`: c > 0 and c = h |
| lag | the K-th sweep of the first cycle differs from one rank's (IGLOO's particle files, bit for bit); so does the C-th sweep of the cycle that switches the Eulerian field on; the C-th sweep of a cycle after MOSE moved the gas differs beyond 10 FP |
| floor | F > 0 of the one-rank run and three twins at the knob raised by k, 2k and 3k ulps (frozen legs: `[IGLOO-Numerics] relative-tol`, the step that binds; `hold`, `eu2`, `cs2`, `ce2`, `relax`: `[MOSE-Numerics] cfl`), k the first of 1, 16, 256 that moves a resolved output |
| floorp | after MOSE iterated (`hold`, `eu2`; measured and printed on `cs2`, `ce2`, where with no FP `same` asks bit for bit): FP, the largest move of the three twins' particle files against the one-rank run's, the difference over the column's largest magnitude (the scale of IGLOO's `--tol`; `test/MI2/sweeps.py pmove`), at most 1e-4 (above it: no FP) |
| same | from the sweep after the lag on, IGLOO's particle files equal one rank's by IGLOO's rule (IGLOO's `tests/tools/rank_compare.py`: rows keyed by parcel ID, the segments of a parcel joined): bit for bit while MOSE has not iterated, within 10 FP after |
| near | every file of `OUTPUT/` but IGLOO's particle files and the grid files of the lagging sweeps, and the report of the steps after them, against one rank's under the floor (`test/MI2/rank_compare.py 10 --floor` over the three twins, `roundoff.txt`, `--resolved 1e-6`); MOSE's residual history is left out where MOSE never iterates (its row 0 is then written from memory MOSE never set) |
| faces | the Eulerian field holds parcels in the cells on both sides of every face between blocks, so that `near` compares it there |
| store | `relax`: the store of 4 ranks against 1 rank's, every block held, within 10 F; the restart on 2 ranks reads it back (its message) and its fields and report match the 1-rank restart under the floor; with rank 1 in a copy without the store rank 0 warns in `run.log` that it goes without it, with rank 1's reason and number, no rank says that it goes on from it, and rank 1 warns the same (the warning twice over `run.log` and the `MI2-rank*.log` of both folders: rank 1's lines are in its `MI2-rank1.log` from gfortran or ifx `-assume noold_unit_star`, which hydra's build gives, in `run.log` from ifx without it); that run stops by itself within its 120 s, at IGLOO's first merge of its rank files (rank 1's are in its own folder) |

`--resolved 1e-6`: a twin flips accepts and rejects of IGLOO's adaptive steps, which moves its sources and its
Eulerian field by more than the 1e-8 of `rank_compare.py`'s default class of resolved columns (by up to 2.7e-8 of their
scale on this deck, measured). The particle files after MOSE iterated take their own floor FP: a twin moves the paths'
values at the cell crossings by about 1e-7 of their scale, the grid fields by 1e-8.

What is not bit-identical: IGLOO's grid fields on ranks sum each cell's deposits per rank, then over the ranks, so they
part from one rank's at the round-off of those sums; the particle files are one rank's bit for bit on a frozen gas.
After MOSE iterated, MOSE's field carries that round-off, and so do the paths that follow.

`IGLOO_TOOLS` names IGLOO's `tests/tools`; `MI2_MPIEXEC` names the launcher (default `mpiexec`); one thread per rank.

## Inputs

`MESH/` and the files of `INPUT/` are `mpi-igloo`'s but its population (the streams take its place) and two:
`INPUT/gas-ic.tec` is `make_blocks.py rowgas <case> 0.05,0.9` of `mpi-igloo`'s, and `INPUT/gas-ranks-2.map` is written
by hand. The streams of `[IGLOO-BC]` are `make_blocks.py streams`
of `make_blocks.py population <igloo-exchange's> 40.0 <dst> --alternate --dy 0.137 --dx 0.137 --n 0.3,0.7,4 --speed
0.3,1.3,4` with a mass flow of 1e-6 kg/s; `check.sh` writes them into each run's `input.ini`.
