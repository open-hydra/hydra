# mpi-ice

MOSE and ICE on 1, 2, 4 and 5 MPI ranks: an MPI build of `hydra-MI2` runs this deck on each rank count, and every
output of 2, 4 and 5 ranks must be that of one rank byte for byte. MOSE and ICE do not depend on the rank count, and the
coupler's sums over the blocks run in block order, so the bound is zero: any difference is a defect.

| | |
|---|---|
| parent | `ice-exchange` (its schedule, gas, ICE phase and coupling report, `[MI2-Coupling] report = true`) |
| cut | four blocks of 5 x 20 x 1 cells along x (`test/MI2/make_blocks.py mesh` and `ini`): connections (101) between the blocks, the periodic pair (201) on face 1 of block 1 and face 2 of block 4, symmetry planes elsewhere |
| gas | N2 at 101325 Pa, at rest; the blocks at 400 K, 450 K, 400 K and 450 K, so that the gas differs across every face between blocks |
| ICE | in each block ice-exchange's phase: loading 0.3 of the local gas density, 20 um, 1 m/s along x, 0.75 of the local gas temperature |

The coupling report calls the coupler's sums over the blocks at every coupling step (what ICE hands the gas, the gas
inventories), so a sum taken in another order, or a block read on a rank that does not own it, shows in the
`[MI2-report]` lines.

## Claims (`check.sh <run-dir> <exe>`)

| claim | what |
|---|---|
| run | each run ends (`GAME OVER`, no `[ERROR]`) |
| rank | the runs on 2, 4 and 5 ranks say so: MOSE's line `MPI partition: 4 blocks over <r> ranks` (a serial binary under `mpiexec` decomposes nothing); on 5 ranks one rank holds no block |
| same | every file of `OUTPUT/` and every `[MI2-report]` line on 2, 4 and 5 ranks equal those on one rank byte for byte (`test/MI2/rank_compare.py <r1> <r> 0 --expect rank-files.txt`: the report lines as text; each file and part of `run.log` that `rank-files.txt` names must be there, and nothing else) |
| map | on 2 ranks MOSE's partition (each block in turn, the largest first, to the least loaded rank, the lowest on a tie) puts blocks 1 and 3 on one rank and 2 and 4 on the other, so every face between blocks crosses ranks: the halo line counts 80 connection faces (four faces of 20 cells) |
| mean | run, rank and same on 1, 2 and 4 ranks for the deck with two ICE steps in cycle 1 (`ICE-iter = 2 0`, the schedule line says `ICE 2`): each block's source of the cycle is the mean of its steps over ICE's time, which the gas keeps through cycle 2 |

`check.sh` uses `rank_legs` of `test/MI2/checklib.sh`. `MI2_MPIEXEC` names the launcher (default `mpiexec`); one thread
per rank unless `OMP_NUM_THREADS` is set.

## Inputs

`MESH/mesh.tec` and `input.ini` come from ice-exchange's by `make_blocks.py mesh ... 4` and `make_blocks.py ini ... 4
400.0,450.0,400.0,450.0`. `INPUT/`: the bc and ic files are ATLAS BCB's and ICB's for this mesh and INI
(`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`), then `make_blocks.py ic-columns <case> <ice-exchange>`
applies ice-exchange's `make_case.py` to every zone of `part-ic.tec`; the phase, thermo, transport, composition,
property and coupling files are ice-exchange's, which is exact: GPB reads the `[GPB-*]` sections only, the two decks
share them line for line, and GPB run on either deck's `input.ini` writes the same seven files byte for byte.
