# mpi-three

MOSE, ICE and a time-accurate IGLOO sharing each step on 1, 2 and 4 MPI ranks: an MPI build of `hydra-MI2` runs this
deck on each rank count. The step of the three is the least over the ranks of `1/dt = 1/(ICE's relaxation step) +
1/(IGLOO's offer)` (MI2's `Both_Step`); here it binds, and the drops' relaxation time differs between the 400 K and
the 450 K blocks, so ranks that held different blocks would take different steps without the reduction.

| | |
|---|---|
| parent | `three-exchange` (its schedule, gas, ICE phase `drop` and IGLOO phase `part`), cut as `mpi-ice` |
| cut | four blocks of 5 x 20 x 1 cells along x: `mpi-ice`'s mesh and gas, ICE's phase as `drop` |
| gas | N2 at 101325 Pa, at rest; the blocks at 400 K, 450 K, 400 K and 450 K |
| step | `[ICE-Numerics] tau-factor = 1e-3`: the coupled step at 1e-3 of the drops' relaxation time, far below MOSE's |
| IGLOO | three-exchange's parcels, one per cell, as `mpi-igloo`'s: the rows alternately at +40 and -40 m/s along x, each parcel moved by 0.137 of the cell toward the nearer face y = const and along its motion, N times 1 + 0.3 sin(0.7 j + b) (row j from 0, block b) |

Closed form of the crossings: a parcel lies 1.815 mm behind the face of its cell it moves toward, so a travel between
1.815 and 6.815 mm takes the parcels of the one cell of each row of a block nearest the face it moves toward across a
face between blocks: 80 of the 400 parcels (measured on one rank: 5.27 to 5.31 mm in the 200 steps).

## Claims (`check.sh <run-dir> <exe>`)

| claim | what |
|---|---|
| run, rank | as `mpi-igloo` |
| cross | on one rank, 80 parcels end in another block than they started in and every travel lies between 1.815 and 6.815 mm, the closed form (`test/MI2/pop_cross.py`, as `mpi-igloo`) |
| handed | IGLOO handed at least those 80 parcels on 2 and 4 ranks (every face between blocks is one between ranks there), as `mpi-igloo` |
| binds | every step of the one-rank run is below half the median step of the same run at `tau-factor = 1`, where MOSE's step binds |
| floor | F > 0: the floor of the one-rank run and its three twins at `tau-factor` raised by k, 2k and 3k ulps (the knob of the step that binds), k the first of 1, 16, 256 whose twin moves a resolved output |
| near | every file of `OUTPUT/` but IGLOO's, the `[MI2-report]` lines and the balances on 2 and 4 ranks against one rank's under that floor (`rank_compare.py 10 --floor` over the three twins, `rank-files.txt`, the round-off columns `roundoff.txt` names with their reasons) |
| clock | the report's step lines equal one rank's as text |
| same | IGLOO's particle files and the population file bit for bit, by IGLOO's rule (measured, not proven: the deck starts one parcel per cell, at gas order 1) |

Neither the blocks swapped (1 and 3, 2 and 4) nor the rows of each block reversed in the `.tec` files of a run on 2
ranks pass `near`: the deck has no symmetry that would hide a value handed to another block or row.

`IGLOO_TOOLS` and `MI2_MPIEXEC` as `mpi-igloo`.

## Inputs

`MESH/`, `INPUT/gas-*` and `INPUT/part-{bc.txt,coupling.txt,phase.txt,properties.dat}` are `mpi-ice`'s, its part files
copied again as ICE's `drop-*` (with its `part-ic.tec` as `drop-ic.tec`), as three-exchange's are ice-exchange's;
`INPUT/part-population.txt` is `make_blocks.py population <three-exchange's> 40.0 <dst> --alternate --dy 0.137 --dx
0.137 --n 0.3,0.7,4`; `input.ini` is `make_blocks.py ini <three-exchange's> 4 400.0,450.0,400.0,450.0` with `tau-factor
= 1e-3` added to `[ICE-Numerics]` and the first comment block replaced by the deck's own line.
