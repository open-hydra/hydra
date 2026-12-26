# mpi-igloo

MOSE and a time-accurate IGLOO on 1, 2, 4 and 5 MPI ranks: an MPI build of `hydra-MI2` runs this deck on each rank
count. IGLOO takes MOSE's partition of the blocks (`set_block_owner`): each rank integrates the parcels in its own
blocks and hands a parcel over when it crosses a face between ranks; the coupler hands IGLOO the gas of the rank's own
blocks and, at gas order 2, the two layers of cells behind each face between ranks from MOSE's ghosts
(`set_partner_face`).

| | |
|---|---|
| parent | `igloo-exchange` (its schedule, gas, IGLOO phase and coupling report) |
| cut | four blocks of 5 x 20 x 1 cells along x (`test/MI2/make_blocks.py mesh` and `ini`): connections (101) between the blocks, the periodic pair (201) on face 1 of block 1 and face 2 of block 4, symmetry planes elsewhere |
| gas | N2 at 101325 Pa, at rest; the blocks at 400 K, 450 K, 400 K and 450 K, so that the gas differs across every face between blocks |
| IGLOO | igloo-exchange's parcels, one per cell, at 40 m/s along x, each row moved by 0.137 of the cell along y toward the nearer face y = const (`make_blocks.py population ... 40.0 0.137`): off the rows' centre lines, the lines of the nodes of gas order 2's dual cells; `[IGLOO-Numerics] gas-order = 2` |

MOSE's partition puts block b on rank (b - 1) mod r: on 2 and 4 ranks every face between blocks is a face between
ranks, on 5 ranks one rank holds no block. Each parcel moves by more than 17.5 mm and less than 22.5 mm in the 200
steps (19.90 to 21.04 mm on the one-rank runs of the three legs below), so the parcels of the 4 cells along x of each
block nearest its downstream face cross a face between blocks: 320 of the 400 parcels. The blocks are cut along x only:
no face between ranks lies across y; at the end of the runs each parcel's y lies within 4.4e-5 m of its start
(measured on every leg), against the offset's 6.85e-4 m.

## Claims (`check.sh <run-dir> <exe>`)

Four legs: gas order 2, gas order 1, gas order 2 with the blocks' faces curved along y (`make_blocks.py wave
<case> 0.3 0.6`: every node's x moved by 0.3 dx sin(0.6 j)), and that curved leg with outlets for the faces y = const
(`side`, the deck of `side/`).

| claim | what |
|---|---|
| run | each run ends (`GAME OVER`, no `[ERROR]`) |
| rank | the runs on several ranks say so: MOSE's line `MPI partition: 4 blocks over <r> ranks` |
| cross | on one rank, 320 parcels end in another block than they started in, the closed form: parcel n (the n-th line of the population file, ID n) starts in block (n - 1) mod 20 // 5 + 1, its live slot in the population file names its end block |
| handed | IGLOO handed at least 320 parcels (every face between blocks is one between ranks on 2 and 4 ranks; on 5 ranks too, the fifth holding no block), each crossing one hand-over at least: `<a> + <b>` of its last line ` [IGLOO] block mode: parcels handed over <h> (stages <a>, events <b>, sweeps <c>)` |
| floor | F > 0: the floor of the one-rank run and its three twins at `[MOSE-Numerics] cfl` raised by k, 2k and 3k ulps (`make_blocks.py bump`; MOSE's step binds, so every step moves at round-off), k the first of 1, 16, 256 whose twin moves a resolved output (`rank_compare.py --measure`) |
| near | every file of `OUTPUT/` but IGLOO's, the `[MI2-report]` lines and the balances against one rank's under that floor (`test/MI2/rank_compare.py <r1> <r> 10 --floor <twin>,<twin>,<twin> --expect rank-files.txt --roundoff roundoff.txt --leg <leg>`) |
| clock | the report's step lines equal one rank's as text |
| same | IGLOO's particle files and the population file (`OUTPUT/part-population.bin`, gathered by IGLOO, on copies named `popout.bin`) by IGLOO's rule (`tests/tools/rank_compare.py` of IGLOO: rows keyed by parcel ID, live slots by material, group and ID): bit for bit at gas orders 2 and 1, within 10 F of each column's scale on the curved faces (`wave`, `side`) |

`rank_compare.py --floor` tells the columns that hold round-off (those that move by more than 1e-3 of their own scale
in a twin: the y momentum of a flow along x, the closure of the energy balance on an isothermal box) from the resolved
ones (at most 1e-8 of it in every twin; a column in between fails): a resolved column must stay within 10 F of its
scale, a column of round-off within 10 times its largest difference over the twins (the leg-wide rule; a bound of each
column's own difference fails on correct code: the parcels' mass in flight of the report does not move in the twins
and moves 61 ulp on 2 ranks, `rank_compare.py`'s docstring). A NaN or an infinity on either side fails. `roundoff.txt` names, leg by leg, the columns that may hold round-off, each
with its reason; one it does not name fails, and so does a spread of the floor differences above 10 where it does not
allow one.

Bit for bit (clock, same at gas orders 2 and 1) is measured, not proven: one parcel per cell, off the rows' centre
lines, so a cell's deposits come from the parcels of one rank, and IGLOO's sum over the ranks (in rank order) adds the
other ranks' zeros. Not so: the report's parcel totals (igloo-parcels), summed on each rank and then over the ranks, an
association the rank count sets (near). On the curved faces every file but the population's order is bit for bit too
in the runs (measured; same within 10 F there); with the parcels on the rows' centre lines (the population of an
earlier version of this deck) the gas there differed from one rank's by up to 5.5e-13 of the scale of v on 2 and 4
ranks, the one factor changed.

The second partner layer: IGLOO's ghost nodes at the ends of a face between ranks, where it meets a face y = const that
is no mirror, take the second of the two layers of cells behind the face (` [IGLOO] gas-order-2 dual ring: 12 edge ghost
nodes from the partner blocks`); behind a symmetry plane mirror ghosts replace them. The `side` leg reads them: the
outlets (406 for the gas, 400 for the parcels) on faces 3 and 4 of every block, and the first and last rows of parcels,
moved toward those faces, weight those nodes. There the second layer poisoned (1000 times the density, 1e6 K) or handed
from the first layer's cells fails claims of the leg on ranks. On the symmetry decks of the other legs it moves nothing
(nor on `side` with the parcels on the rows' centre lines, which weight those nodes 0); the first layer poisoned fails
claims of every leg on ranks at gas order 2.

`IGLOO_TOOLS` names IGLOO's `tests/tools` (default: those of `src/lib/IGLOO`), numpy is needed for the population
file; `MI2_MPIEXEC` names the launcher (default `mpiexec`); one thread per rank.

## Inputs

`MESH/mesh.tec` and `input.ini` come from igloo-exchange's by `make_blocks.py mesh ... 4` and `make_blocks.py ini ... 4
400.0,450.0,400.0,450.0`, with `gas-order = 2` and the first comment block replaced by the deck's own line; the bc
files are ATLAS BCB's and ICB's for this mesh and INI (`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`; ICB's
`part-ic.tec` is not kept: IGLOO reads its population); `INPUT/part-population.txt` is `make_blocks.py population
<igloo-exchange's> 40.0 0.137`; the other files of `INPUT/` are igloo-exchange's. `side/input.ini` is `input.ini` with
`face3` and `face4` of every block `side` and the section `[side]` (`type = outlet`, `p = 101325.0`); `side/gas-bc.txt`
and `side/part-bc.txt` are ATLAS BCB's for it (`regen_case.sh <a copy of the case with side/input.ini> <scratch> BCB
--install`); the leg takes them in place of the case's.
