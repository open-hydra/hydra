# mpi-igloo

MOSE and a time-accurate IGLOO on 1, 2, 4 and 5 MPI ranks: an MPI build of `hydra-MI2` runs this deck on each rank
count. IGLOO takes MOSE's partition of the blocks (`set_block_owner`): each rank integrates the parcels in its own
blocks and hands a parcel over when it crosses a face between ranks; the coupler hands IGLOO the gas of the rank's own
blocks only, and at gas order 2 IGLOO computes each ghost value behind a face between ranks on the rank that owns the
block behind it and sends it.

| | |
|---|---|
| parent | `igloo-exchange` (its schedule, gas, IGLOO phase and coupling report) |
| cut | four blocks of 5 x 20 x 1 cells along x (`test/MI2/make_blocks.py mesh` and `ini`): connections (101) between the blocks, the periodic pair (201) on face 1 of block 1 and face 2 of block 4, symmetry planes elsewhere |
| gas | N2 at 101325 Pa, at rest; the blocks at 400 K, 450 K, 400 K and 450 K, so that the gas differs across every face between blocks |
| IGLOO | igloo-exchange's parcels, one per cell (`make_blocks.py population`, below); `[IGLOO-Numerics] gas-order = 2` |

The population: the rows of parcels alternately at +40 and -40 m/s along x; each parcel moved by 0.137 of the cell
toward the nearer face y = const and by 0.137 of the cell along its own motion, off the cells' centre lines (the lines
of the nodes of gas order 2's dual cells, where a parcel's cell is a tie); its numerical weight N times 1 + 0.3 sin(0.7
j + b), j the row (from 0), b the block of its column, so that no two rows and no two blocks hold alike parcels: a value
handed to another block or row is no longer the same value (the blocks swapped, or the rows of each block reversed, in
the fields of a run on 2 ranks: `near` fails on every leg, measured).

MOSE's partition puts block b on rank (b - 1) mod r: on 2 and 4 ranks every face between blocks is a face between
ranks, on 5 ranks one rank holds no block. Closed form of the crossings: a parcel lies 1.815 mm behind the face of its
cell it moves toward (0.5 - 0.137 of the 5 mm cell), so the cells of a row of a block lie 1.815, 6.815, 11.815, 16.815
and 21.815 mm from the face of the block it moves toward; a travel between 16.815 and 21.815 mm takes the parcels of 4
of the 5 cells of each row of a block across a face between blocks, the -x rows of block 1 through the periodic pair
into block 4: 320 of the 400 parcels. Measured on the one-rank runs of the four legs below: 19.53 to 20.94 mm in the
200 steps. The blocks are cut along x only: no face between ranks lies across y; at the end of the runs each parcel's
y lies within 1.1e-4 m of its start on the legs whose parcels move along x only (no parcel changes row), against the
1.815 mm to the face. The `wave` leg's parcels move at 4 m/s toward the nearer face y = const too: 360 of the 400 end
in another row (those of rows 1 to 18), and the 40 of the first and last rows reflect at the symmetry planes, which
meet the faces between ranks, and end in their own row (measured on one rank).

## Claims (`check.sh <run-dir> <exe>`)

Five legs: gas order 2, gas order 1, gas order 2 with the blocks' faces curved along y (`wave`: `make_blocks.py wave
<case> 0.3 0.6`, every node's x moved by 0.3 dx sin(0.6 j), and the parcels at v = 4 m/s toward the nearer face
y = const), that curved leg with outlets for the faces y = const and v = 0 (`side`, the deck of `side/`: with v the
first and last rows would leave through the outlets), and gas order 2 on the same cells cut into three blocks (`tee`:
`make_blocks.py tee <case> 7`, block 1 the half x < 0.05, blocks 2 and 3 the half x > 0.05, rows 1 to 7 and 8 to 20):
face 2 of block 1 meets blocks 2 and 3, and so does face 1 of block 1 through the periodic pair, a T junction where a
ghost node of one block takes the gas of a block that is not the one behind its face. MOSE's own partition (largest
blocks first, each on the least loaded rank) puts block 1 alone and blocks 2 and 3 together on 2 ranks, one block per
rank on 3: every face of block 1 with another block is a face between ranks. Closed form: a parcel crosses when it
lies within its travel of the face along x it moves toward, 4 cells of each row before each of the two faces
(x = 0.05 and the periodic pair), 160 of the 400.

| claim | what |
|---|---|
| run | each run ends (`GAME OVER`, no `[ERROR]`) |
| rank | the runs on several ranks say so: MOSE's line `MPI partition: 4 blocks over <r> ranks` (`tee`: 3 blocks) |
| cross | on one rank (`test/MI2/pop_cross.py`: parcel n is the n-th line of the population file, ID n, its start block the one whose box holds its x and y, its end block that of its live slot in the population file, its travel its x in the snapshot less its start along its motion, through the periodic pair): on the straight faces (gas orders 2 and 1) 320 parcels (`tee`: 160) end in another block than they started in and every travel lies between 16.815 and 21.815 mm, the closed form; on the curved faces (`wave`, `side`), whose faces between blocks move by up to 1.5 mm, the count |
| rows | on `wave`, parcels end in another row (by y and the first cell's height) and parcels reflect (a v of the other sign at the end), at least one of each |
| handed | IGLOO handed at least as many parcels as cross on one rank (every face between blocks is one between ranks on 2 and 4 ranks; on 5 ranks too, the fifth holding no block; on `tee` every face of block 1 on 2 and 3 ranks), each crossing one hand-over at least: `<a> + <b>` of its last line ` [IGLOO] block mode: parcels handed over <h> (stages <a>, events <b>, sweeps <c>)` |
| floor | F > 0: the floor of the one-rank run and its three twins at `[MOSE-Numerics] cfl` raised by k, 2k and 3k ulps (`make_blocks.py bump`; MOSE's step binds, so every step moves at round-off), k the first of 1, 16, 256 whose twin moves a resolved output (`rank_compare.py --measure`) |
| near | every file of `OUTPUT/` but IGLOO's, the `[MI2-report]` lines and the balances against one rank's under that floor (`test/MI2/rank_compare.py <r1> <r> 10 --floor <twin>,<twin>,<twin> --expect rank-files.txt --roundoff roundoff.txt --leg <leg>`) |
| clock | the report's step lines equal one rank's as text |
| disagree | the deck with the gas boundary file's 101 records of block 1 face 2 and block 2 face 1 made walls (`make_blocks.py disagree <case> 1:2,2:1`), IGLOO's file unchanged: at gas orders 2 and 1 the runs on 1 and 2 ranks end, the 2-rank run hands over at least the parcels that cross on one rank, every file of `OUTPUT/` but the population equal byte for byte, the report's step lines as text: IGLOO follows its own boundary file and MOSE its own, on any rank count |
| same | IGLOO's particle files and the population file (`OUTPUT/part-population.bin`, gathered by IGLOO, on copies named `popout.bin`) by IGLOO's rule (`tests/tools/rank_compare.py` of IGLOO: rows keyed by parcel ID, live slots by material, group and ID): bit for bit at gas orders 2 and 1, within 10 F of each column's scale on the curved faces (`wave`, `side`) |

`rank_compare.py --floor` tells the columns that hold round-off (those that move by more than 1e-3 of their own scale in
a twin: the closure of the energy balance on an isothermal box) from the resolved ones (at most 1e-8 of it in every
twin; a column in between fails): a resolved column must stay within 10 F of its scale, a column of round-off within 10
times its largest difference over the twins (the leg-wide rule; a bound of each column's own difference fails on correct
code: the parcels' mass in flight of the report does not move in the twins and moves 61 ulp on 2 ranks,
`rank_compare.py`'s docstring). A NaN or an infinity on either side fails. `roundoff.txt` names, leg by leg, the columns
that may hold round-off, each with its reason; one it does not name fails, and so does a spread of the floor differences
above 10 where it does not allow one.

Bit for bit (clock, same at gas orders 2 and 1) is measured, not proven: one parcel per cell, off the cells' centre
lines, so a cell's deposits come from the parcels of one rank, and IGLOO's sum over the ranks (in rank order) adds the
other ranks' zeros. Not so: the report's parcel totals (igloo-parcels), summed on each rank and then over the ranks, an
association the rank count sets (near). On the curved faces every file but the population's order is bit for bit too
in the runs (measured; same within 10 F there). On the centre lines it depends on the population: the parcels of
`make_blocks.py population` without options (every row at +40 m/s, on the cells' centre lines) on the curved faces
moved the gas from one rank's by up to 5.5e-13 of the scale of v on 2 and 4 ranks, while this deck's population with
its offsets removed (`--alternate --n 0.3,0.7,4`, on the centre lines) leaves every file but the population's order
bit for bit on 2 ranks (measured): the offsets keep every parcel off a tie, they are not shown necessary here.

The `side` leg: the outlets (406 for the gas, 400 for the parcels) on faces 3 and 4 of every block, and the first and
last rows of parcels moved toward those faces, weight IGLOO's ghost nodes at the ends of a face between ranks, which
behind a symmetry plane are mirrors and here are values another rank computes.

`IGLOO_TOOLS` names IGLOO's `tests/tools` (default: those of `src/lib/IGLOO`), numpy is needed for the population
file; `MI2_MPIEXEC` names the launcher (default `mpiexec`); one thread per rank.

## Inputs

`MESH/mesh.tec` and `input.ini` come from igloo-exchange's by `make_blocks.py mesh ... 4` and `make_blocks.py ini ... 4
400.0,450.0,400.0,450.0`, with `gas-order = 2` and the first comment block replaced by the deck's own line; the bc
files are ATLAS BCB's and ICB's for this mesh and INI (`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`; ICB's
`part-ic.tec` is not kept: IGLOO reads its population); `INPUT/part-population.txt` is `make_blocks.py population
<igloo-exchange's> 40.0 <dst> --alternate --dy 0.137 --dx 0.137 --n 0.3,0.7,4` (the `wave` leg adds `--v 4.0` to the
population it writes); the other files of `INPUT/` are igloo-exchange's. `side/input.ini` is `input.ini` with
`face3` and `face4` of every block `side` and the section `[side]` (`type = outlet`, `p = 101325.0`); `side/gas-bc.txt`
and `side/part-bc.txt` are ATLAS BCB's for it (`regen_case.sh <a copy of the case with side/input.ini> <scratch> BCB
--install`); the leg takes them in place of the case's.
