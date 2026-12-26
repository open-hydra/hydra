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
| IGLOO | igloo-exchange's parcels, one per cell centre, at 40 m/s along x (`make_blocks.py population`); `[IGLOO-Numerics] gas-order = 2` |

MOSE's partition puts block b on rank (b - 1) mod r: on 2 and 4 ranks every face between blocks is a face between
ranks, on 5 ranks one rank holds no block. Each parcel moves by more than 17.5 mm and less than 22.5 mm in the 200
steps (19.90 to 21.04 mm on the one-rank runs of the three legs below), so the parcels of the 4 cells along x of each
block nearest its downstream face cross a face between blocks: 320 of the 400 parcels.

## Claims (`check.sh <run-dir> <exe>`)

Three legs: gas order 2, gas order 1, and gas order 2 with the blocks' faces curved along y (`make_blocks.py wave
<case> 0.3 0.6`: every node's x moved by 0.3 dx sin(0.6 j)).

| claim | what |
|---|---|
| run | each run ends (`GAME OVER`, no `[ERROR]`) |
| rank | the runs on several ranks say so: MOSE's line `MPI partition: 4 blocks over <r> ranks` |
| handed | IGLOO handed at least 160 parcels (half of 320): `<a> + <b>` of its last line ` [IGLOO] block mode: parcels handed over <h> (stages <a>, events <b>, sweeps <c>)` |
| floor | F > 0: the floor of the one-rank run and its three twins at `[MOSE-Numerics] cfl` raised by k, 2k and 3k ulps (`make_blocks.py bump`; MOSE's step binds, so every step moves at round-off), k the first of 1, 16, 256 whose twin moves a resolved output (`rank_compare.py --measure`) |
| near | every file of `OUTPUT/` but IGLOO's, the `[MI2-report]` lines and the balances against one rank's under that floor (`test/MI2/rank_compare.py <r1> <r> 10 --floor <twin>,<twin>,<twin> --expect rank-files.txt`) |
| clock | the report's step lines equal one rank's as text |
| same | IGLOO's particle files and the population file (`OUTPUT/part-population.bin`, gathered by IGLOO, on copies named `popout.bin`) by IGLOO's rule (`tests/tools/rank_compare.py` of IGLOO: rows keyed by parcel ID, live slots by material, group and ID): bit for bit at gas orders 2 and 1, within 10 F of each column's scale on the curved faces |

`rank_compare.py --floor` tells the columns that hold round-off (those that move by more than 1e-3 of their own scale
in a twin: the y momentum of a flow along x, the closure of the energy balance on an isothermal box) from the resolved
ones (at most 1e-8 of it in every twin; a column in between fails): a resolved column must stay within 10 F of its
scale, a column of round-off within 10 times its largest difference over the twins (the leg-wide rule; a bound of each
column's own difference fails on correct code: the parcels' mass in flight of the report does not move in the twins
and moves 61 ulp on 2 ranks, `rank_compare.py`'s docstring). A NaN or an infinity on either side fails.

Bit for bit by construction (clock, same at gas orders 2 and 1): one parcel per cell and parcels that cross straight
faces between ranks, so every cell's deposits come from the parcels of one rank, summed in the order of one rank, and
IGLOO's sum over the ranks (in rank order) adds the other ranks' zeros. Not so: the report's parcel totals
(igloo-parcels), summed on each rank and then over the ranks, an association the rank count sets (near). On the curved
faces the population differs from one rank's at 1e-15 (measured; same within 10 F).

Not gated in hydra: the second partner layer (gated in IGLOO's suite by `mpi-partner-gas`, its curved deck). On these
decks no output reads it: the second layer poisoned (1000 times the density, 1e6 K) or handed from the first layer's
cells moves nothing (on the curved leg also with outlets for side faces, a variant not kept), while the first
layer poisoned fails 30 claims of the legs on ranks at gas order 2, straight and curved.

`IGLOO_TOOLS` names IGLOO's `tests/tools` (default: those of `src/lib/IGLOO`), numpy is needed for the population
file; `MI2_MPIEXEC` names the launcher (default `mpiexec`); one thread per rank.

## Inputs

`MESH/mesh.tec` and `input.ini` come from igloo-exchange's by `make_blocks.py mesh ... 4` and `make_blocks.py ini ... 4
400.0,450.0,400.0,450.0`, with `gas-order = 2` and the first comment block replaced by the deck's own line; the bc
files are ATLAS BCB's and ICB's for this mesh and INI (`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`; ICB's
`part-ic.tec` is not kept: IGLOO reads its population); `INPUT/part-population.txt` is `make_blocks.py population
<igloo-exchange's> 40.0`; the other files of `INPUT/` are igloo-exchange's.
