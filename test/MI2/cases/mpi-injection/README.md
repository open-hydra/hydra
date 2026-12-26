# mpi-injection

A time-accurate IGLOO's inlet faces on 1, 2 and 4 MPI ranks: an MPI build of `hydra-MI2` runs igloo-injection's
channel cut into four blocks, its 20 inlet sites on face 1 of block 1, on a rank that is not rank 0. The rank that owns
a site places its releases, the coupler hands each rank the inlet records of its own blocks, and the population file
(layout 4: the sites' state after the slots) is gathered by IGLOO and written by rank 0.

| | |
|---|---|
| parent | `igloo-exchange` cut into four blocks of 5 x 20 x 1 cells along x, every block at its 400 K |
| deck | each run takes `igloo-injection`'s `input.ini` and channel (`../igloo-injection/injection.py deck`: the gas uniform at 150 m/s, the 403 gas inlet and IGLOO's 401 inlet on face 1 of block 1, the 400 outlets on face 2 of block 4) |
| layouts | 1 rank; 2 ranks with the decomposition map `1 0 1 0` (`[MOSE-IO] decomposition-map`, blocks 1 to 4); 4 ranks with `3 2 1 0`: every face between blocks is a face between ranks and rank 0 holds no site |
| across | `ycut/`: igloo-exchange cut along y into two blocks of 20 x 10 x 1 cells, each from inlet to outlet, on 2 ranks by MOSE's rule (block 1 on rank 0, block 2 on rank 1): the inlet face on both ranks, 10 sites each |
| not gated | sites one cell from a face between ranks along x (the inlet's block is 5 cells long); the exits of two ranks in one step only on the across leg (on the other layouts every exit leaves through block 4) |

Closed forms, the train (500 steps): 124 releases a site, the first at step 5, then every 4 steps; 1420 exits; 5860
crossings of the faces between blocks (3 for each exit, and those of the 1060 parcels in flight at the end).

## Claims (`check.sh <run-dir> <exe>`)

| claim | what |
|---|---|
| run, rank | as `mpi-igloo`; on 2 and 4 ranks also MOSE's line `MPI partition read from INPUT/gas-ranks-<r>.map` |
| train, slip | igloo-injection's own claims on every layout (`injection.py train`, `slip`: releases, masses, IDs, exits and books against their closed forms) |
| handed | IGLOO handed at least 2930 parcels on the train (half of 5860), 960 on the slip leg |
| floor | F > 0: the floor of the one-rank run and its six twins at `[MOSE-Numerics] cfl` raised by k, 2k, ... 6k ulps (six: over three twins the closures of the balances moved by up to 45 times more in one twin than in another), over the records, the report, the population (`injection.py twin --measure --pop`) and the other files (`rank_compare.py --measure`) |
| same | on 2 and 4 ranks against one rank (`injection.py twin <one> <run> 10 --floor <twin>,... --pop`): the IDs of the release and exit records and of the population's live slots, X Y Z d_p m_p of each release, the bc of each exit, each slot's cell and random state equal; every other value under the floor (the leg-wide rule of `rank_compare.py`; a NaN or an infinity fails) |
| near | the text files of `OUTPUT/`, the `[MI2-report]` lines and the balances under the floor (`rank_compare.py 10 --floor`, `rank-files.txt`) |
| restart | 250 steps on 2 ranks, then 250 from their files on 4 ranks: IGLOO reads its population back; `same` against one rank's run in one go under the train's floor; `near` against the same two runs on one rank under the floor of those and their six twins |
| slip | `kV = 2`, 250 steps: the face state the coupler hands moves with the gas, so a release on the sites' rank starts at kV times the face state of its step only if that rank received it (on the uniform train IGLOO's set-up seed equals it) |
| across | `kV = 2`, 250 steps on 1 and 2 ranks: `injection.py slip` on each; no parcel handed over (IGLOO prints no hand-over count); at every step the inflow handed IGLOO, the count of its face records (`igloo-inlet-mdot`) and the released and pending mass (`igloo-injected`) equal one rank's as text, each on its own line; the clock as text; the release and exit records and the population's live slots equal field by field, matched by ID (`injection.py by-id`); every file of `OUTPUT/` byte for byte but the population and the snapshot (in slot order, which the ranks change); every `[MI2-report]` line but `igloo-parcels` as text; then the train (`kV = 1`, 500 steps) on 1 and 2 ranks, `injection.py train` on each (the IDs in site order over both blocks' sites) |

The clock of this deck moves by an ulp between rank counts after a few hundred steps: parcels share cells and their
deposits are summed in another order on ranks. The across leg is bit for bit by construction: each parcel stays in the
row of its site, so a cell's deposits come from one rank's parcels, IGLOO's sum over the ranks (in rank order) adds
the other rank's zeros, the coupler chains the handed inflow over the blocks in block order and sums the record
counts, and IGLOO's books of the releases gather every site's columns and add them in site order on every rank;
the exits of both ranks in a step are merged in parcel order. Not so: IGLOO's parcel totals of the report
(`igloo-parcels`), summed on each rank and then over the ranks. IGLOO's own tool keys its rows by (ID, time); `injection.py twin`
keys them by ID. `MI2_MPIEXEC` as `mpi-igloo`.

## Inputs

`MESH/mesh.tec` and the bc files as `mpi-igloo`'s, from igloo-exchange's mesh by `make_blocks.py mesh ... 4` and
`make_blocks.py ini ... 4` (every block at igloo-exchange's 400 K) with ATLAS BCB and ICB; the other files of `INPUT/`
are igloo-exchange's. `check.sh` replaces `input.ini` by igloo-injection's and writes the two maps. `ycut/` is made the
same way along y: `make_blocks.py mesh <igloo-exchange's mesh> 2 <ycut's> j` and `make_blocks.py ini <igloo-exchange's
input.ini> 2 <ycut's> j` (faces 3 and 4 between the blocks connections, each block periodic on its own faces 1 and 2),
ATLAS BCB and ICB (`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`; ICB's `part-ic.tec` is not kept), the
first comment block replaced by the deck's own line, the other files of `INPUT/` igloo-exchange's; `check.sh` replaces
its `input.ini` too and runs it without a map (MOSE's own partition).
