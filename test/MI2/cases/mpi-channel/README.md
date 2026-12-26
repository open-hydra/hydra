# mpi-channel

A law channel on MPI ranks (an MPI build of `hydra-MI2`): `ch-gas-ice` cut into four blocks, on 1, 2, 4 and 5 ranks,
every output of 2, 4 and 5 ranks that of one rank byte for byte; and `ch-gas-ice` itself on two ranks, one of them
without a block, with several threads per rank.

| | |
|---|---|
| parent | `ch-gas-ice` (`ice-al` with a constant-rate channel from the gas's steam to ICE's liquid alumina, born as new drops, and a steady MOSE) |
| cut | four blocks of 5 x 20 x 1 cells along x (`test/MI2/make_blocks.py mesh` and `ini`): connections (101) between the blocks, the periodic pair (201) on face 1 of block 1 and face 2 of block 4, symmetry planes elsewhere |
| gas | the parent's steam and nitrogen at 101325 Pa, at rest; the blocks at 2791 K, 2841 K, 2791 K and 2841 K |
| ICE | in each block the parent's aluminium (family 1: loading 0.1 of the local gas density, 20 um, 1 m/s along x, at the gas temperature) and alumina (family 2, empty at the start: 1e-25 in every column) |

## Claims (`check.sh <run-dir> <exe>`)

| claim | what |
|---|---|
| run, rank, same | as `mpi-ice` (`rank_legs` of `test/MI2/checklib.sh`), on 1, 2, 4 and 5 ranks |
| idle | `ch-gas-ice` on 2 ranks (`MPI partition: 1 blocks over 2 ranks`: rank 1 holds no block), at 2 and 4 threads per rank, `MI2_IDLE_RUNS` runs each (default 3): every run ends. The channels cut what the gas gives once per iteration, in a `SINGLE` after a barrier that every thread reaches, also on a rank whose loops over the blocks have nothing to do |

`MI2_MPIEXEC` names the launcher (default `mpiexec`); one thread per rank in the first claims unless `OMP_NUM_THREADS`
is set.

## Inputs

`MESH/mesh.tec` and `input.ini` come from `ch-gas-ice`'s by `make_blocks.py mesh ... 4` and `make_blocks.py ini ... 4
2791.0,2841.0,2791.0,2841.0`. `INPUT/`: the bc and ic files are ATLAS BCB's and ICB's for this mesh and INI
(`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`), then `make_blocks.py ic-columns <case> <ice-al>` applies
`ice-al`'s `make_case.py` to every zone of `part-ic.tec`; the other files are `ice-al`'s (GPB reads the `[GPB-*]`
sections only, which the two decks share line for line). The same regeneration of `ice-al` itself, its `make_case.py`
included, gives its stored `gas-bc.txt`, `part-bc.txt`, `gas-ic.tec` and `part-ic.tec` byte for byte.
