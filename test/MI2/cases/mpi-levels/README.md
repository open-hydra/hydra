# mpi-levels

MOSE alone starting on its coarse grid on MPI ranks (an MPI build of `hydra-MI2`): the run on 2 ranks, each with one
block, must be that of one rank byte for byte, with the coupling report and without it. With ICE or a steady IGLOO,
grid levels on several ranks are refused.

| | |
|---|---|
| parent | `ice-exchange`, made steady (`[HYDRA-Parameters]` and `[MOSE-Numerics]` `time-accurate = false`) and without ICE iterations: the ICE phase is unused |
| cut | two blocks of 10 x 20 x 1 cells along x (`test/MI2/make_blocks.py mesh` and `ini`): connections (101) between them, the periodic pair (201) on face 1 of block 1 and face 2 of block 2 |
| gas | N2 at rest, block 1 at 121590 Pa and 400 K, block 2 at 101325 Pa and 450 K: the gas moves across both faces between the blocks |
| levels | `[MOSE-Multigrid] levels = 2`, `level2-iter = 300`: 4 coupling steps of 200 MOSE iterations, the first 300 iterations on the coarse level (5 x 10 cells per block), then the finest grid |

## Claims (`check.sh <run-dir> <exe>`)

| claim | what |
|---|---|
| run, rank, same | as `mpi-ice` (`rank_legs` of `test/MI2/checklib.sh`) on 1 and 2 ranks, with the coupling report (`rep-`, the files and parts of `rank-files.txt`) and with `[MI2-Coupling] report = false` (`norep-`, those of `rank-files-norep.txt`: no report lines) |
| ice | with ICE (`N-coupling = 1 4`, `MOSE-iter = 0 200`, `ICE-iter = 1 0`: one ICE step, then MOSE alone on the coarse level) the run on 2 ranks is refused after MOSE's set-up (`levels > 1 with ICE or IGLOO on more than one MPI rank`), and on 1 rank it ends |
| igloo | the same with a steady IGLOO in place of ICE (the `[ICE-*]` sections removed; `[IGLOO-BC]` two streams of the phase `part` at +10 and -10 m/s; `IGLOO-coupling = sources none`: one sweep, then MOSE alone on the coarse level): refused on 2 ranks, ends on 1 |

`MI2_MPIEXEC` names the launcher (default `mpiexec`); one thread per rank unless `OMP_NUM_THREADS` is set.

## Inputs

`MESH/mesh.tec` and `input.ini` come from `ice-exchange`'s by `make_blocks.py mesh ... 2` and `make_blocks.py ini ... 2
400.0,450.0`, with `[ICB-Block1] p = 121590.0` and `[ATLAS-Parameters] MG-levels = 2`. `INPUT/`: the bc files of both
levels (`*-bc.txt`, `*-bc2.txt`) and the ic files are ATLAS BCB's and ICB's for this mesh and INI
(`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`), then `make_blocks.py ic-columns <case> <ice-exchange>`;
the other files are `ice-exchange`'s (GPB reads the `[GPB-*]` sections only, which the two decks share line for line).
