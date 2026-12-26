# mpi-shared

MOSE and ICE sharing each time step on 1, 2, 4 and 5 MPI ranks (an MPI build of `hydra-MI2`): every output of 2, 4 and
5 ranks must be that of one rank byte for byte, as in `mpi-ice`.

| | |
|---|---|
| deck | built by `check.sh` in `<run-dir>/deck`: `mpi-ice`'s mesh and its boundary and initial files (four blocks at 400 K and 450 K in turn), `ice-burnout`'s `input.ini` and its phase, coupling and property files; the gas files of the two cases are the same (checked) |
| schedule | `shared-step`'s burnout leg: one cycle, one MOSE iteration and one ICE step per coupling step, the step shared, to 6 ms; ICE's step at most 10 us |
| physics | ICE's drops burn (Beckstead) and burn out: what is left of them at `d-burnout` is stored and handed to the gas |

## Claims (`check.sh <run-dir> <exe>`)

`run`, `rank` and `same` of `mpi-ice` (`rank_legs` of `test/MI2/checklib.sh`) on 1, 2, 4 and 5 ranks: each run ends,
each run on several ranks prints MOSE's partition of the four blocks over its ranks, and every file of `OUTPUT/`,
every `[MI2-report]` line and the balances of the run (the gas's mass, energy and mean temperature at the end, sums
over the blocks) equal those of one rank; `rank-files.txt` names the files and parts compared. The comparison's
`TAGS` line names the report labels the deck moves.

`MI2_MPIEXEC` names the launcher (default `mpiexec`); one thread per rank unless `OMP_NUM_THREADS` is set.
