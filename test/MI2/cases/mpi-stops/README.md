# mpi-stops

The refusals, the stops and the readings that every MPI rank must take together, on 2 ranks (an MPI build of
`hydra-MI2`), on `mpi-ice`'s deck unless said. A refusal or a stop ends every rank with its message and an exit code
that is neither 0 nor the time limit's 124: a rank left waiting for the others would reach the limit.

| claim | what |
|---|---|
| igloo | `igloo-exchange` (IGLOO) on 2 ranks is refused at set-up: IGLOO runs on one rank only |
| abort | `OUTPUT/part-coupling.tec.part` made a folder: rank 0 cannot write ICE's hand-off and stops alone (`MI2_Abort`), and `MPI_ABORT` ends the other rank (the launcher's line, Open MPI's or Intel MPI's) |
| setup | rank 0 runs in one folder, rank 1 in another whose `input.ini` holds an allowed key MI2 refuses (`[HYDRA-Multigrid] cycle = v`): both ranks say that they did not read the same `input.ini`, rank 0 on the console, rank 1 in its `MI2-rank1.log` |
| reread | the same two folders, their files equal at the start, `input.ini` read again at every coupling step (`ini-diter = 1`); after cycle 2's fifth report rank 1's file loses its `N-coupling` line (a required key): rank 0 reads the file and every rank parses its text, so the run ends, and its `OUTPUT/` and report equal those of the run in one folder |
| handoff | `mpi-ice` on 2 ranks leaves ICE's hand-off (`OUTPUT/part-coupling.tec`); restarted from it (`newrun = false` for MOSE and ICE) on 2 ranks every rank reads it back, and `OUTPUT/` and the report equal those of the restart on 1 rank; restarted with rank 1 in a copy without the hand-off, every rank goes without it with rank 1's reason and number, and, ICE iterating in a time-accurate cycle, every rank stops |

`check.sh <run-dir> <exe>`; `MI2_MPIEXEC` names the launcher (default `mpiexec`), `RUN_TIMEOUT` the time limit of a
run (default 300 s); one thread per rank. Two folders are run as one job with the launcher's colon syntax
(`mpiexec -n 1 <exe> : -n 1 bash -c 'cd <b> && exec <exe>'`).
