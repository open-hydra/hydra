# mpi-stops

The refusals, the stops and the readings that every MPI rank must take together, on 2 ranks (an MPI build of
`hydra-MI2`), on `mpi-ice`'s deck unless said. A refusal or a stop ends every rank with its message and an exit code
that is neither 0 nor the time limit's 124: a rank left waiting for the others would reach the limit.

| claim | what |
|---|---|
| igloo | `igloo-burn` (a steady IGLOO) on 2 ranks is refused after IGLOO's set-up: a steady IGLOO runs on one rank only (a time-accurate one runs on the blocks of each rank); no rank reaches IGLOO's own refusal of a steady sweep in block mode, the one stop that also rejects this input, later |
| abort | `OUTPUT/part-coupling.tec.part` made a folder: rank 0 cannot write ICE's hand-off and stops alone (`MI2_Abort`), and `MPI_ABORT` ends the other rank (the launcher's line, Open MPI's or Intel MPI's) |
| setup | rank 0 runs in one folder, rank 1 in another whose `input.ini` holds an allowed key MI2 refuses (`[HYDRA-Multigrid] cycle = v`): both ranks say that they did not read the same `input.ini`, rank 0 on the console, rank 1 in its `MI2-rank1.log` |
| start | the same two folders, rank 1's `INPUT/part-phase.txt` written otherwise (`emissivity=0.0` for `emissivity=0`), its `INPUT/part-coupling.txt` removed or given a line its parser refuses (`bogus line`), or its `filelist.txt` in another order: every rank stops, naming the file (`the MPI ranks did not all read the same <file>`). The coupling file is compared before it is parsed: a rank that parsed first would stop alone while the others wait |
| reread | the same two folders, their files equal at the start, `input.ini` read again at every coupling step (`ini-diter = 1`), each leg `MI2_REREAD_RUNS` times (default 1): once rank 0 has printed cycle 2's fifth report both ranks are stopped (`SIGSTOP` by the PIDs they wrote), cycle 2's `N-coupling` is set from 200 to 100 in one folder, the ranks continued. In rank 1's folder: rank 0 reads the file and every rank parses its text, so the run goes on to step 200, and its `OUTPUT/` and report equal those of the run in one folder; in rank 0's: every rank ends cycle 2 at step 100, and the run equals the one given 100 from the start. Each claim prints the step of the stop (below 90: the edit is read at a later step) and the last step of each run. The two legs are one claim: on correct code no rank reads rank 1's file, so its leg passes only beside rank 0's, which shows that the same edit at the same step is read |
| handoff | `mpi-ice` on 2 ranks leaves ICE's hand-off (`OUTPUT/part-coupling.tec`); restarted from it (`newrun = false` for MOSE and ICE) on 2 ranks every rank reads it back, and `OUTPUT/` and the report equal those of the restart on 1 rank; restarted with rank 1 in a copy without the hand-off, every rank goes without it with rank 1's reason and number, and, ICE iterating in a time-accurate cycle, every rank stops |

`check.sh <run-dir> <exe>`; `MI2_MPIEXEC` names the launcher (default `mpiexec`), `RUN_TIMEOUT` the time limit of a
run (default 300 s); one thread per rank. The runs compared give the files and parts of `run.log` of
`mpi-ice/rank-files.txt`. Two folders are run as one job with the launcher's colon syntax
(`mpiexec -n 1 <exe> : -n 1 bash -c 'cd <b> && exec <exe>'`).
