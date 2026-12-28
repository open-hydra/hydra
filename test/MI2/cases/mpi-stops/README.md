# mpi-stops

The refusals, the stops and the readings that every MPI rank must take together, on 2 ranks (an MPI build of
`hydra-MI2`), on `mpi-ice`'s deck unless said. A refusal or a stop ends every rank with its message and an exit code
that is neither 0 nor the time limit's 124: a rank left waiting for the others would reach the limit. A file that
cannot be written stops no rank.

| claim | what |
|---|---|
| igloo | `igloo-exchange` (IGLOO) on 2 ranks is refused at set-up: IGLOO runs on one rank only |
| setup | rank 0 runs in one folder, rank 1 in another whose `input.ini` holds an allowed key MI2 refuses (`[HYDRA-Multigrid] cycle = v`): both ranks say that they did not read the same `input.ini`, rank 0 on the console, rank 1 in its `MI2-rank1.log` |
| start | the same two folders, rank 1's `INPUT/part-phase.txt` written otherwise (`emissivity=0.0` for `emissivity=0`), its `INPUT/part-coupling.txt` removed or given a line its parser refuses (`bogus line`), or its `filelist.txt` in another order: every rank stops, naming the file (`the MPI ranks did not all read the same <file>`). The coupling file is compared before it is parsed: a rank that parsed first would stop alone while the others wait |
| reread | the same two folders, their files equal at the start, `input.ini` read again at every coupling step (`ini-diter = 1`), each leg `MI2_REREAD_RUNS` times (default 1): once rank 0 has printed cycle 2's fifth report both ranks are stopped (`SIGSTOP` by the PIDs they wrote), cycle 2's `N-coupling` is set from 200 to 100 in one folder, the ranks continued. In rank 1's folder: rank 0 reads the file and every rank parses its text, so the run goes on to step 200, and its `OUTPUT/` and report equal those of the run in one folder; in rank 0's: every rank ends cycle 2 at step 100, and the run equals the one given 100 from the start. Each claim prints the step of the stop (below 90: the edit is read at a later step) and the last step of each run. The two legs are one claim: on correct code no rank reads rank 1's file, so its leg passes only beside rank 0's, which shows that the same edit at the same step is read |
| handoff | `mpi-ice` on 2 ranks leaves ICE's hand-off (`OUTPUT/part-coupling.tec`); restarted from it (`newrun = false` for MOSE and ICE) on 2 ranks every rank reads it back, and `OUTPUT/` and the report equal those of the restart on 1 rank; restarted with rank 1 in a copy without the hand-off, every rank goes without it with rank 1's reason and number, and, ICE iterating in a time-accurate cycle, every rank stops |
| unwritable | folders at the temporary names of ICE's hand-off, MOSE's field and ICE's field (`part-coupling.part.tec`, `gas-field.part.tec`, `part-field.part.tec`, `[HYDRA-IO] atomic-output` at its default): rank 0 cannot write the three files and warns (`[WARNING] OUTPUT/<file> was not written (status N)`) for them and no other, rank 1 warns nothing, in a log that ends; no rank stops (exit 0 within the time limit: no rank waits for another; no launcher's abort line), and each log ends (`GAME OVER`, no `[ERROR]`): one claim each, so that a log that does not end hides no exit status; the other files of `OUTPUT/` and the report equal those of `handoff`'s run on 2 ranks, which leaves no temporary file |
| cleanup | rank 0 in one folder, rank 1 in another, each `OUTPUT/` holding regular files at temporary names of the hand-off, of MOSE's field and of ICE's field as a stopped run leaves them (`part-coupling-x.part.tec`, `gas-field-x.part.tec`, `part-field-x.part.tec`): the run ends (exit 0, each log ends, one claim each); rank 0's three are removed (the coupler's line counts its one), rank 1's are kept and its log, which ends, has no such line, so rank 0, which writes the files, alone removes their temporary files at the start and at the end, and never one a write of rank 0 has not finished; rank 1's folder gets no hand-off; rank 0's `OUTPUT/` and report equal those of `handoff`'s run |
| invalid | `[HYDRA-IO] atomic-output = sometimes`: every rank stops at set-up, before any step, naming the value, rank 1 in its `MI2-rank1.log` |

The stop of one rank alone (`MI2_Abort`, which ends every rank through `MPI_ABORT`) has no leg: on ranks ICE's own checks refuse a non-finite state before the coupler's, and IGLOO, whose checks reach it, is refused on more than one rank. It gets a leg when IGLOO runs on ranks.

`check.sh <run-dir> <exe>`; `MI2_MPIEXEC` names the launcher (default `mpiexec`), `RUN_TIMEOUT` the time limit of a
run (default 300 s); one thread per rank. The runs compared give the files and parts of `run.log` of
`mpi-ice/rank-files.txt`. Two folders are run as one job with the launcher's colon syntax
(`mpiexec -n 1 <exe> : -n 1 bash -c 'cd <b> && exec <exe>'`).
