# mpi-levels

MOSE's grid levels on MPI ranks (an MPI build of `hydra-MI2`): MOSE alone, with ICE, with a steady IGLOO (its rates and
its Eulerian field), with the mass IGLOO generates, each starting on MOSE's coarse levels and ending on the finest grid
under a W cycle, and IGLOO sweeping after MOSE's levels; the run on 2 ranks, each with one block, must be that of one
rank byte for byte.

| | |
|---|---|
| parent | `ice-exchange`, made steady (`[HYDRA-Parameters]` and `[MOSE-Numerics]` `time-accurate = false`) and without ICE iterations in its own schedule (the `ice` leg steps ICE) |
| cut | two blocks of 8 x 20 and 12 x 20 cells along x (`test/MI2/make_blocks.py mesh` and `ini`), so that every level holds whole cells: connections (101) between them, the periodic pair (201) on face 1 of block 1 and face 2 of block 2 |
| gas | N2 at rest, block 1 at 121590 Pa and 400 K, block 2 at 101325 Pa and 450 K: the gas moves across both faces between the blocks |
| levels | `[MOSE-Multigrid] levels = 3`, `level3-iter = 100`, `level2-iter = 100`, `cycle = w`: 4 coupling steps of 200 MOSE iterations, the first 100 on level 3 (2 x 5 and 3 x 5 cells), the next 100 on level 2 (4 x 10 and 6 x 10), then the finest grid, whose residual MOSE restricts to levels 2 and 3 in each W cycle. The runs use 100 + 100. An earlier `ice` leg (one time-accurate ICE step, its sources held over the coarse iterations, `ICE-iter = 1 0`) stopped at 300 + 300 on 1 and 2 ranks, MOSE printing a density of 0.797 and a pressure of -270 Pa in the 2-rank run (`NaN, infinity or p<0 detected`); the leg's present schedule, ICE in pseudo-time stepping at each coupling step, was not run at 300 + 300 |
| partition | `ice`, `igloo`, `euler`, `gen` and `after` on 2 ranks: block 1 on rank 0 and block 2 on rank 1 by a block-to-rank map (`INPUT/gas-ranks-2.map`, `[MOSE-IO] decomposition-map`, written by `check.sh`), so that rank 0 takes the last block's totals and the block-order sums from rank 1. On MOSE's own partition (largest block first) block 2, the last, sits on rank 0, where a sum never carried to rank 0 still prints right: removing the end of the report probe's sums passed the legs there and fails them on the map |
| `gen/` | `ch-steady` (`igloo-al` in pseudo-time: liquid aluminium burns in IGLOO and generates alumina in ICE's phase `partE`) cut the same way, three levels (`level3-iter = 150`, `level2-iter = 150`), without its law channels, two streams of aluminium in each block (`x = 0.02 0.02 0.06 0.06`); `N-coupling = 3 4`, `MOSE-iter = 0 100`, `IGLOO-coupling = sources none`, `ICE-iter = 0 1` (one ICE step per coupling step of the second cycle; the first cycle holds the gas, `MOSE-iter = 0`, so that its sweeps from the (K + 1)-th are one rank's) |

## Claims (`check.sh <run-dir> <exe> [legs]`)

| claim | what |
|---|---|
| run, rank, same | MOSE alone, as `mpi-ice` (`rank_legs` of `test/MI2/checklib.sh`) on 1 and 2 ranks, with the coupling report (`rep-`, the files and parts of `rank-files.txt`) and with `[MI2-Coupling] report = false` (`norep-`, those of `rank-files-norep.txt`) |
| ice | ICE (`N-coupling = 1 4`, `MOSE-iter = 0 100`, `ICE-iter = 1 1`, `[ICE-Numerics] time-accurate = false`: ICE in pseudo-time as MOSE, which a cycle that advances both requires; one ICE step per coupling step, those of the second cycle after MOSE's blocks on levels 3 and 2 and on the finest grid, ICE reading the finest grid filled from the level MOSE stepped): each run ends, the run on 2 ranks is one rank's byte for byte (`OUTPUT/` and the report), its report restricted ICE's sources to levels 3 and 2 and probed their residual rows there, and rank 0 alone prints the restriction's totals (rank 1's log holds none) |
| igloo | a steady IGLOO in place of ICE (the `[ICE-*]` sections removed; `[IGLOO-BC]` two streams of the phase `part` at +10 and -10 m/s, one in each block; `N-coupling = 3 4`, `IGLOO-coupling = sources none`: three sweeps on the initial gas, then MOSE alone on the levels with IGLOO's rates): as ice, the report from the third coupling step on (a parcel of another rank's block is handed over once, IGLOO's hand-over line giving 1 as the most of one parcel, so the first sweep is not one rank's; a step's report is printed before the step's sweep and carries the sources of the sweep before: step 2's `igloo-to-gas` line alone differs), and the last sweep's particle files one rank's bit for bit (IGLOO's `tests/tools/rank_compare.py`) |
| euler | igloo with `IGLOO-coupling = euler none`: IGLOO's Eulerian fields restricted |
| gen | the deck of `gen/`: as igloo, ICE's field and residual field included; the report carries IGLOO's generated mass on the coarse levels, which a stepping ICE takes in the second cycle, and on 1 and 2 ranks the mass withheld from the gas in the second cycle's first step (MOSE on level 3) is above 0 (the first value of its `igloo-gen-withheld` line; no closed form: it is the alumina IGLOO's burning makes) |
| after | the igloo deck with `N-coupling = 4 4`, `MOSE-iter = 100 0`, `IGLOO-coupling = none sources`: MOSE alone on levels 3 and 2 and then on the finest grid, IGLOO not run, then four IGLOO sweeps on that gas held (MOSE not stepped): each run ends; MOSE moved the gas in the first cycle (`MI2: MOSE starts on its coarse grids`, the gas energy of step 1 changes) and IGLOO's sources reach the report in the second cycle only; `OUTPUT/` (IGLOO's particle files apart) and the report from step 6 + K byte for byte, K the most hand-overs of one parcel from IGLOO's hand-over line (the first sweep, at step 5, gives one rank's sources from its (K + 1)-th, which the next step reports), and the last sweep's particle files bit for bit |

ICE steps in pseudo-time in `ice` and `gen`: a cycle that iterates a steady MOSE and a time-accurate ICE is refused at
set-up (`[ERROR] MI2: cycle 2 advances MOSE and ICE together, and only ICE is time-accurate: the two need the same
clock. Set time-accurate to the same value in [MOSE-Numerics] and [ICE-Numerics], or advance them in separate cycles`).

The third argument runs a subset of the legs (`rep,norep,ice,igloo,euler,gen,after`, default all). `MI2_MPIEXEC` names
the launcher (default `mpiexec`); one thread per rank unless `OMP_NUM_THREADS` is set; `IGLOO_TOOLS` names IGLOO's
`tests/tools` (default: hydra's `src/lib/IGLOO`).

## What each rank does on a coarse level

Each rank restricts the sources of its own blocks: ICE's rates and IGLOO's Eulerian fields read the finest grid's
volumes, which MOSE keeps for a rank's own blocks only. IGLOO's rates are restricted on every rank for every block
(IGLOO's sweep leaves its deposits summed on every rank). The restriction's totals go from each block's rank to rank 0,
which prints them; the report's residual probe sums the rank's own blocks, the sums carried in block order over the
ranks as on one rank.

## Inputs

`MESH/mesh.tec` and `input.ini` come from `ice-exchange`'s by `make_blocks.py mesh ... 8,12` and `make_blocks.py ini ...
2 400.0,450.0`, with `[ICB-Block1] p = 121590.0` and `[ATLAS-Parameters] MG-levels = 3`. `INPUT/`: the bc files of the
three levels (`*-bc.txt`, `*-bc2.txt`, `*-bc3.txt`) and the ic files are ATLAS BCB's and ICB's for this mesh and INI
(`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`), then `make_blocks.py ic-columns <case> <ice-exchange>`;
the other files are `ice-exchange`'s (GPB reads the `[GPB-*]` sections only, which the two decks share line for line).
`gen/`: `MESH/mesh.tec` and `input.ini` from `ch-steady`'s by `make_blocks.py mesh ... 8,12` and `make_blocks.py ini ...
2`, the schedule, the levels and the streams set as above and `[MI2-Channels]` removed; its bc and ic files ATLAS BCB's
and ICB's (`regen_case.sh ... BCB ICB --install`), the other files links to `igloo-al`'s, which `ch-steady` reads.

## Files left out of a comparison

- `ice`, `igloo`, `euler`, `gen` and `after` compare every file of `OUTPUT/` byte for byte but IGLOO's particle files
  and the `.bin` files; the legs with IGLOO compare the particle files of the last sweep with IGLOO's
  `tests/tools/rank_compare.py`, bit for bit.
- `rep` and `norep` compare the files `rank-files.txt` and `rank-files-norep.txt` name: MOSE's fields of the three
  levels, its diagnostic field and `gas-residual-history.dat`.
- ICE's residual field (`part-residuals.tec` in `ice`, whose ICE phase is `part`; `partE-residuals.tec` in `gen`) is
  compared in both legs, where ICE steps. With an ICE that never steps, `gen` wrote it with values that differed
  between the runs on 1 and 2 ranks (not attributed): ICE's files are compared where ICE steps. MOSE's
  `gas-residual-history.dat` is compared in every leg: MOSE steps in each.

## A stepping ICE while the first sweeps lag

With ICE stepping in the first cycle only (`ICE-iter = 1 0`), `gen`'s ICE field on 2 ranks differed from one rank's by
0.5 of its scale: in the cell of the largest value, the 2-rank run lacked one of the two steps' births. With ICE
stepping at every coupling step (`ICE-iter = 1 1`, `N-coupling = 24 32`), the largest difference of ICE's alumina
density `rho_p1` between the runs on 1 and 2 ranks, at ICE's outputs (gfortran + Open MPI):

| ICE output | difference | largest value | ratio |
|---|---|---|---|
| 2 | 7.0470e-6 | 7.0472e-6 | 1.000 |
| 3 | 7.0470e-6 | 1.4094e-5 | 0.500 |
| 10 | 7.0463e-6 | 6.3421e-5 | 0.111 |
| 28 | 7.0446e-6 | 1.9024e-4 | 0.0370 |
| 56 | 7.0420e-6 | 3.8746e-4 | 0.0182 |

On ranks the first sweep lacks the part of each path beyond a face between ranks (IGLOO gives 1 as the most hand-overs
of one parcel), and a step hands ICE the generated mass of the sweep before it, so the 2-rank run's first births miss
that share. The deck is a closed periodic box in pseudo-time, with a source and no outflow, so it has no steady state
and ICE keeps every mass it was given. The missing share therefore stays in ICE's field as a constant offset.
ICE's alumina mass over the cells, at the same schedule, shows it: one rank adds 6.046213e-11 kg at each ICE step, the
2-rank run half of it at the first step and the full amount after, and the difference stays 3.0231064013e-11 kg to 11
digits at the outputs read (2, 3, 7, 10, 28, 56 and the last; at `N-coupling = 3 4`, 2 to 7 and the last), while the
largest cell difference falls from 7.0470e-6 to 7.0420e-6 over outputs 2 to 56. With ICE stepping in the second cycle
only (`ICE-iter = 0 1`, at 1 and 4 times the schedule), every ICE output is one rank's: `gen` runs that schedule.

Not covered by these legs: law channels on a coarse level, an ICE material that converts on a coarse level, the count
of cells where a generated mass is born without a parcel's state, a stepping ICE during the first K + 1 coupling steps
with a steady IGLOO, and a time-accurate ICE after coarse-level iterations. The last can run only in a cycle where MOSE
does not iterate: the coupler refuses a time-accurate MOSE that starts on its coarse grids (`Check_Coarse_Start`,
`src/app/MI2/MI2_Read_Ini.f90`) and a cycle that iterates a steady MOSE beside a time-accurate ICE (`Check_Clocks`,
`src/app/MI2/MI2_Shared_Step.f90`); read from the code, not run.
