# JPL-Lagrangian-20micron-4blocks

`JPL-Lagrangian-20micron` (MOSE and a steady IGLOO with its Eulerian coupling on the JPL nozzle) cut along its axis
into four blocks of 48, 47, 48 and 47 cells, for an MPI build of `hydra-MI2` on 1, 2 and 4 ranks: a measurement of a
steady IGLOO on ranks on a real nozzle, not a gate.

| | |
|---|---|
| mesh | the parent's 190 x 40 cells in i (along the axis) and j, one layer in k, cut at i = 48, 95 and 143 (`test/MI2/make_blocks.py mesh <parent's MESH/mesh.tec> 48,47,48,47`); connections between the blocks |
| input.ini | the parent's (`make_blocks.py ini <parent's input.ini> 4`: the four blocks' sections); 50 coupling steps of 500 MOSE iterations, `IGLOO-coupling = euler` |
| INPUT | the bc and ic files ATLAS BCB and ICB write for this mesh and INI (`test/MI2/regen_case.sh <case> <scratch> BCB ICB --install`), the others the parent's |
| partition | MOSE's own (no map): one face between ranks on 2 ranks, three on 4 |

IGLOO's parcels enter at the inlet `inj` on face 1 of block 1 and cross every face between ranks: K = C = 1 on 2
ranks, 3 on 4 ranks.

Each block starts as a nozzle of its own, not from the parent's field (ATLAS ICB's initial field for this mesh): the
axis pressure of the first cell of blocks 3 and 4 is 5.463e5 Pa, where the parent holds 1.709e5 and 4.694e4 Pa, so the
iteration counts below are not comparable with the one-block case's.

## Measured (gfortran 12.2 and Open MPI 4.1.4, 2026-12-27; 1 rank of 8 threads, 2 ranks of 2, 4 ranks of 1)

The run with MOSE's field kept every 5 coupling steps (`sol-diter = 2500`, `sol-overwrite = false`) and IGLOO's
scatter files off:

| | 1 rank | 2 ranks | 4 ranks |
|---|---|---|---|
| largest `segment` of the last trajectories (K) | 0 | 1 | 3 |
| hand-overs (IGLOO's line, 50 sweeps) | - | 21047 | 61875 |
| MOSE iteration from which the density residual stays under 1e-8 (its coupling step) | 5112 (11) | 5598 (12) | 6619 (14) |
| last field against one rank's: gas, IGLOO's Eulerian field, IGLOO's sources (largest difference over each column's largest magnitude) | - | 9.5e-9, 1.8e-7, 8.7e-8 | 5.25e-9, 7.6e-7, 1.1e-7 |

The ranked runs need K more coupling steps to converge: a path beyond its j-th face between ranks starts from a state
of j sweeps before, on the gas of then. Their last fields part from one rank's by the amounts of the table; the three
runs differ in their thread counts too, which order IGLOO's grid sums differently, and no twins were run for a floor.
