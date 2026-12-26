#!/bin/bash
# check.sh <run-dir> <exe>
# MOSE + ICE on 1, 2, 4 and 5 MPI ranks (an MPI build of hydra-MI2): the deck of this folder is ice-exchange cut into
# four blocks along x (test/MI2/make_blocks.py; the faces between the blocks are connections, 101, and the outer
# pair is periodic, 201), the blocks at 400 K and 450 K. Claims (rank_legs of checklib.sh):
#  run  : each run ends (GAME OVER, no [ERROR]);
#  rank : the runs on 2, 4 and 5 ranks say so (MOSE's partition line: a serial binary under mpiexec decomposes nothing);
#         on 5 ranks one rank holds no block;
#  same : every file of OUTPUT/ and every [MI2-report] line on 2, 4 and 5 ranks equal those on 1 rank byte for byte
#         (MOSE and ICE are rank-count invariant, and hydra's sums over the blocks run in block order);
#  map  : on 2 ranks MOSE's partition (the largest block first to the least loaded rank) puts blocks 1 and 3 on one
#         rank and 2 and 4 on the other: every face between blocks crosses ranks (80 connection faces of the halo).
# MI2_MPIEXEC names the launcher (default mpiexec); one thread per rank unless OMP_NUM_THREADS is set.
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
rank_legs '' "$here" 4 2 4 5
expect "map r2: blocks 1 and 3 on one rank, 2 and 4 on the other (the four faces between blocks cross ranks)" \
  grep -q 'MPI halo: 80 connection faces whose flux crosses ranks' "$run/r2/run.log"
finish
