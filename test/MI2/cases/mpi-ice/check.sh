#!/bin/bash
# check.sh <run-dir> <exe>
# MOSE + ICE on 1, 2 and 4 MPI ranks (an MPI build of hydra-MI2): the deck of this folder is ice-exchange cut into
# four blocks along x (test/MI2/make_blocks.py; the faces between the blocks are connections, 101, and the outer
# pair is periodic, 201), the blocks at 400 K and 450 K. Claims:
#  run  : each run ends (GAME OVER, no [ERROR]);
#  rank : the runs on 2 and 4 ranks say so (MOSE's partition line: a serial binary under mpiexec decomposes nothing);
#  same : every file of OUTPUT/ and every [MI2-report] line on 2 and 4 ranks equal those on 1 rank byte for byte
#         (MOSE and ICE are rank-count invariant, and hydra's sums over the blocks run in block order).
# MI2_MPIEXEC names the launcher (default mpiexec).
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd)
MPIEXEC=${MI2_MPIEXEC:-mpiexec}
command -v "$MPIEXEC" > /dev/null || { ko "no $MPIEXEC on PATH: load the MPI environment"; finish; }
for r in 1 2 4; do
  d=$(variant r$r "$here")
  MI2_LAUNCH="$MPIEXEC -n $r" runin "$d"
  expect "run  r$r: the run ends" ended "$d/run.log"
  [ $r -gt 1 ] && expect "rank r$r: MOSE's partition over $r ranks" grep -q "MPI partition: 4 blocks over $r ranks" "$d/run.log"
done
for r in 2 4; do
  expect "same r$r = r1: OUTPUT/ and [MI2-report] byte for byte" python3 "$M2/rank_compare.py" "$run/r1" "$run/r$r" 0
done
finish
