#!/bin/bash
# check.sh <run-dir> <exe>
# A law channel on MPI ranks (an MPI build of hydra-MI2). The deck of this folder is ch-gas-ice cut into four blocks
# along x (test/MI2/make_blocks.py), the blocks at 2791 K and 2841 K in turn: the gas's steam becomes ICE's liquid
# alumina at a constant rate while a steady MOSE iterates. Claims:
#  run, rank, same : as mpi-ice (rank_legs of checklib.sh), on 1, 2, 4 and 5 ranks;
#  idle            : ch-gas-ice itself (one block) on 2 ranks, rank 1 without a block, at 2 and 4 threads per rank,
#                    MI2_IDLE_RUNS times each (default 3): every run ends (a thread that cuts the channels' donors
#                    waits for the others to have read whether the cut is done, also where its rank has no block).
# MI2_MPIEXEC names the launcher (default mpiexec); one thread per rank in the first legs unless OMP_NUM_THREADS is set.
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
rank_legs '' "$here" 4 2 4 5
mpx=${MI2_MPIEXEC:-mpiexec}; n=${MI2_IDLE_RUNS:-3}
for t in 2 4; do
  e=0; h=0; o=0
  for i in $(seq 1 "$n"); do
    d=$(variant idle-t$t-$i "$cases/ch-gas-ice")
    OMP_NUM_THREADS=$t RUN_TIMEOUT=${RUN_TIMEOUT:-120} MI2_LAUNCH="$mpx -n 2" runin "$d"; rc=$?
    if [ $rc = 0 ] && ended "$d/run.log" && grep -q 'MPI partition: 1 blocks over 2 ranks' "$d/run.log"; then e=$((e + 1))
    elif [ $rc = 124 ]; then h=$((h + 1)); else o=$((o + 1)); fi
    rm -rf "$d/OUTPUT"
  done
  expect "idle t$t: $e of $n runs on 2 ranks (one without a block) end, $h stopped at the time limit, $o otherwise" \
    [ $e = "$n" ]
done
finish
