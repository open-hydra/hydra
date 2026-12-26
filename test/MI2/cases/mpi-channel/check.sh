#!/bin/bash
# check.sh <run-dir> <exe>
# A law channel on MPI ranks (an MPI build of hydra-MI2). The deck of this folder is ch-gas-ice cut into four blocks
# along x (test/MI2/make_blocks.py), the blocks at 2791 K and 2841 K in turn: the gas's steam becomes ICE's liquid
# alumina at a constant rate while a steady MOSE iterates. Claims:
#  run, rank, same : as mpi-ice (rank_legs of checklib.sh), on 1, 2, 4 and 5 ranks, the balances of the run included
#                    (rank-files.txt; rank-files-limit.txt for the variant below, its counts too);
#  limit           : the same for the deck whose channel takes the gas's H2 (as ch-books' limit-ice), on 1, 2 and 4
#                    ranks: the gas holds none at the start and little once ICE's burning aluminium hands it H2 (cycle
#                    1's source, kept through cycle 2), so the donor limit cuts the channel in every cell of every
#                    block, so of every rank, at every step (the report's most part of the channel below 1), to a part
#                    above 0 once there is H2, and the end of run counts the limits;
#  idle            : ch-gas-ice itself (one block) on 2 ranks, rank 1 without a block, at 2 and 4 threads per rank,
#                    MI2_IDLE_RUNS times each (default 3, at least 1): every run ends (a thread that cuts the channels'
#                    donors waits for the others to have read whether the cut is done, also where its rank has no block).
# MI2_MPIEXEC names the launcher (default mpiexec); one thread per rank in the first legs unless OMP_NUM_THREADS is set.
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
mpx=${MI2_MPIEXEC:-mpiexec}; n=${MI2_IDLE_RUNS:-3}
[[ "$n" =~ ^[0-9]+$ ]] && [ "$n" -ge 1 ] || { ko "idle: MI2_IDLE_RUNS = '$n': at least one run of each leg"; finish; }
rank_legs '' "$here" 4 "$here/rank-files.txt" 2 4 5

d=$(variant limit-deck "$here")
sed -i 's/^cond = gas:H2O ICE:AL2O3(L) constant rate=1e-3 birth-d=3e-6$/cond = gas:H2 ICE:AL2O3(L) constant rate=1 birth-d=3e-6/' \
  "$d/input.ini"
grep -q '^cond = gas:H2 ICE' "$d/input.ini" || ko "limit: no channel line to edit"
rank_legs limit- "$d" 4 "$here/rank-files-limit.txt" 2 4
l=$run/limit-r1/run.log
# the steps, those whose most part is below 1 (a finite number), those whose least part is above 0 as well
read parts cut some <<< "$(awk '/\[MI2-report\] channel-part cond least, most/ {n++
  if ($(NF-1) ~ /^[0-9]\.[0-9]+E[-+][0-9]+$/ && $NF ~ /^[0-9]\.[0-9]+E[-+][0-9]+$/ && $NF + 0 < 1) {c++; if ($(NF-1) + 0 > 0) p++}}
  END {print n + 0, c + 0, p + 0}' "$l")"
lim=$(sed -n 's/.*\[WARNING\] MI2: \[MI2-Channels\]: \([0-9]*\) (species, cell, iteration) limits.*/\1/p' "$l")
expect "limit-r1: the channel cut in every cell of every block at each of its $parts steps ($cut with the most part below 1, $some of them above 0 in every cell)" \
  eval "[ $parts -gt 0 ] && [ $cut = $parts ] && [ $some -gt 0 ]"
expect "limit-r1: the end of run counts ${lim:-no} (species, cell, iteration) limits" eval "[ '${lim:-0}' -gt 0 ]"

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
