#!/bin/bash
# check.sh <run-dir> <exe>
# MOSE alone starting on its coarse grid on MPI ranks (an MPI build of hydra-MI2). The deck of this folder is
# ice-exchange cut into two blocks along x (test/MI2/make_blocks.py), block 1 at 1.2 atm and 400 K, block 2 at 1 atm and
# 450 K, steady, [MOSE-Multigrid] levels = 2: 300 iterations on the coarse level, then 500 on the finest. Claims:
#  run, rank, same : as mpi-ice (rank_legs of checklib.sh) on 1 and 2 ranks, each rank one block, with the coupling
#                    report (rep-, rank-files.txt) and without it (norep-: [MI2-Coupling] report = false,
#                    rank-files-norep.txt);
#  ice             : with ICE (ICE-iter = 1 0: one ICE step, then MOSE alone on the coarse level) on 2 ranks the run is
#                    refused after MOSE's set-up (exit neither 0 nor the time limit's 124), and on 1 rank it ends;
#  igloo           : the same with a steady IGLOO in place of ICE (the ICE sections removed, IGLOO's two streams of
#                    the phase part, one sweep, then MOSE alone on the coarse level): refused on 2 ranks, ends on 1.
# MI2_MPIEXEC names the launcher (default mpiexec); one thread per rank unless OMP_NUM_THREADS is set.
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
mpx=${MI2_MPIEXEC:-mpiexec}
LEVELS='[ERROR] MI2: [MOSE-Multigrid] levels > 1 with ICE or IGLOO on more than one MPI rank is refused'
rank_legs rep- "$here" 2 "$here/rank-files.txt" 2
d=$(variant norep "$here"); sed -i 's/^report *=.*/report = false/' "$d/input.ini"
grep -q '^report = false$' "$d/input.ini" || ko "norep: no report line to edit"
rank_legs norep- "$d" 2 "$here/rank-files-norep.txt" 2
for r in 1 2; do
  d=$(variant ice-r$r "$here")
  sed -i -e 's/^N-coupling *=.*/N-coupling    = 1 4/' -e 's/^MOSE-iter *=.*/MOSE-iter     = 0 200\nICE-iter      = 1 0/' \
    "$d/input.ini"
  grep -q '^ICE-iter      = 1 0$' "$d/input.ini" || ko "ice-r$r: no schedule to edit"
  OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} RUN_TIMEOUT=${RUN_TIMEOUT:-300} MI2_LAUNCH="$mpx -n $r" runin "$d"; rc=$?
  if [ $r = 1 ]; then
    expect "ice-r1: with ICE on one rank the run ends (exit $rc)" eval "[ $rc = 0 ] && ended '$d/run.log'"
  else
    expect "ice-r2: with ICE on two ranks the run is refused after MOSE's set-up (exit $rc)" \
      eval "[ $rc != 0 ] && [ $rc != 124 ] && grep -qF -- '$LEVELS' '$d/run.log' && ! grep -q 'GAME OVER' '$d/run.log'"
  fi
done
for r in 1 2; do
  d=$(variant igloo-r$r "$here")
  awk '/^\[/ {skip = ($0 ~ /^\[ICE-/)} !skip' "$d/input.ini" > "$d/ini" && mv "$d/ini" "$d/input.ini"
  sed -i -e 's/^N-coupling *=.*/N-coupling    = 1 4/' \
    -e 's/^MOSE-iter *=.*/MOSE-iter     = 0 200\nIGLOO-coupling = sources none/' "$d/input.ini"
  printf '%s\n' '' '[IGLOO-Parameters]' 'phase    = part' 'time-end = 1e-3' '' '[IGLOO-Physics]' 'drag          = Stokes' \
    'heat-transfer = Stokes' '' '[IGLOO-BC]' 'x     = 0.0137 0.0712' 'y     = 0.0263 0.0611' 'z     = 0.0025' \
    'up    = 10.0 -10.0' 'diam  = 20e-6' 'mdot  = 1e-6' 'temp0 = 300.0' >> "$d/input.ini"
  { grep -q '^IGLOO-coupling = sources none$' "$d/input.ini" && ! grep -q '^\[ICE-' "$d/input.ini"; } ||
    ko "igloo-r$r: no schedule to edit"
  OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} RUN_TIMEOUT=${RUN_TIMEOUT:-300} MI2_LAUNCH="$mpx -n $r" runin "$d"; rc=$?
  if [ $r = 1 ]; then
    expect "igloo-r1: with a steady IGLOO on one rank the run ends (exit $rc)" eval "[ $rc = 0 ] && ended '$d/run.log'"
  else
    expect "igloo-r2: with a steady IGLOO on two ranks the run is refused after MOSE's set-up (exit $rc)" \
      eval "[ $rc != 0 ] && [ $rc != 124 ] && grep -qF -- '$LEVELS' '$d/run.log' && ! grep -q 'GAME OVER' '$d/run.log'"
  fi
done
finish
