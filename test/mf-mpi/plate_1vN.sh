#!/bin/bash
#===============================================================================
#  test/mf-mpi/plate_1vN.sh [scratch-root] [hydra_MF-mpi executable]
#
#  The 103 coupled flat plate under MPI: test/MF/flatplate-Tw/ks_kf_4000
#  run for 200 coupling steps (output at 100 and 200), its FUSS block split into 2 blocks and
#  its MOSE block into 3 (split_case.py), on 1 rank and on 4 ranks, one thread each:
#    s4map  MOSE's blocks on ranks 3, 2, 0 (a decomposition map), FUSS's on 0, 1: every
#           coupled pair and every cut sits across two ranks;
#    s4lpt  MOSE's own placement (0, 1, 2): half the coupled pairs on one rank.
#  Every OUTPUT file of a 4-rank run must be byte-identical to the 1-rank run's, and the
#  timing summary must report the share of the interface that crossed ranks (150 and 75
#  of the 150 entries). Prints PASS/FAIL lines; exits non-zero on failure.
#  Needs I_MPI_ROOT (the Intel MPI the executable was built with): runs go through
#  $I_MPI_ROOT/bin/mpirun with $I_MPI_ROOT/bin first on PATH (the wrapper starts
#  mpiexec.hydra by name), never the first mpirun on PATH, under timeout 900, one after the
#  other. Works on the checkout it is in. Defaults: scratch /tmp/mf-mpi-$USER, executable
#  <checkout>/bin/hydra_MF-mpi (build tree build/MF-mpi).
#===============================================================================
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
SCRATCH=${1:-/tmp/mf-mpi-$USER}
EXE=${2:-$ROOT/bin/hydra_MF-mpi}
[ -n "${I_MPI_ROOT:-}" ] || { echo "FAIL  needs I_MPI_ROOT (the Intel MPI of the build)"; exit 1; }
[ -x "$EXE" ] || { echo "FAIL  no executable $EXE"; exit 1; }
MPIRUN=$I_MPI_ROOT/bin/mpirun
fails=0
pass() { echo "PASS  $*"; }
fail() { echo "FAIL  $*"; fails=$((fails+1)); }

rm -rf "$SCRATCH/plate"; mkdir -p "$SCRATCH/plate"
SRC=$SCRATCH/plate/src
cp -rL "$ROOT/test/MF/flatplate-Tw/ks_kf_4000" "$SRC"
sed -i 's/^N-coupling = 200000/N-coupling = 200/; s/^coupling-diter = 20000/coupling-diter = 100/' "$SRC/input.ini"
grep -q '^N-coupling = 200\b' "$SRC/input.ini" && grep -q '^coupling-diter = 100\b' "$SRC/input.ini" \
  || { echo "FAIL  the plate's input.ini no longer has the keys this script edits"; exit 1; }
python3 "$HERE/split_case.py" "$SRC" "$SCRATCH/plate/s1"    --fuss 2x1 --mose 3x1 || exit 1
python3 "$HERE/split_case.py" "$SRC" "$SCRATCH/plate/s4map" --fuss 2x1 --mose 3x1 --mose-ranks 3,2,0 || exit 1
python3 "$HERE/split_case.py" "$SRC" "$SCRATCH/plate/s4lpt" --fuss 2x1 --mose 3x1 || exit 1

run() {   # run CASE NP
  (
    cd "$1" || exit 9
    ls INPUT/*phase.txt > filelist.txt
    mkdir -p bin OUTPUT; cp "$EXE" bin/hydra-MF
    ulimit -s unlimited
    PATH="$I_MPI_ROOT/bin:$PATH" OMP_NUM_THREADS=1 KMP_STACKSIZE=100M timeout 900 "$MPIRUN" -np "$2" ./bin/hydra-MF > run.log 2>&1
    echo $? > rc
  )
  local rc; rc=$(cat "$1/rc")
  [ "$rc" = 0 ] || { fail "$(basename "$1") on $2 ranks: exit $rc (see $1/run.log)"; return 1; }
  # MOSE exits 0 on a NaN: judge the run by its log
  grep -q 'End of run: final output' "$1/run.log" || { fail "$(basename "$1"): the run did not finish"; return 1; }
  if grep -q 'NaN\|ERROR' "$1/run.log"; then fail "$(basename "$1"): an error or NaN line in run.log"; return 1; fi
  return 0
}

run "$SCRATCH/plate/s1" 1 || { echo "FAIL"; exit 1; }
for c in s4map:150 s4lpt:75; do
  name=${c%%:*}; want=${c##*:}
  run "$SCRATCH/plate/$name" 4 || continue
  got=$(grep -o 'Interface over MPI *[0-9]* of [0-9]*' "$SCRATCH/plate/$name/run.log" | awk '{print $4" of "$6}')
  [ "$got" = "$want of 150" ] && pass "$name: $got interface entries crossed ranks" \
                               || fail "$name: '$got' interface entries crossed ranks, not $want of 150"
  n=0; bad=""
  for f in "$SCRATCH/plate/s1/OUTPUT"/*; do
    n=$((n+1)); g="$SCRATCH/plate/$name/OUTPUT/$(basename "$f")"
    cmp -s "$f" "$g" || bad="$bad $(basename "$f")"
  done
  nb=$(ls "$SCRATCH/plate/$name/OUTPUT" | wc -l)
  if [ -z "$bad" ] && [ "$n" = "$nb" ] && [ "$n" -gt 0 ]; then
    pass "$name: $n of $n OUTPUT files byte-identical to the 1-rank run's"
  else
    fail "$name: OUTPUT differs from the 1-rank run's:${bad:- (file lists differ: $n vs $nb)}"
  fi
done
[ $fails = 0 ] && echo PASS || { echo FAIL; exit 1; }
