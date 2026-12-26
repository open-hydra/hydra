#!/bin/bash
#===============================================================================
#  test/coupled-307/run_check.sh [scratch-root] [hydra_MF executable]
#
#  The coupled ablating wall (FUSS 307 <-> blowing MOSE 103) on the conjugate flat
#  plate: generate the case (generate.py), run hydra-MF on
#  one thread, check the gates (check.py: wiring, mass, surface energy balance, the
#  h_r round trip, no held coefficient, the hand-over at every stage, the exchange
#  iterated within each stage).
#  COUPLED307_TYPE1=1: the same on the type-1 deck (generate.py --type1), where check.py
#  adds (h): the mass flux a face hands is the line integral of FUSS's last stage.
#  Prints PASS/FAIL lines; exits non-zero on failure. Works on the checkout it is in
#  (it does not read HYDRADIR). Defaults: scratch /tmp/coupled-307-$USER, executable
#  <checkout>/bin/hydra_MF (built with the coupled ablating wall).
#  COUPLED307_SELFTEST=1: the self-test of gates (g), (h) and (i) (check_selftest.py: made-up
#  files, no run), then the red control of gate (d): two neighbouring rows of the case's
#  wall-file exchange their face indices; (d) must fail on exactly those 2 faces.
#===============================================================================
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
SCRATCH=${1:-${COUPLED307_SCRATCH:-/tmp/coupled-307-$USER}}
EXE=${2:-$ROOT/bin/hydra_MF}
CASE=$SCRATCH/case

[ -x "$EXE" ] || { echo "FAIL  no executable $EXE"; exit 1; }
mkdir -p "$SCRATCH"
GEN=""; [ "${COUPLED307_TYPE1:-0}" = 1 ] && GEN="--type1"
python3 "$HERE/generate.py" "$CASE" $GEN || { echo "FAIL  generate.py"; exit 1; }
rcg=0
if [ "${COUPLED307_SELFTEST:-0}" = 1 ]; then
  python3 "$HERE/check_selftest.py" | tail -1; rcg=${PIPESTATUS[0]}
  python3 - "$CASE/INPUT/plate-ablation-wall.dat" <<'PY'
import sys
p = sys.argv[1]
lines = open(p).read().split("\n")
rows = [n for n, l in enumerate(lines) if l.strip() and not l.startswith("//") and not l.startswith("#")]
a, b = rows[9], rows[10]
ta, tb = lines[a].split(), lines[b].split()
lines[a], lines[b] = " ".join(tb[:5] + ta[5:]), " ".join(ta[:5] + tb[5:])
open(p, "w").write("\n".join(lines))
print("selftest: the face indices of wall-file rows 10 and 11 exchanged: (%s) <-> (%s)" % (" ".join(ta[:5]), " ".join(tb[:5])))
PY
fi
(
  cd "$CASE" || exit 1
  ls INPUT/*phase.txt > filelist.txt
  mkdir -p bin OUTPUT
  cp "$EXE" bin/hydra-MF
  ulimit -s unlimited
  OMP_NUM_THREADS=1 KMP_STACKSIZE=100M ./bin/hydra-MF > run.log 2>&1
)
rc=$?
if [ $rc -ne 0 ] || grep -q "ERROR" "$CASE/run.log"; then
  echo "FAIL  hydra-MF stopped (exit $rc): $(grep -m1 "\[ERROR\]" "$CASE/run.log" || grep -m1 "ERROR" "$CASE/run.log")"
  exit 1
fi
# MOSE exits 0 on "NaN or p<0 detected": judge the run by its log, never by the exit code alone
if grep -q "NaN" "$CASE/run.log"; then
  echo "FAIL  hydra-MF diverged: $(grep -m1 "NaN" "$CASE/run.log")"
  exit 1
fi
grep "\[hydra 307\]" "$CASE/run.log" | tail -1 | sed 's/^/      /'
if [ "${COUPLED307_SELFTEST:-0}" = 1 ]; then
  out=$(python3 "$HERE/check.py" "$CASE")
  echo "$out" | grep "^(d)"
  if echo "$out" | grep -q "^(d) .*: 2 faces differ (1 10 30 1 4) (1 11 30 1 4), 0 without a row  FAIL"; then
    echo "PASS  selftest: (d) fails on exactly the two exchanged faces"
    exit $rcg
  fi
  echo "FAIL  selftest: (d) did not single out the two exchanged faces"
  exit 1
fi
python3 "$HERE/check.py" "$CASE"
