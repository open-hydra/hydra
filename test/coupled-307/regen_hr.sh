#!/bin/bash
#===============================================================================
#  test/coupled-307/regen_hr.sh [scratch-root] [MOSE executable] [threads] [--install]
#
#  Rebuilds ref/plate-ablation-wall.adiabatic.dat and compares it
#  with the committed file: the deck (generate.py --uniform-hr: its wall-file is not
#  read), tools/hr_producer.py prepare, the steady adiabatic-wall MOSE run (standalone
#  MOSE of the commit hydra pins, to density residual 1e-8 absolute), produce, then every row
#  against the committed one: the same faces in the same order, h_r, q_rad and y to 1e-12
#  relative (another thread count may move T_aw at round-off). Then P3 on the same run
#  (recovery.py: the recovery factor in its band). --install copies the new file over the
#  committed one. Prints PASS/FAIL lines; exits non-zero on a failure.
#  The MOSE executable: a standalone build of the MOSE hydra compiles (a checkout of MOSE's branch
#  feat/coupled-ablating-wall, test/coupled-307/README.md), from a git clone of that branch (MOSE's
#  install.sh runs `git submodule sync` first: an archive export stops there), on releases MOSE accepts
#  (ORION 2.2, OSLO 1.1, FLINT 2.1) and FiNeR v2.3.0 with its five libraries (scripts/utils/finer_deps.sh).
#  hydra's lib/ORION, lib/OSLO, lib/FLINT are not these: hydra takes them by release range (deps.lock), e.g.
#    git clone -q --shared --no-checkout <MOSE repository> <dir> && git -C <dir> checkout -q --detach <commit>
#    (cd <dir> && ./install.sh build --compilers=gnu --use-openmp --include-orion=<ORION v2.2.0 clone> \
#       --include-flint=<FLINT v2.1.0 clone> --include-oslo=<OSLO v1.1.0 clone> \
#       --include-finer=<FiNeR v2.3.0 with src/third_party/{PENF,StringiFor,FACE,FLAP,BeFoR64}>)  # <dir>/bin/MOSE
#  (not under HOME=<scratch>: the pip cmake wrapper then fails). Defaults: scratch
#  /tmp/coupled-307-hr-$USER, MOSE <checkout>/src/lib/MOSE/bin/MOSE, 16 threads. The committed file took 179160
#  iterations (2.5 h at 16 threads, with an earlier version of MOSE: test/coupled-307/README.md).
#  MOSE's [MOSE-Parameters] res-threshold is RELATIVE to the first iteration's density residual, which is 5.4579e-5
#  on this deck: RES = 1.8322e-4 is the absolute 1e-8 the committed file was made to. A run at 1e-8 relative
#  (5.5e-13 absolute) only stops at the 400000 cap.
#===============================================================================
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
SCRATCH=${1:-/tmp/coupled-307-hr-$USER}
MOSE=${2:-$ROOT/src/lib/MOSE/bin/MOSE}
NT=${3:-16}
INSTALL=${4:-}
REF=$HERE/ref/plate-ablation-wall.adiabatic.dat
TOOL=$ROOT/tools/hr_producer.py

[ -x "$MOSE" ] || { echo "FAIL  no MOSE executable $MOSE"; exit 1; }
rm -rf "$SCRATCH"; mkdir -p "$SCRATCH"
python3 "$HERE/generate.py" "$SCRATCH/deck" --uniform-hr > /dev/null || { echo "FAIL  generate.py"; exit 1; }
RES=1.8322e-4
python3 "$TOOL" prepare "$SCRATCH/deck" "$SCRATCH/adiabatic" --iter 400000 --res $RES || { echo "FAIL  prepare"; exit 1; }
(
  cd "$SCRATCH/adiabatic" || exit 9
  mkdir -p OUTPUT
  ulimit -s unlimited
  OMP_NUM_THREADS=$NT KMP_STACKSIZE=100M OMP_STACKSIZE=100M "$MOSE" > run.log 2>&1
)
# MOSE exits 0 on "NaN or p<0 detected": judge the run by its log
if grep -q "NaN\|ERROR" "$SCRATCH/adiabatic/run.log" || [ ! -s "$SCRATCH/adiabatic/OUTPUT/wall.tec" ]; then
  echo "FAIL  the adiabatic run: $(grep -m1 "NaN\|ERROR" "$SCRATCH/adiabatic/run.log")"; exit 1
fi
echo "      adiabatic run, last residual row: $(tail -n1 "$SCRATCH/adiabatic/OUTPUT/residual-history.dat" | tr -s ' ')"
NEW=$SCRATCH/plate-ablation-wall.adiabatic.dat
python3 "$TOOL" produce "$SCRATCH/deck" "$SCRATCH/adiabatic" -o "$NEW" || { echo "FAIL  produce"; exit 1; }
rc=0
python3 - "$NEW" "$REF" <<'PY' || rc=1
import sys
rows = lambda p: [l.split() for l in open(p) if l.strip() and not l.startswith("//") and not l.startswith("#")]
new, ref = rows(sys.argv[1]), rows(sys.argv[2])
bad = [n for n, (a, b) in enumerate(zip(new, ref)) if a[:5] != b[:5] or len(a) != len(b)
       or any(abs(float(x) - float(y)) > 1e-12 * max(abs(float(y)), 1e-300) for x, y in zip(a[5:], b[5:]))]
worst = max((abs(float(x) - float(y)) / max(abs(float(y)), 1e-300) for a, b in zip(new, ref) for x, y in zip(a[5:], b[5:])
             if float(y) != 0.0), default=0.0)
ok = len(new) == len(ref) and not bad
print("%s  regenerated wall-file: %d rows (committed %d), %d differ beyond 1e-12 relative; worst %.3e"
      % ("PASS" if ok else "FAIL", len(new), len(ref), len(bad), worst))
sys.exit(0 if ok else 1)
PY
python3 "$HERE/recovery.py" "$SCRATCH/adiabatic" | tail -n 2 | sed 's/^/      /'
python3 "$HERE/recovery.py" "$SCRATCH/adiabatic" > /dev/null || rc=1
if [ "$INSTALL" = "--install" ]; then
  cp "$NEW" "$REF" && echo "      installed $REF"
fi
[ $rc = 0 ] && echo PASS || echo FAIL
exit $rc
