#!/bin/bash
#===============================================================================
#  test/mf-mpi/c307_1vN.sh [scratch-root] [hydra_MF-mpi executable]
#
#  The coupled ablating wall (FUSS 307 <-> blowing MOSE 103) under MPI:
#  test/coupled-307's case (generate.py, 600 coupling steps), its MOSE block split into 3
#  blocks (split_case.py), on 1 rank and on 4 ranks, one thread each, in two layouts:
#    s4map  FUSS's block split into 2 (ranks 0, 1), MOSE's blocks on ranks 3, 2, 0 (a
#           decomposition map): every 307 face and its partner, and every cut, sit on two
#           ranks; FUSS's pyrolysis, Darcy solve and ablating wall run across ranks;
#    w4     FUSS's block whole, on rank 0, MOSE's on ranks 1, 2, 3: every 307 face and
#           its partner on two ranks, the solid on one (hydra's exchange alone).
#  Each against the 1-rank run of its own deck (s1, w1): 150 of the 150 interface entries
#  over MPI; compare_307.py: T, T_w, mdot_pg, mdot_ch of FUSS's outputs within 1e-11,
#  value by value; and byte identity: every OUTPUT file of the 1-rank run, and no other,
#  and the [hydra 307] report lines. A FAIL line names each OUTPUT file that differs, is
#  missing or is extra. Prints PASS/FAIL lines; exits non-zero if any line FAILs.
#  C307_1VN_SELFTEST=1: the comparison's red, on the 1-rank run s1 alone: copies of its
#  OUTPUT with one T (plate-field.tec), one Tw (plate-wall.tec) and one mdot_pg
#  (plate-seb.txt) moved by 1e-10 relative must FAIL on those three lines and on no other;
#  a copy with the T moved by 1e-12 must PASS.
#  C307_1VN_JUDGE=1: no generation and no runs: the checks above on the runs a previous call
#  left in <scratch-root>/c307 (s1, w1, s4map, w4), e.g. kept outputs re-judged by a newer
#  script. Needs neither I_MPI_ROOT nor the executable.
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
SELFTEST=${C307_1VN_SELFTEST:-0}
JUDGE=${C307_1VN_JUDGE:-0}
if [ "$JUDGE" != 1 ]; then
  [ -n "${I_MPI_ROOT:-}" ] || { echo "FAIL  needs I_MPI_ROOT (the Intel MPI of the build)"; exit 1; }
  [ -x "$EXE" ] || { echo "FAIL  no executable $EXE"; exit 1; }
  MPIRUN=$I_MPI_ROOT/bin/mpirun
fi
fails=0
pass() { echo "PASS  $*"; }
fail() { echo "FAIL  $*"; fails=$((fails+1)); }

D=$SCRATCH/c307
if [ "$JUDGE" = 1 ]; then
  [ -d "$D/s1" ] || { echo "FAIL  C307_1VN_JUDGE=1: no runs in $D"; exit 1; }
else
  rm -rf "$D"; mkdir -p "$D"
  python3 "$ROOT/test/coupled-307/generate.py" "$D/src" > "$D/generate.log" 2>&1 \
    || { echo "FAIL  generate.py (see $D/generate.log)"; exit 1; }
  python3 "$HERE/split_case.py" "$D/src" "$D/s1"    --fuss 2x1 --mose 3x1 || exit 1
  if [ "$SELFTEST" != 1 ]; then
    python3 "$HERE/split_case.py" "$D/src" "$D/s4map" --fuss 2x1 --mose 3x1 --mose-ranks 3,2,0 || exit 1
    python3 "$HERE/split_case.py" "$D/src" "$D/w1"    --fuss 1x1 --mose 3x1 || exit 1
    python3 "$HERE/split_case.py" "$D/src" "$D/w4"    --fuss 1x1 --mose 3x1 --mose-ranks 1,2,3 || exit 1
  fi
fi

run() {   # run CASE NP (C307_1VN_JUDGE=1: judge the run already there)
  [ "$JUDGE" = 1 ] || (
    cd "$1" || exit 9
    ls INPUT/*phase.txt > filelist.txt
    mkdir -p bin OUTPUT; cp "$EXE" bin/hydra-MF
    ulimit -s unlimited
    PATH="$I_MPI_ROOT/bin:$PATH" OMP_NUM_THREADS=1 KMP_STACKSIZE=100M timeout 900 "$MPIRUN" -np "$2" ./bin/hydra-MF > run.log 2>&1
    echo $? > rc
  )
  [ -f "$1/rc" ] || { fail "$(basename "$1"): no run there (no $1/rc)"; return 1; }
  local rc; rc=$(cat "$1/rc")
  [ "$rc" = 0 ] || { fail "$(basename "$1") on $2 ranks: exit $rc: $(grep -m1 'ERROR\|KILLED BY SIGNAL' "$1/run.log" | tr -s ' =') (see $1/run.log)"; return 1; }
  # MOSE exits 0 on a NaN: judge the run by its log
  grep -q 'End of run: final output' "$1/run.log" || { fail "$(basename "$1"): the run did not finish"; return 1; }
  if grep -q 'NaN\|ERROR' "$1/run.log"; then fail "$(basename "$1"): an error or NaN line in run.log"; return 1; fi
  return 0
}

run "$D/s1" 1 || { echo "FAIL"; exit 1; }

if [ "$SELFTEST" = 1 ]; then
  for c in sub red; do mkdir -p "$D/$c/OUTPUT"; cp "$D/s1/OUTPUT"/plate-field*.tec "$D/s1/OUTPUT"/plate-wall*.tec "$D/s1/OUTPUT/plate-seb.txt" "$D/$c/OUTPUT/"; done
  python3 - "$HERE" "$D" <<'PY' || { echo "FAIL  the selftest's copies"; exit 1; }
import sys
sys.path.insert(0, sys.argv[1])
from compare_307 import parse_tec
D = sys.argv[2]

def move_tec(path, var, eps):
    """The first value of var in the file's first zone, times (1 + eps)."""
    title, data = parse_tec(path)[0]
    off = 0
    for name, vals in data.items():
        if name == var:
            break
        off += len(vals)
    lines = open(path).read().split("\n")
    k, in_zone = 0, False
    for n, line in enumerate(lines):
        if line.strip().upper().startswith("ZONE"):
            if in_zone:
                break
            in_zone = True
            continue
        if not in_zone or line.strip().upper().startswith("VARIABLES"):
            continue
        toks = line.split()
        if k + len(toks) > off:
            v = float(toks[off - k].replace("D", "E")) * (1.0 + eps)
            toks[off - k] = "%.17E" % v
            lines[n] = " " + " ".join(toks)
            open(path, "w").write("\n".join(lines))
            return
        k += len(toks)
    sys.exit("no value %d of %s in %s" % (off, var, path))

def move_seb(path, var, eps):
    """var of the file's last row, times (1 + eps)."""
    lines = open(path).read().rstrip("\n").split("\n")
    names = [l for l in lines if l.startswith("#")][-1][1:].split()
    toks = lines[-1].split()
    c = names.index(var)
    toks[c] = "%.17E" % (float(toks[c]) * (1.0 + eps))
    lines[-1] = " " + " ".join(toks)
    open(path, "w").write("\n".join(lines) + "\n")

move_tec(D + "/sub/OUTPUT/plate-field.tec", "T", 1e-12)
move_tec(D + "/red/OUTPUT/plate-field.tec", "T", 1e-10)
move_tec(D + "/red/OUTPUT/plate-wall.tec", "Tw", 1e-10)
move_seb(D + "/red/OUTPUT/plate-seb.txt", "mdot_pg", 1e-10)
PY
  out=$(python3 "$HERE/compare_307.py" "$D/s1" "$D/sub"); rc=$?
  echo "$out" | sed 's/^/      sub: /'
  [ $rc = 0 ] && pass "selftest: the T moved by 1e-12 passes" || fail "selftest: the T moved by 1e-12 does not pass"
  out=$(python3 "$HERE/compare_307.py" "$D/s1" "$D/red"); rc=$?
  echo "$out" | sed 's/^/      red: /'
  got=$(echo "$out" | grep '^FAIL' | awk '{print $2"@"$3}' | tr '\n' ' ')
  if [ $rc != 0 ] && [ "$got" = "T@plate-field*.tec Tw@plate-wall*.tec mdot_pg@plate-seb.txt " ]; then
    pass "selftest: the three values moved by 1e-10 fail, and nothing else"
  else
    fail "selftest: the 1e-10 copy fails on '$got' (exit $rc), not on T, Tw (wall) and mdot_pg (seb) alone"
  fi
  [ $fails = 0 ] && echo PASS || { echo FAIL; exit 1; }
  exit 0
fi

run "$D/w1" 1 || { echo "FAIL"; exit 1; }
for c in s4map:s1 w4:w1; do
  name=${c%%:*}; ref=${c##*:}
  run "$D/$name" 4 || continue
  got=$(grep -o 'Interface over MPI *[0-9]* of [0-9]*' "$D/$name/run.log" | awk '{print $4" of "$6}')
  [ "$got" = "150 of 150" ] && pass "$name: $got interface entries crossed ranks" \
                            || fail "$name: '$got' interface entries crossed ranks, not 150 of 150"
  out=$(python3 "$HERE/compare_307.py" "$D/$ref" "$D/$name"); rc=$?
  echo "$out" | sed "s/^\(PASS\|FAIL\)  /\1  $name vs $ref: /"
  [ $rc = 0 ] || fails=$((fails+1))
  n=0; bad=""; extra=""
  for f in "$D/$ref/OUTPUT"/*; do
    n=$((n+1)); cmp -s "$f" "$D/$name/OUTPUT/$(basename "$f")" || bad="$bad $(basename "$f")"
  done
  for f in "$D/$name/OUTPUT"/*; do
    [ -e "$D/$ref/OUTPUT/$(basename "$f")" ] || extra="$extra $(basename "$f")"
  done
  if [ -z "$bad$extra" ]; then
    pass "$name: $n of $n OUTPUT files byte-identical to $ref's"
  else
    [ -n "$bad" ] && fail "$name: OUTPUT files not byte-identical to $ref's (or missing):$bad"
    [ -n "$extra" ] && fail "$name: OUTPUT files $ref does not have:$extra"
  fi
  nr=$(grep -c '\[hydra 307\]' "$D/$ref/run.log"); nn=$(grep -c '\[hydra 307\]' "$D/$name/run.log")
  if [ "$nr" -gt 0 ] && cmp -s <(grep '\[hydra 307\]' "$D/$ref/run.log") <(grep '\[hydra 307\]' "$D/$name/run.log"); then
    pass "$name: the $nr [hydra 307] lines identical to $ref's"
  else
    fail "$name: the [hydra 307] lines differ from $ref's ($nr in $ref, $nn in $name)"
  fi
done
[ $fails = 0 ] && echo PASS || { echo FAIL; exit 1; }
