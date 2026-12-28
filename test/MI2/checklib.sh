# checklib.sh: sourced by a case's check.sh, called as `check.sh <run-dir> <exe>` (run.sh does it).
# Sets run, exe and cases (test/MI2/cases), and gives:
#   ok <label> / ko <label>          one PASS / FAIL line
#   expect <label> <command...>      PASS when the command succeeds
#   variant <name> <base-dir>        $run/<name>, a fresh copy of the base case's input.ini, INPUT/ and MESH/
#   runin <dir>                      runs the executable in <dir> (log <dir>/run.log); returns its exit code;
#                                    behind $MI2_LAUNCH (e.g. "mpiexec -n 2") when it is set
#   ended <log>                      the run ended: GAME OVER, no [ERROR]
#   rank_legs <prefix> <case-dir> <blocks> <expect> <ranks>...
#                                    the rank gate of a deck (an MPI build): <case-dir> run on 1 rank and on each rank
#                                    count as $run/<prefix>r<n>, behind $MI2_MPIEXEC (default mpiexec), one thread per
#                                    rank unless OMP_NUM_THREADS is set; each run ends, each run on several ranks prints
#                                    MOSE's partition of the <blocks> blocks over them (a serial binary under mpiexec
#                                    decomposes nothing), and every file of OUTPUT/, every report line, the counts and
#                                    the balances at the end of the run equal one rank's (rank_compare.py, tol 0), the
#                                    files and parts the deck gives being those the file <expect> names
#   finish                           the summary line; exit 1 when a claim failed or none passed
run=${1:?usage: check.sh <run-dir> <exe>}; exe=${2:?usage: check.sh <run-dir> <exe>}
cases=$(cd "$(dirname "${BASH_SOURCE[0]}")/cases" && pwd)
npass=0; nfail=0
mkdir -p "$run"

ok() { npass=$((npass + 1)); echo "PASS  $*"; }
ko() { nfail=$((nfail + 1)); echo "FAIL  $*"; }
expect() { local label=$1; shift; if "$@"; then ok "$label"; else ko "$label"; fi; }

variant() {
  local d=$run/$1
  rm -rf "$d"; mkdir -p "$d"
  cp -rpL "$2/INPUT" "$2/input.ini" "$d/"
  if [ -d "$2/MESH" ]; then cp -rpL "$2/MESH" "$d/"; fi
  echo "$d"
}

runin() {
  (cd "$1" && rm -rf OUTPUT && mkdir OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited \
     && KMP_STACKSIZE=100M timeout "${RUN_TIMEOUT:-3600}" ${MI2_LAUNCH:-} "$exe" > run.log 2>&1)
}

ended() { grep -q 'GAME OVER' "$1" && ! grep -q '\[ERROR' "$1"; }

rank_legs() {
  local p=$1 src=$2 nb=$3 want=$4 mpx=${MI2_MPIEXEC:-mpiexec} r d; shift 4
  [ -f "$want" ] || { ko "${p}r*: no expectation file $want"; return; }
  command -v "$mpx" > /dev/null || { ko "${p}r*: no $mpx on PATH: load the MPI environment"; return; }
  for r in 1 "$@"; do
    d=$(variant "${p}r$r" "$src")
    OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} MI2_LAUNCH="$mpx -n $r" runin "$d"
    expect "${p}r$r: the run ends" ended "$d/run.log"
    [ "$r" -gt 1 ] && expect "${p}r$r: MOSE's partition, $nb blocks over $r ranks" \
      grep -q "MPI partition: $nb blocks over $r ranks" "$d/run.log"
  done
  for r in "$@"; do
    expect "${p}r$r = ${p}r1: OUTPUT/ and [MI2-report] byte for byte" \
      python3 "$(dirname "$cases")/rank_compare.py" "$run/${p}r1" "$run/${p}r$r" 0 --expect "$want"
  done
}

finish() {
  echo "== $(basename "$(dirname "$(readlink -f "${BASH_SOURCE[1]}")")"): $npass passed, $nfail failed"
  [ $nfail -eq 0 ] && [ $npass -gt 0 ]
  exit
}
