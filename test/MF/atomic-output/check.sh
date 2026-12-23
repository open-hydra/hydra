#!/bin/bash
# check.sh <run-dir> <exe> <case-dir>
# [HYDRA-IO] atomic-output on the coupled walls of hydra-MF and hydra-AF: the flat plate <case-dir>
# (test/MF/flatplate-Tw/ks_kf_40, or AF's) for 40 coupling steps of one iteration each, the wall file OUTPUT/hydra-wall.tec
# written every 20 steps and at the end, one thread. One PASS / FAIL line per claim; exit 1 when one fails.
#  ref      : nothing planted: the run ends, OUTPUT/hydra-wall.tec written, no temporary file left
#  dir      : a directory at the wall file's temporary name (hydra-wall.part.tec): the run ends, every write of the wall
#             file warned ('[WARNING] OUTPUT/hydra-wall.tec was not written (status N)', N > 0), no hydra-wall.tec
#  false    : the same directory with atomic-output = false: no warning, hydra-wall.tec ref's byte for byte
#  leftover : regular files at hydra-wall-x.part.tec and hydra-wall.part.vtm (temporary names a killed run left) and
#             notes.part (no writer's): the two removed at the start, before the Coupling section of the log (the log
#             line counts them), the third kept
#  invalid  : atomic-output = sometimes: refused at the start, before any step
run=${1:?usage: check.sh <run-dir> <exe> <case-dir>}; exe=${2:?}; src=${3:?}
npass=0; nfail=0
ok() { npass=$((npass + 1)); echo "PASS  $*"; }
ko() { nfail=$((nfail + 1)); echo "FAIL  $*"; }
expect() { local label=$1; shift; if "$@"; then ok "$label"; else ko "$label"; fi; }
ended() { grep -q 'GAME OVER' "$1" && ! grep -q '\[ERROR' "$1"; }
mkdir -p "$run"

# mk <name> [sed edit]: the case's input.ini, INPUT/ and MESH/, 40 steps, the wall file every 20
mk() {
  local d=$run/$1
  rm -rf "$d"; mkdir -p "$d"; cp -rpL "$src/INPUT" "$src/MESH" "$src/input.ini" "$d/"
  sed -i -e 's/^N-coupling *=.*/N-coupling = 40/' -e 's/^coupling-diter *=.*/coupling-diter = 20/' \
         -e 's/^coupling-overwrite *=.*/coupling-overwrite = true/' "$d/input.ini"
  [ -n "${2:-}" ] && sed -i "$2" "$d/input.ini"
  echo "$d"
}
# go <dir> <command...>: the command in <dir> on a fresh OUTPUT/, then the run
go() {
  local d=$1; shift
  (cd "$d" && rm -rf OUTPUT && mkdir OUTPUT && "$@" && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited \
     && KMP_STACKSIZE=100M OMP_NUM_THREADS=1 timeout 600 "$exe" > run.log 2>&1)
}
warned() { grep -c '^ \[WARNING\] OUTPUT/hydra-wall.tec was not written (status [1-9][0-9]*)$' "$1"; }

d=$(mk ref); go "$d" true; rc=$?
expect "ref: the run ends (exit $rc)" ended "$d/run.log"
expect "ref: OUTPUT/hydra-wall.tec written" [ -f "$d/OUTPUT/hydra-wall.tec" ]
expect "ref: no temporary file left" [ -z "$(find "$d/OUTPUT" -name '*.part*')" ]
REF=$d/OUTPUT/hydra-wall.tec

d=$(mk dir); go "$d" mkdir OUTPUT/hydra-wall.part.tec; rc=$?
expect "dir: the run ends (exit $rc)" ended "$d/run.log"
n=$(warned "$d/run.log")
expect "dir: the wall file's writes warned ($n warnings, at least 2)" [ "$n" -ge 2 ]
expect "dir: no OUTPUT/hydra-wall.tec" [ ! -e "$d/OUTPUT/hydra-wall.tec" ]

d=$(mk false '/^\[HYDRA-IO\]/a atomic-output = false'); go "$d" mkdir OUTPUT/hydra-wall.part.tec; rc=$?
expect "false: the run ends (exit $rc)" ended "$d/run.log"
expect "false: no warning" [ "$(warned "$d/run.log")" = 0 ]
expect "false: OUTPUT/hydra-wall.tec ref's byte for byte" cmp -s "$REF" "$d/OUTPUT/hydra-wall.tec"

d=$(mk leftover)
go "$d" bash -c 'for f in hydra-wall-x.part.tec hydra-wall.part.vtm notes.part; do echo "left by a killed run" > OUTPUT/$f; done'
rc=$?
expect "leftover: the run ends (exit $rc)" ended "$d/run.log"
line=$(grep -nxE " \[(MF|AF)\] 2 temporary file\(s\) of the coupled walls a stopped run left in OUTPUT/ removed" "$d/run.log" | cut -d: -f1)
first=$(grep -n -m1 '^ *Coupling *$' "$d/run.log" | cut -d: -f1)
before() { [ -n "$line" ] && [ -n "$first" ] && [ "$line" -lt "$first" ]; }
expect "leftover: the two removed at the start (log line ${line:-none}, Coupling at ${first:-none})" before
expect "leftover: hydra-wall-x.part.tec and hydra-wall.part.vtm gone" \
  [ ! -e "$d/OUTPUT/hydra-wall-x.part.tec" -a ! -e "$d/OUTPUT/hydra-wall.part.vtm" ]
expect "leftover: notes.part kept" [ -f "$d/OUTPUT/notes.part" ]

d=$(mk invalid '/^\[HYDRA-IO\]/a atomic-output = sometimes'); go "$d" true; rc=$?
if [ $rc -ne 0 ] && grep -qF '[ERROR] [HYDRA-IO] atomic-output = sometimes is not one of true, nosync, false' "$d/run.log" \
   && [ ! -e "$d/OUTPUT/hydra-wall.tec" ]; then ok "invalid: refused at the start (exit $rc), no wall file"
else ko "invalid: exit $rc; expected the refusal before any step (see $d/run.log)"; fi

echo "== atomic-output ($(basename "$exe")): $npass passed, $nfail failed"
[ $nfail -eq 0 ] && [ $npass -gt 0 ]
