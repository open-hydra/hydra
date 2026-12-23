#!/bin/bash
# check.sh <run-dir> <exe>
# [HYDRA-IO] atomic-output: the mode of the coupler's own files and the default of the solvers. three-exchange's box (MOSE,
# ICE's phase drop, a time-accurate IGLOO's phase part), 20 coupling steps, one thread. In the legs marked *, a directory
# stands at the temporary name of one file of each solver (MOSE's gas-field.tec, ICE's drop-field.tec, IGLOO's
# part-source.tec) and of the coupler's two files (drop-coupling.tec, part-population.bin): a write under that name
# fails, and the warning '[WARNING] OUTPUT/<file> was not written (status N)' says which writers used a temporary name
# (MOSE names its field without the extension, after a second '/').
#  ref      : the key absent, nothing planted: the run ends, no temporary file left
#  default *: the key absent: the five files warned (true everywhere), the run ends, the other files ref's
#  false   *: [HYDRA-IO] atomic-output = false: no warning, every file ref's byte for byte (the coupler's files and the
#             solvers whose key is absent written in place: the value reached MOSE, ICE and IGLOO), IGLOO's log line
#  own     *: false, with atomic-output = true in [MOSE-IO], [ICE-IO] and [IGLOO-IO]: the solvers' files warned, not the
#             coupler's, which are ref's (a solver's own key takes precedence over the coupler's)
#  leftover : regular files at drop-coupling-x.part.tec, part-population-x.part.bin, gas-igloo-relaxation.part.bin (the
#             temporary names of the coupler's files a killed run left) and notes.part (no writer's): the three removed
#             before the first coupling step (the log line counts them), the fourth kept
#  invalid  : [HYDRA-IO] atomic-output = sometimes: refused at the start, before any step
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"

PLANT=(gas-field.part.tec drop-field.part.tec part-source.part.tec drop-coupling.part.tec part-population.part.bin)
LEFT=(drop-coupling-x.part.tec part-population-x.part.bin gas-igloo-relaxation.part.bin)

# mk <name> [sed edit of input.ini]: three-exchange's deck, 20 coupling steps
mk() {
  local d; d=$(variant "$1" "$cases/three-exchange")
  sed -i 's/^N-coupling *=.*/N-coupling     = 20/' "$d/input.ini"
  [ -n "${2:-}" ] && sed -i "$2" "$d/input.ini"
  echo "$d"
}
# go <dir> <planting command...>: run in <dir> after the command (in <dir>, on the fresh OUTPUT/)
go() {
  local d=$1; shift
  (cd "$d" && rm -rf OUTPUT && mkdir OUTPUT && "$@" && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited \
     && KMP_STACKSIZE=100M timeout 600 "$exe" > run.log 2>&1)
}
# warned <log>: the files the warnings name, sorted
warned() { sed -n 's/^ \[WARNING\] OUTPUT\/\/*\([^ ]*\) was not written (status [1-9][0-9]*)\(: .*\)\{0,1\}$/\1/p' "$1" | sort -u | tr '\n' ' '; }
# same_as_ref <dir> <file...>: each file of <dir>/OUTPUT equal to ref's
same_as_ref() {
  local d=$1 f bad=""; shift
  for f in "$@"; do cmp -s "$run/ref/OUTPUT/$f" "$d/OUTPUT/$f" || bad="$bad $f"; done
  [ -z "$bad" ] || { echo "    not ref's:$bad"; return 1; }
}
plant() { mkdir "${PLANT[@]/#/OUTPUT/}"; }

d=$(mk ref); go "$d" true; rc=$?
expect "ref: the run ends (exit $rc)" ended "$d/run.log"
REF=$(cd "$d/OUTPUT" && find . -maxdepth 1 -type f | sed 's|^\./||' | sort)
expect "ref: no temporary file left" [ -z "$(find "$d/OUTPUT" -name '*.part*')" ]
expect "ref: IGLOO takes the coupler's default (log line)" grep -qF '>> Output files: atomic-output = true (the default)' "$d/run.log"
for f in gas-field.tec drop-field.tec part-source.tec drop-coupling.tec part-population.bin; do
  expect "ref: OUTPUT/$f written" [ -f "$d/OUTPUT/$f" ]
done

d=$(mk default); go "$d" plant; rc=$?
expect "default: the run ends (exit $rc)" ended "$d/run.log"
w=$(warned "$d/run.log")
expect "default: warned [$w], expected drop-coupling.tec drop-field.tec gas-field part-population.bin part-source.tec" \
  [ "$w" = "drop-coupling.tec drop-field.tec gas-field part-population.bin part-source.tec " ]
expect "default: the files not warned are ref's" same_as_ref "$d" $(echo "$REF" | grep -vxE 'drop-coupling.tec|drop-field.tec|gas-field.tec|part-population.bin|part-source.tec')

d=$(mk false '/^\[HYDRA-IO\]/a atomic-output = false'); go "$d" plant; rc=$?
expect "false: the run ends (exit $rc)" ended "$d/run.log"
w=$(warned "$d/run.log")
expect "false: no warning (warned [$w])" [ -z "$w" ]
expect "false: every file ref's byte for byte" same_as_ref "$d" $REF
expect "false: IGLOO's log line of the coupler's value" grep -qF '>> Output files: atomic-output = false (the default)' "$d/run.log"

d=$(mk own '/^\[HYDRA-IO\]/a atomic-output = false
/^\[MOSE-IO\]/a atomic-output = true
/^\[ICE-IO\]/a atomic-output = true
/^\[MI2-Coupling\]/i [IGLOO-IO]
/^\[MI2-Coupling\]/i atomic-output = true'); go "$d" plant; rc=$?
expect "own: the deck holds [IGLOO-IO]" grep -qx '\[IGLOO-IO\]' "$d/input.ini"
expect "own: the run ends (exit $rc)" ended "$d/run.log"
w=$(warned "$d/run.log")
expect "own: warned [$w], expected drop-field.tec gas-field part-source.tec" [ "$w" = "drop-field.tec gas-field part-source.tec " ]
expect "own: the coupler's files ref's" same_as_ref "$d" drop-coupling.tec part-population.bin

d=$(mk leftover)
go "$d" bash -c 'for f in "$@"; do echo "left by a killed run" > "OUTPUT/$f"; done' _ "${LEFT[@]}" notes.part; rc=$?
expect "leftover: the run ends (exit $rc)" ended "$d/run.log"
line=$(grep -n "^ \[MI2\] 3 temporary file(s) of the coupler's files a stopped run left in OUTPUT/ removed$" "$d/run.log" | cut -d: -f1)
first=$(grep -n -m1 -- '--- Cycle 1' "$d/run.log" | cut -d: -f1)
before() { [ -n "$line" ] && [ -n "$first" ] && [ "$line" -lt "$first" ]; }
expect "leftover: the three removed before the first coupling step (line ${line:-none}, cycle 1 at ${first:-none})" before
gone=1; for f in "${LEFT[@]}"; do [ -e "$d/OUTPUT/$f" ] && gone=0; done
expect "leftover: ${LEFT[*]} gone" [ $gone = 1 ]
expect "leftover: notes.part kept" [ -f "$d/OUTPUT/notes.part" ]

d=$(mk invalid '/^\[HYDRA-IO\]/a atomic-output = sometimes'); go "$d" true; rc=$?
if [ $rc -ne 0 ] && grep -qF '[ERROR] [HYDRA-IO] atomic-output = sometimes is not one of true, nosync, false' "$d/run.log" \
   && ! grep -q -- '--- Cycle 1' "$d/run.log"; then ok "invalid: refused at the start (exit $rc)"
else ko "invalid: exit $rc; expected the refusal before any step (see $d/run.log)"; fi

finish
