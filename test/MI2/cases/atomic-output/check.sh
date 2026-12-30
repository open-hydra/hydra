#!/bin/bash
# check.sh <run-dir> <exe>
# [HYDRA-IO] atomic-output: the mode of the coupler's own files and the default of the solvers. three-exchange's box (MOSE,
# ICE's phase drop, a time-accurate IGLOO's phase part), 20 coupling steps, one thread. In the legs marked *, a directory
# stands at the temporary name of one file of each solver (MOSE's gas-field.tec, ICE's drop-field.tec, IGLOO's
# part-source.tec) and of the coupler's two files (drop-coupling.tec, part-population.bin): a write under that name
# fails, and the warning '[WARNING] OUTPUT/<file> was not written (status N)' says which writers used a temporary name
# (a solver's field too: OUTPUT/gas-field.tec).
#  ref      : the key absent, nothing planted: the run ends, no temporary file left
#  default *: the key absent: the five files warned (true everywhere), the run ends, the other files ref's
#  false   *: [HYDRA-IO] atomic-output = false: no warning, every file ref's byte for byte (the coupler's files and the
#             solvers whose key is absent written in place: the value reached MOSE, ICE and IGLOO), IGLOO's log line
#  own     *: false, with atomic-output = true in [MOSE-IO], [ICE-IO] and [IGLOO-IO]: the solvers' files warned, not the
#             coupler's, which are ref's (a solver's own key takes precedence over the coupler's)
#  leftover : regular files at drop-coupling-x.part.tec, part-population-x.part.bin, gas-igloo-relaxation.part.bin (the
#             temporary names of the coupler's files a killed run left) and notes.part (no writer's): the three removed
#             before the first coupling step (the log line counts them), the fourth kept
#  late     : regular files planted while the run is held after its set-up (stopped at the log line '--- Cycle 1'):
#             drop-coupling-late.part.tec, part-population-late.part.bin (the coupler's stems) and
#             part-source-late.part.tec (IGLOO's): removed at the normal end, the coupler's line (2) and IGLOO's (1)
#             after the marker '--- End of run: final output'
#  invalid  : [HYDRA-IO] atomic-output = sometimes: refused at the start, before any step
#  empty   *: [HYDRA-IO] atomic-output = (no value): taken as absent, as a key whose value does not parse: the five
#             files warned, as in default
#  reread  *: atomic-output = false, input.ini read again at every coupling step (ini-diter = 1), the run held after
#             its set-up (at '--- Cycle 1') and the key set to true: the coupler's two files warned, the solvers' not
#             (a re-read sets the coupler's next writes; each solver keeps the default it took at set-up)
#  reread-empty *: the same, the key left without a value: it keeps its value (false), as at the start a key without
#             a value is the absent key: no warning, every file ref's byte for byte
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
warned() { sed -n 's/^ \[WARNING\] OUTPUT\/\([^ ]*\) was not written (status [1-9][0-9]*)\(: .*\)\{0,1\}$/\1/p' "$1" | sort -u | tr '\n' ' '; }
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
expect "default: warned [$w], expected drop-coupling.tec drop-field.tec gas-field.tec part-population.bin part-source.tec" \
  [ "$w" = "drop-coupling.tec drop-field.tec gas-field.tec part-population.bin part-source.tec " ]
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
expect "own: warned [$w], expected drop-field.tec gas-field.tec part-source.tec" [ "$w" = "drop-field.tec gas-field.tec part-source.tec " ]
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

# held <dir> <marker> <file...>: the run in <dir>; at the first log line holding <marker> the solver (with its timeout,
# one process group) is stopped, the files planted in OUTPUT/, the solver continued; <dir>/planted when it was running
held() {
  local d=$1 m=$2; shift 2
  printf '%s\n' "$@" > "$d/late.txt"
  cat > "$d/plant.sh" << 'EOS'
g=$(cat timeout.pid); kill -STOP -- "-$g" 2>/dev/null || exit 0
while read -r f; do echo "planted while the run was going" > "OUTPUT/$f"; done < late.txt
echo "$g" > planted; kill -CONT -- "-$g"
EOS
  (cd "$d" && rm -rf OUTPUT && mkdir OUTPUT && rm -f planted && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited \
     && { KMP_STACKSIZE=100M timeout 600 "$exe" 2>&1 & echo $! > timeout.pid; wait $!; } \
     | awk -v m="$m" '{print; fflush()} !h && index($0, m) {h = 1; system("sh ./plant.sh")}' > run.log)
}
LATE=(drop-coupling-late.part.tec part-population-late.part.bin part-source-late.part.tec)
d=$(mk late); held "$d" '--- Cycle 1' "${LATE[@]}"
expect "late: the files planted while the run was going" [ -f "$d/planted" ]
expect "late: the run ends" ended "$d/run.log"
end=$(grep -n -m1 -- '--- End of run: final output' "$d/run.log" | cut -d: -f1)
mi2=$(grep -n "^ \[MI2\] 2 temporary file(s) of the coupler's files a stopped run left in OUTPUT/ removed$" "$d/run.log" | cut -d: -f1)
igl=$(grep -n "^ \[IGLOO\] 1 temporary file(s) a stopped run left in OUTPUT/ removed$" "$d/run.log" | cut -d: -f1)
after() { [ -n "$end" ] && [ -n "$1" ] && [ "$1" -gt "$end" ]; }
expect "late: the coupler's two removed at the end (log line ${mi2:-none}, end of run at ${end:-none})" after "$mi2"
expect "late: IGLOO's removed at the end (log line ${igl:-none}, end of run at ${end:-none})" after "$igl"
gone=1; for f in "${LATE[@]}"; do [ -e "$d/OUTPUT/$f" ] && gone=0; done
expect "late: ${LATE[*]} gone" [ $gone = 1 ]

d=$(mk invalid '/^\[HYDRA-IO\]/a atomic-output = sometimes'); go "$d" true; rc=$?
if [ $rc -ne 0 ] && grep -qF '[ERROR] [HYDRA-IO] atomic-output = sometimes is not one of true, nosync, false' "$d/run.log" \
   && ! grep -q -- '--- Cycle 1' "$d/run.log"; then ok "invalid: refused at the start (exit $rc)"
else ko "invalid: exit $rc; expected the refusal before any step (see $d/run.log)"; fi

d=$(mk empty '/^\[HYDRA-IO\]/a atomic-output ='); go "$d" plant; rc=$?
expect "empty: the deck holds the key without a value" grep -qx 'atomic-output =' "$d/input.ini"
expect "empty: the run ends (exit $rc)" ended "$d/run.log"
w=$(warned "$d/run.log")
expect "empty: warned [$w], expected the five of default" \
  [ "$w" = "drop-coupling.tec drop-field.tec gas-field.tec part-population.bin part-source.tec " ]

# edited <dir> <marker> <sed script> <planting command...>: the run in <dir> after the planting command (in <dir>, on the
# fresh OUTPUT/); at the first log line holding <marker> the solver is stopped, input.ini edited by the sed script, the
# solver continued; <dir>/edited holds the number of lines the edit changed (none when the run was not held)
edited() {
  local d=$1 m=$2; printf '%s\n' "$3" > "$1/edit.sed"; shift 3
  cat > "$d/edit.sh" << 'EOS'
g=$(cat timeout.pid); kill -STOP -- "-$g" 2>/dev/null || exit 0
cp input.ini input.before; sed -i -f edit.sed input.ini
diff input.before input.ini | grep -c '^>' > edited; kill -CONT -- "-$g"
EOS
  (cd "$d" && rm -rf OUTPUT && mkdir OUTPUT && rm -f edited && "$@" && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited \
     && { KMP_STACKSIZE=100M timeout 600 "$exe" 2>&1 & echo $! > timeout.pid; wait $!; } \
     | awk -v m="$m" '{print; fflush()} !h && index($0, m) {h = 1; system("sh ./edit.sh")}' > run.log)
}
REREAD='/^\[HYDRA-IO\]/a atomic-output = false
s/^ini-diter *=.*/ini-diter = 1/'
d=$(mk reread "$REREAD"); edited "$d" '--- Cycle 1' 's/^atomic-output = false$/atomic-output = true/' plant
expect "reread: the deck re-reads input.ini at every step" grep -qx 'ini-diter = 1' "$d/input.ini"
expect "reread: the key set to true while the run was held (lines changed: $(cat "$d/edited" 2>/dev/null))" \
  [ "$(cat "$d/edited" 2>/dev/null)" = 1 ]
expect "reread: the run ends" ended "$d/run.log"
w=$(warned "$d/run.log")
expect "reread: warned [$w], expected the coupler's drop-coupling.tec part-population.bin" \
  [ "$w" = "drop-coupling.tec part-population.bin " ]
d=$(mk reread-empty "$REREAD"); edited "$d" '--- Cycle 1' 's/^atomic-output = false$/atomic-output =/' plant
expect "reread-empty: the key emptied while the run was held (lines changed: $(cat "$d/edited" 2>/dev/null))" \
  [ "$(cat "$d/edited" 2>/dev/null)" = 1 ]
expect "reread-empty: the run ends" ended "$d/run.log"
w=$(warned "$d/run.log")
expect "reread-empty: no warning (warned [$w]): false kept" [ -z "$w" ]
expect "reread-empty: every file ref's byte for byte" same_as_ref "$d" $REF

finish
