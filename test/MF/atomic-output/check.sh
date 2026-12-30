#!/bin/bash
# check.sh <run-dir> <exe> <case-dir>
# [HYDRA-IO] atomic-output on hydra-MF and hydra-AF: the flat plate <case-dir> (test/MF/flatplate-Tw/ks_kf_40, or AF's)
# for 40 coupling steps of one iteration each, the wall file OUTPUT/hydra-wall.tec written every 20 steps and at the end,
# the solvers' fields (<phase>-field.tec of the gas solver, MOSE or ARES, and of FUSS) at the end, one thread. In the
# legs marked *, a directory stands at the temporary names of the wall file (hydra-wall.part.tec) and of each field
# (<phase>-field.part.tec): a write under that name fails and is warned, '[WARNING] OUTPUT/<file> was not written
# (status N)', N > 0 (a field too: OUTPUT/<phase>-field.tec). One PASS / FAIL line per claim.
#  ref      : nothing planted: the run ends, the wall file and the fields written, no temporary file left
#  dir     *: the key absent: every write of the wall file warned, each field warned (true everywhere), none of them on
#             disk
#  false   *: atomic-output = false: no warning, the wall file and the fields ref's byte for byte (the coupler's value
#             reached both solvers)
#  own     *: false, with atomic-output = true in the gas solver's and FUSS's [<solver>-IO]: the fields warned, not the
#             wall file, which is ref's (a solver's own key takes precedence over the coupler's)
#  leftover : regular files at hydra-wall-x.part.tec and hydra-wall.part.vtm (temporary names a killed run left) and
#             notes.part (no writer's): the two removed at the start, before the Coupling section of the log (the log
#             line counts them), the third kept
#  late     : a regular file planted at hydra-wall-late.part.tec while the run is held after its set-up (stopped at
#             the log line 'Coupling'): removed at the normal end, the log line after the Coupling section counts it
#  vtk      : coupling-format = vtk ascii, 20 steps: the wall written twice (step 20 and the end) as hydra-wall.vtm and
#             its block files under OUTPUT/vtk/; every block file the .vtm names is there and whole (it ends the
#             VTKFile element) and spans its wall block (its extent, the cells of the block in each direction, those of
#             ref's hydra-wall.tec zone of that name), OUTPUT/vtk/ holds those only, no temporary file left
#  invalid  : atomic-output = sometimes: refused at the start, before any step
run=${1:?usage: check.sh <run-dir> <exe> <case-dir>}; exe=${2:?}; src=${3:?}
case $(basename "$exe") in *AF*) GAS=ARES;; *) GAS=MOSE;; esac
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
# warned <log> [name]: the number of warnings on OUTPUT/<name>; without a name the names warned, sorted, unique
warned() {
  local names
  names=$(sed -n 's/^ \[WARNING\] OUTPUT\/\([^ ]*\) was not written (status [1-9][0-9]*)\(: .*\)\{0,1\}$/\1/p' "$1")
  if [ -n "${2:-}" ]; then echo "$names" | grep -cx -- "$2"; else echo "$names" | grep . | sort -u | tr '\n' ' '; fi
}
plant() { mkdir OUTPUT/hydra-wall.part.tec; for f in $FIELDS; do mkdir "OUTPUT/${f%.tec}.part.tec"; done; }
same() { local d=$1 f bad=""; shift; for f in "$@"; do cmp -s "$run/ref/OUTPUT/$f" "$d/OUTPUT/$f" || bad="$bad $f"; done
         [ -z "$bad" ] || { echo "    not ref's:$bad"; return 1; }; }

d=$(mk ref); go "$d" true; rc=$?
expect "ref: the run ends (exit $rc)" ended "$d/run.log"
expect "ref: OUTPUT/hydra-wall.tec written" [ -f "$d/OUTPUT/hydra-wall.tec" ]
expect "ref: no temporary file left" [ -z "$(find "$d/OUTPUT" -name '*.part*')" ]
FIELDS=$(cd "$d/OUTPUT" && ls | grep -- '-field\.tec$' | tr '\n' ' ')
SORTED=$(echo $FIELDS | tr ' ' '\n' | sort | tr '\n' ' ')
expect "ref: the two solvers' fields written ($FIELDS)" [ "$(echo $FIELDS | wc -w)" = 2 ]

d=$(mk dir); go "$d" plant; rc=$?
expect "dir: the run ends (exit $rc)" ended "$d/run.log"
n=$(warned "$d/run.log" hydra-wall.tec)
expect "dir: the wall file's writes warned ($n warnings, at least 2)" [ "$n" -ge 2 ]
w=$(warned "$d/run.log")
expect "dir: warned [$w], expected the fields ${SORTED}and hydra-wall.tec" [ "$w" = "$(echo $SORTED hydra-wall.tec | tr ' ' '\n' | sort | tr '\n' ' ')" ]
gone=1; for f in hydra-wall.tec $FIELDS; do [ -e "$d/OUTPUT/$f" ] && gone=0; done
expect "dir: neither the wall file nor a field on disk" [ $gone = 1 ]

d=$(mk false '/^\[HYDRA-IO\]/a atomic-output = false'); go "$d" plant; rc=$?
expect "false: the run ends (exit $rc)" ended "$d/run.log"
expect "false: no warning (warned [$(warned "$d/run.log")])" [ -z "$(warned "$d/run.log")" ]
expect "false: the wall file and the fields ref's byte for byte" same "$d" hydra-wall.tec $FIELDS

d=$(mk own "/^\[HYDRA-IO\]/a atomic-output = false
/^\[$GAS-IO\]/a atomic-output = true
/^\[FUSS-IO\]/a atomic-output = true"); go "$d" plant; rc=$?
expect "own: the run ends (exit $rc)" ended "$d/run.log"
w=$(warned "$d/run.log")
expect "own: warned [$w], expected the fields $SORTED" [ "$w" = "$SORTED" ]
expect "own: the wall file ref's" same "$d" hydra-wall.tec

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

# held <dir> <regex> <file...>: the run in <dir>; at the first log line matching <regex> the solver (with its timeout,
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
     && { KMP_STACKSIZE=100M OMP_NUM_THREADS=1 timeout 600 "$exe" 2>&1 & echo $! > timeout.pid; wait $!; } \
     | awk -v m="$m" '{print; fflush()} !h && $0 ~ m {h = 1; system("sh ./plant.sh")}' > run.log)
}
d=$(mk late); held "$d" '^ *Coupling *$' hydra-wall-late.part.tec
expect "late: the file planted while the run was going" [ -f "$d/planted" ]
expect "late: the run ends" ended "$d/run.log"
first=$(grep -n -m1 '^ *Coupling *$' "$d/run.log" | cut -d: -f1)
line=$(grep -nxE " \[(MF|AF)\] 1 temporary file\(s\) of the coupled walls a stopped run left in OUTPUT/ removed" "$d/run.log" | cut -d: -f1)
after() { [ -n "$line" ] && [ -n "$first" ] && [ "$line" -gt "$first" ]; }
expect "late: removed at the end (log line ${line:-none}, Coupling at ${first:-none})" after
expect "late: hydra-wall-late.part.tec gone" [ ! -e "$d/OUTPUT/hydra-wall-late.part.tec" ]

d=$(mk vtk '/^\[HYDRA-IO\]/a coupling-format = vtk ascii
s/^N-coupling *=.*/N-coupling = 20/'); go "$d" true; rc=$?
expect "vtk: the run ends (exit $rc)" ended "$d/run.log"
expect "vtk: two writes (the outputs of step 20 and of the end)" \
  eval "grep -q -- '^ *--- Output at coupling step 20 ' $d/run.log && grep -q -- '^ *--- End of run: final output' $d/run.log"
named=$(sed -n 's/.*file="\([^"]*\)".*/\1/p' "$d/OUTPUT/hydra-wall.vtm" 2>/dev/null | sort)
whole=1; for f in $named; do tail -c 200 "$d/OUTPUT/$f" 2>/dev/null | grep -q '</VTKFile>' || whole=0; done
expect "vtk: hydra-wall.vtm names $(echo $named | wc -w) block file(s), each there and whole" \
  eval "[ -n \"$named\" ] && [ $whole = 1 ]"
held_files=$(cd "$d/OUTPUT" && find vtk -type f | sort)
expect "vtk: OUTPUT/vtk/ holds the named files only ($(echo $held_files))" [ "$held_files" = "$named" ]
# The extent of each block file, from 0 to the cells of its wall block in each direction: the nodes - 1 of the zone of
# the same name in ref's hydra-wall.tec, which the Tecplot writer sizes by the mesh array (not by the block's Ni, Nj,
# Nk, by which the vtk writer sizes the file); the block's name is its file's, hydra-wall<name>.vts or .b.vts
for f in $named; do
  b=${f##*/}; b=${b#hydra-wall}; b=${b%.vts}; b=${b%.b}
  want=$(awk -F', *' -v n="$b" '$1 ~ /^ *ZONE/ { t = $1; sub(/^ *ZONE *T *= */, "", t)
           if (t == n) { for (i = 2; i <= NF; i++) if ($i ~ /^[IJK]=[0-9]+$/) d[substr($i, 1, 1)] = substr($i, 3)
                         if (("I" in d) && ("J" in d) && ("K" in d)) print 0, d["I"] - 1, 0, d["J"] - 1, 0, d["K"] - 1
                         exit } }' "$run/ref/OUTPUT/hydra-wall.tec" 2>/dev/null)
  got=$(sed -n 's/.*WholeExtent="\([^"]*\)".*/\1/p' "$d/OUTPUT/$f" 2>/dev/null | head -1 | tr -d '+' | awk '{$1 = $1; print}')
  expect "vtk: $f extent [$got], its wall block's [$want]" eval "[ -n \"$want\" ] && [ \"$got\" = \"$want\" ]"
done
expect "vtk: no temporary file left" [ -z "$(find "$d/OUTPUT" -name '*.part*')" ]
expect "vtk: no warning (warned [$(warned "$d/run.log")])" [ -z "$(warned "$d/run.log")" ]

d=$(mk invalid '/^\[HYDRA-IO\]/a atomic-output = sometimes'); go "$d" true; rc=$?
if [ $rc -ne 0 ] && grep -qF '[ERROR] [HYDRA-IO] atomic-output = sometimes is not one of true, nosync, false' "$d/run.log" \
   && [ ! -e "$d/OUTPUT/hydra-wall.tec" ]; then ok "invalid: refused at the start (exit $rc), no wall file"
else ko "invalid: exit $rc; expected the refusal before any step (see $d/run.log)"; fi

echo "== atomic-output ($(basename "$exe")): $npass passed, $nfail failed"
[ $nfail -eq 0 ] && [ $npass -gt 0 ]
