#!/bin/bash
# check.sh <run-dir> <exe>
# A MOSE + ICE restart inside hydra-MI2 ([MOSE-Parameters] and [ICE-Parameters] newrun = false) goes on as the
# run in one go, every value equal (1 thread). ICE's field file does not hold what its last coupling step hands the
# gas (the source of its last step's stages) nor what its next step starts from (the relaxation times that bound its
# steps): MI2 writes them, OUTPUT/<ICE prefix>coupling.tec, at the end of every coupling
# step that leaves both solvers' fields on disk and at the end of the run, and an ICE restart reads them back.
# Restarts judged against the run in one go (restart.py):
#  jpl     : validation/JPL-Eulerian-20micron, MOSE and ICE steady, coupling steps of 100 and 50 iterations (2 + 2 against 4):
#            ICE's source alone;
#  odd     : the jpl leg with sol-diter 300 (MOSE) and 150 (ICE), which divide neither part's iterations: the end of
#            part 1 is no output iteration, and its final fields are still written and restarted from;
#  removal : ice-burnout-steady with MOSE steady and ICE time-accurate (first order, cfl 0.4, K-burn x100) in
#            alternate cycles, MOSE-iter 100 0, ICE-iter 0 50 (4 cycles + 4 against 8): the removals ICE stores and the
#            time they were made over (goneRate), ICE's source averaged over its block;
#  kill    : the jpl case run for 6 coupling steps with outputs at the step ends only, killed (kill -9 of its PID) in
#            the MOSE block of step 3 or later: restarted for the steps left, it equals the run of 6 in one go, the
#            residual histories included (each solver drops the rows the killed run wrote past its restart iteration).
# The end of each run is its end-of-run output: no history holds an iteration twice in a row, each solver's output
# number is its iterations // sol-diter. Every run: GAME OVER, no error line, exit 0.
# A restart that cannot be continued exactly stops when it continues a time-accurate run: a cycle in which ICE (or
# IGLOO) iterates is time-accurate and the solver that keeps that time resumed its counters (MOSE for the gas, ICE for
# its own clock). Otherwise one warning and a completed run; and a restart whose ICE iterates in no cycle stops (the
# hand-off would be the gas's only source of ICE). Each stop names its way out, which the gate follows literally
# (restart.py way_out: keep a copy of the initial condition, copy each field there, set the keys it names) and
# expects a clean new run. ICE's hand-off cannot be used when:
#  midstep : (out of step) the kill leg with MOSE outputs in the middle of a step (sol-diter 50), killed after a MOSE
#            output in the middle of step 3 or later (250, 350, ...); steady: a warning, the hand-off unused, completes;
#  kind    : (counters not resumed) ice-burnout-steady run steady (2 cycles), restarted with ICE time-accurate: a new
#            time-accurate ICE run, a warning, completes;
#  stale   : a new run (newrun = true) in an OUTPUT/ holding jpl part 1's files removes their hand-off; killed after
#            ICE's output of iteration 100 (the stale file's), its restart never reads it: steady, a warning, completes;
#  stale-refused: a new run refused at set-up (MOSE and ICE together in physical time, with several iterations per step) keeps the earlier hand-off;
#  missing : (missing) the jpl restart without part-coupling.tec: steady, a warning naming the file, completes;
#  first-coincidence: (missing) jpl with MOSE sol-diter 150 (no step end with both outputs before 300), killed after
#            MOSE's output of 150: no hand-off on disk; steady, a warning, completes;
#  truncated, mesh, layout: (not of this run) the jpl hand-off cut to half its bytes, with a coordinate moved, with a
#            variable renamed: steady, a warning, completes;
#  kill-write: jpl run killed (kill -9) during the write of step 2's hand-off (its temporary file a FIFO the gate
#            reads from): step 1's hand-off stays whole; restarted, out of step with step 2's fields, a warning;
#  sol-overwrite: jpl with sol-overwrite = false: part 1's end, a restart killed after numbered outputs; part 1's
#            hand-off stays; restarted again it is read and the run equals the restart that was not killed;
#  missing-ta, truncated-ta, layout-ta, outofstep-ta: the removal leg's part 1 (ICE time-accurate) without its
#            hand-off, cut, renamed, with its MOSE iteration changed: stops, names the way out; followed, runs clean
#            (missing-ta-way-out);
#  vtk-ta  : the same with sol-format = vtk ascii: the way out copies the .vtm and its block files and sets ic-format;
#  missing-gas-ta: ice-burn (MOSE and ICE time-accurate) without its hand-off: stops on the gas's clock;
#  zero-missing: the jpl restart with ICE-iter 0 and no hand-off: stops (ICE iterates in no cycle);
#  zero    : the jpl restart with ICE-iter 0: ICE writes no end-of-run output (its field and history as part 1 left
#            them);
# A restart with IGLOO is a new IGLOO start (IGLOO keeps no parcels and no sources from one run to the next): it stops
# when a cycle in which IGLOO iterates is time-accurate (MOSE's time-accurate key on, MOSE iterating in the schedule;
# or ICE iterating in that cycle with its own key on), one warning and a completed run otherwise, nothing when no cycle
# runs IGLOO:
#  igloo       : igloo-evap (MOSE time-accurate + IGLOO) restarted: stops before any iteration, names the way out
#                (the field as the initial condition, newrun = true), the fields as part 1 left them; the way out
#                followed (each field copied as the message says, newrun = true) runs clean (igloo-way-out);
#  igloo-steady: validation/evap-box (MOSE steady + IGLOO) restarted: one warning, the run completes;
#  igloo-ta-from-steady: validation/evap-box restarted with MOSE time-accurate (counters not resumed): a new run, one
#                warning, the run completes;
#  igloo-off   : igloo-evap with IGLOO-coupling none: no stop, no warning;
#  mixed       : igloo-al with MOSE steady and ICE time-accurate (MOSE + IGLOO, then ICE alone): IGLOO in
#                MOSE's steady cycle, one warning, the run completes (ICE's hand-off read); with IGLOO moved to ICE's
#                cycle (mixed-ice) it stops on ICE's key, and its way out (both fields) runs clean;
#  3solver     : validation/JPL-3solver-20micron (steady), 1 coupling step restarted for 1 more: ICE's hand-off read, IGLOO's
#                warning, the run completes.
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd)
M=100; K=50
IGW='newrun = false with IGLOO: IGLOO keeps no parcels and no sources'
IGS='newrun = false with IGLOO, and IGLOO iterates in cycle'
READ='ICE restarts with what its last coupling step handed the gas, from OUTPUT/part-coupling.tec'
HOW="ICE's hand-off is not used: "
HOS='ICE restarts ([ICE-Parameters] newrun = false) and its hand-off cannot be used: '

sched() {  # sched <input.ini> <N-coupling> <MOSE-iter> <ICE-iter>
  sed -i -e "s/^N-coupling *=.*/N-coupling    = $2/" -e "s/^MOSE-iter *=.*/MOSE-iter     = $3/" \
         -e "s/^ICE-iter *=.*/ICE-iter      = $4/" "$1"; }
mk() {  # mk <case> <name> <N-coupling> <MOSE-iter> <ICE-iter> <MOSE sol-diter> <ICE sol-diter> [ini sed] [phase file sed]
  local d=$run/$2; rm -rf "$d"; mkdir -p "$d"; cp -rpL "$1/INPUT" "$1/MESH" "$1/input.ini" "$d/"
  sched "$d/input.ini" "$3" "$4" "$5"
  [ -n "${8:-}" ] && sed -i "$8" "$d/input.ini"
  [ -n "${9:-}" ] && sed -i "$9" "$d/INPUT/part-phase.txt"
  awk -v m="$6" -v k="$7" '/^\[/ {s=$0} /^sol-diter/ && s=="[MOSE-IO]" {$0="sol-diter     = " m}
                           /^sol-diter/ && s=="[ICE-IO]" {$0="sol-diter   = " k} {print}' "$d/input.ini" > "$d/ini" &&
    mv "$d/ini" "$d/input.ini"
  echo "$d"; }
go() {  # go <dir> <log>: run in <dir> (OUTPUT/ kept), 1 thread; exit status
  ( cd "$1" && mkdir -p OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited &&
    export KMP_STACKSIZE=100M OMP_NUM_THREADS=1 && echo "# exe=$exe threads=1 start=$(date -Is)" > "$2" &&
    if [ -x /usr/bin/time ]; then /usr/bin/time -f "# wall=%e s  maxrss=%M kB" "$exe" >> "$2" 2>&1
    else "$exe" >> "$2" 2>&1; fi )
  local rc=$?; echo "# exit=$rc end=$(date -Is)" >> "$2"; return $rc; }
restart() {  # restart <part-1 run dir> <dir> <N-coupling> <MOSE-iter> <ICE-iter> [file to remove]: newrun = false, run
  rm -rf "$2"; cp -rp "$1" "$2"; sched "$2/input.ini" "$3" "$4" "$5"; [ -n "${6:-}" ] && rm -f "$2/$6"
  sed -i -e '/^\[MOSE-Parameters\]/a newrun = false' -e '/^\[ICE-Parameters\]/a newrun = false' "$2/input.ini"
  go "$2" "$run/$(basename "$2").log"; }
bad_lines() { grep -c -e '\[ERROR\]' -e 'STOP' -e 'p<0 detected' -e 'NaN' -e 'ABORT:' "$1"; }
clean() {  # clean <name> <log> <exit>
  local bad; bad=$(bad_lines "$2")
  if [ "$3" = 0 ] && grep -q 'GAME OVER' "$2" && [ "$bad" = 0 ]; then ok "$1: clean run (GAME OVER, no error line, exit 0, $(grep -o 'wall=[0-9.]* s' "$2"))"
  else ko "$1: run not clean (exit=$3, GAME OVER $(grep -c 'GAME OVER' "$2"), error lines $bad: $(grep -m2 -e '\[ERROR\]' -e 'STOP' -e 'p<0 detected' -e 'NaN' "$2" | tr '\n' ' '))"; fi; }
refused() {  # refused <name> <log> <exit> <message>: the run stops on the message, before GAME OVER
  if [ "$3" != 0 ] && grep -qF -- "$4" "$2" && ! grep -q 'GAME OVER' "$2"; then ok "$1: refused (exit $3): $(grep -m1 -F -- "$4" "$2" | cut -c1-150)"
  else ko "$1: not refused as expected (exit=$3, GAME OVER $(grep -c 'GAME OVER' "$2"), message found $(grep -cF -- "$4" "$2"))"; fi; }
warned() {  # warned <name> <log> <exit> <warning> [text that must be absent]: one warning, the run completes
  local n; n=$(grep -cF -- "$4" "$2")
  if [ "$3" = 0 ] && [ "$n" = 1 ] && grep -q 'GAME OVER' "$2" && [ "$(bad_lines "$2")" = 0 ] && \
     { [ -z "${5:-}" ] || ! grep -qF -- "$5" "$2"; }; then ok "$1: one warning, the run completes: $(grep -m1 -F -- "$4" "$2" | cut -c1-140)"
  else ko "$1: expected one warning and a completed run (exit=$3, warnings $n, GAME OVER $(grep -c 'GAME OVER' "$2"), error lines $(bad_lines "$2")${5:+, \"$5\" $(grep -cF -- "$5" "$2")})"; fi; }
judge() {  # judge <mode> <args...>: the .py's lines counted; a crash counts as a failure
  local out rc; out=$(python3 -B "$here/restart.py" "$@" 2>&1); rc=$?; echo "$out"
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  if [ $rc != 0 ] && [ "$(echo "$out" | grep -c '^FAIL')" = 0 ]; then ko "$1: the checks did not run (exit $rc)"; fi; }
auxv() {  # auxv <file> <key>: the value of a DATASETAUXDATA record (last one), empty if absent
  [ -f "$1" ] && tail -c 4000 "$1" | grep -a -o "DATASETAUXDATA $2 = \"[^\"]*\"" | tail -1 | sed 's/.*= "//; s/"$//'; }
inum() { awk -v x="${1:-}" 'BEGIN { if (x == "") print -1; else printf "%d\n", x + 0 }'; }
lastrow() { [ -s "$1" ] && tail -n 1 "$1" | awk 'END { print (NR ? $1 + 0 : -1) }' || echo -1; }
alive() { [ -e "/proc/$1" ] && ! grep -q '^State:.*zombie' "/proc/$1/status" 2>/dev/null; }
until_or_end() {  # until_or_end <pid> <seconds> <test command...>: poll every 0.05 s; 1 if the run ended or time ran out
  local pid=$1 t=$2 n=0; shift 2
  until "$@"; do alive "$pid" || return 1; sleep 0.05; n=$((n+1)); [ $n -ge $((t*20)) ] && return 1; done; return 0; }
aux_ge() { [ "$(inum "$(auxv "$1" "$2")")" -ge "$3" ]; }
aux_eq() { [ "$(inum "$(auxv "$1" "$2")")" -eq "$3" ]; }
aux_mid() { local v; v=$(inum "$(auxv "$1" "$2")"); [ "$v" -ge "$3" ] && [ $((v % $4)) -eq $(($4 / 2)) ]; }
row_ge() { [ "$(lastrow "$1")" -ge "$2" ]; }
way_out() {  # way_out <name> <stopped run dir>: in a copy, follow the stop's way out literally (restart.py way_out),
             # OUTPUT/ emptied after the copies; expect a clean new run
  local d=$run/$1 log=$run/$1.log rc
  rm -rf "$d"; cp -rp "$2" "$d"
  python3 -B "$here/restart.py" way_out "$run/$(basename "$2").log" "$d" > "$run/$1.steps" 2>&1; rc=$?; cat "$run/$1.steps"
  rm -rf "$d/OUTPUT"; mkdir -p "$d/OUTPUT"
  if [ $rc = 0 ]; then go "$d" "$log"; rc=$?; clean "$1 (the way out followed, $(grep -c 'way out:' "$run/$1.steps") step(s))" "$log" $rc
  else ko "$1: the way out could not be followed"; fi; }

killed_run() {  # killed_run <dir> <log> <test command...>: start the run, kill -9 its PID once the test holds
  ( cd "$1" && mkdir -p OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited &&
    export KMP_STACKSIZE=100M OMP_NUM_THREADS=1 && exec "$exe" > "$2" 2>&1 ) &
  local pid=$! d=$1; shift 2
  if until_or_end $pid 600 "$@"; then kill -9 $pid; wait $pid 2>/dev/null; return 0; fi
  wait $pid 2>/dev/null; return 1; }

leg() {  # leg <tag> <case> <part-1 N-coupling> <MOSE-iter> <ICE-iter> <one-go N-coupling> <MOSE-iter> <ICE-iter>
        #     [ini sed] [phase file sed]: part 1, the run in one go, part 1 restarted on part 1's schedule; judged
  local d t=$1 c=$2 sm=${SDM:-$M} sk=${SDK:-$K}
  d=$(mk "$c" "$t-part1" "$3" "$4" "$5" $sm $sk "${9:-}" "${10:-}"); bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/$t-part1.log" "$exe" > /dev/null 2>&1
  clean "$t-part1" "$run/$t-part1.log" $?
  d=$(mk "$c" "$t-one-go" "$6" "$7" "$8" $sm $sk "${9:-}" "${10:-}"); bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/$t-one-go.log" "$exe" > /dev/null 2>&1
  clean "$t-one-go" "$run/$t-one-go.log" $?
  restart "$run/$t-part1/run" "$run/$t-part2" "$3" "$4" "$5"; clean "$t-part2" "$run/$t-part2.log" $?
  if grep -q 'Initial conditions file *OUTPUT/gas-field.tec' "$run/$t-part2.log" && grep -qF "$READ" "$run/$t-part2.log"
  then ok "$t-part2: MOSE reads OUTPUT/gas-field.tec, MI2 reads ICE's hand-off from OUTPUT/part-coupling.tec"
  else ko "$t-part2: the restart does not name OUTPUT/gas-field.tec and OUTPUT/part-coupling.tec as what it reads"; fi
  judge exact "$run/$t-one-go/run/OUTPUT" "$run/$t-part2/OUTPUT" "$run/$t-part1/run/OUTPUT" $sm $sk; }

JPL=$M2/validation/JPL-Eulerian-20micron
FO='s/^time-scheme          = RK3$/time-scheme          = euler/; s/^space-reconstruction = MUSCL$/space-reconstruction = first-order/; /^flux-limiter         = vanleer$/d'
TA='s/^time-accurate        = false$/time-accurate        = true/; s/^cfl                  = 0.2$/cfl                  = 0.4/'
leg jpl     "$JPL" 2 $M $K 4 $M $K
SDM=300 SDK=150 leg odd "$JPL" 2 $M $K 4 $M $K
leg removal "$cases/ice-burnout-steady"    "1 1 1 1" "$M 0 $M 0" "0 $K 0 $K" \
            "1 1 1 1 1 1 1 1" "$M 0 $M 0 $M 0 $M 0" "0 $K 0 $K 0 $K 0 $K" "$TA; $FO" 's/ K-burn=6.95e-07 / K-burn=6.95e-05 /'

# --- kill: a run killed with kill -9 in the MOSE block of step 3 or later restarts as the run in one go ---
d=$(mk "$JPL" kill-one-go 6 $M $K $M $K); bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/kill-one-go.log" "$exe" > /dev/null 2>&1
clean kill-one-go "$run/kill-one-go.log" $?
d=$(mk "$JPL" kill-part1 6 $M $K $M $K); mkdir -p "$d/run"; cp -rp "$d/INPUT" "$d/MESH" "$d/input.ini" "$d/run/"
o=$d/run/OUTPUT
# step 2's end is past once MOSE's history holds iteration 210: the fields and the hand-off of step 2 are on disk
if killed_run "$d/run" "$run/kill-part1.log" row_ge "$o/gas-residual-history.dat" 210; then
  im=$(inum "$(auxv "$o/gas-field.tec" MOSE_ITERATION)"); ic=$(inum "$(auxv "$o/part-field.tec" ICE_ITERATION)")
  ok "kill-part1: killed (kill -9) with MOSE's history at iteration $(lastrow "$o/gas-residual-history.dat"); fields on disk of MOSE iteration $im, ICE iteration $ic"
  cp -rp "$d/run" "$run/kill-part1-killed"
  k=$((im / M))
  if [ $im = $((k * M)) ] && [ $ic = $((k * K)) ] && [ $k -ge 2 ] && [ $k -lt 6 ]; then
    restart "$d/run" "$run/kill-part2" $((6 - k)) $M $K; clean kill-part2 "$run/kill-part2.log" $?
    grep -qF "$READ" "$run/kill-part2.log" && ok "kill-part2: MI2 reads ICE's hand-off of the killed run's step $k" \
                                         || ko "kill-part2: the hand-off of step $k was not read: $(grep -m1 -e WARNING -e ERROR "$run/kill-part2.log" | cut -c1-160)"
    judge exact "$run/kill-one-go/run/OUTPUT" "$run/kill-part2/OUTPUT" "$run/kill-part1-killed/OUTPUT" $M $K $im $ic
  else ko "kill-part1: the fields on disk are not of one step end ($im, $ic): no restart point"; fi
else ko "kill-part1: the run ended before MOSE's history reached iteration 210 (nothing killed)"; fi

# --- midstep: killed after MOSE's output in the middle of step 3: not one coupling step ---
d=$(mk "$JPL" midstep-part1 6 $M $K $K $K); mkdir -p "$d/run"; cp -rp "$d/INPUT" "$d/MESH" "$d/input.ini" "$d/run/"
o=$d/run/OUTPUT
if killed_run "$d/run" "$run/midstep-part1.log" aux_mid "$o/gas-field.tec" MOSE_ITERATION 250 $M; then
  ok "midstep-part1: killed after MOSE's output of iteration $(auxv "$o/gas-field.tec" MOSE_ITERATION) (ICE's field of iteration $(inum "$(auxv "$o/part-field.tec" ICE_ITERATION)"))"
  restart "$d/run" "$run/midstep" 3 $M $K
  warned midstep "$run/midstep.log" $? "${HOW}OUTPUT/part-coupling.tec is of ICE iteration" "$READ"
  grep -qF 'the run that wrote them stopped between two of its outputs. The first MOSE block runs without ICE' "$run/midstep.log" \
    && ok "midstep: the warning says why (stopped between two outputs) and what follows (no ICE source in the first MOSE block)" \
    || ko "midstep: the warning does not say why and what follows"
else ko "midstep-part1: the run ended before MOSE's output of iteration 250 (nothing killed)"; fi

# --- kind: a steady run restarted with ICE time-accurate ---
d=$(mk "$cases/ice-burnout-steady" kind-part1 "1 1" "$M 0" "0 $K" $M $K "$FO" 's/ K-burn=6.95e-07 / K-burn=6.95e-05 /')
bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/kind-part1.log" "$exe" > /dev/null 2>&1; clean kind-part1 "$run/kind-part1.log" $?
rm -rf "$run/kind"; cp -rp "$d/run" "$run/kind-src"; sed -i "$TA" "$run/kind-src/input.ini"
restart "$run/kind-src" "$run/kind" "1 1" "$M 0" "0 $K"; rc=$?; rm -rf "$run/kind-src"
warned kind "$run/kind.log" $rc "${HOW}ICE restarts without the counters of the run it continues" "$READ"

# --- stale: a new run removes the hand-off an earlier run left; killed after ICE's output of iteration 100 ---
d=$(mk "$JPL" stale-part1 3 200 200 200 $M); mkdir -p "$d/run"; cp -rp "$d/INPUT" "$d/MESH" "$d/input.ini" "$d/run/"
mkdir -p "$d/run/OUTPUT"; cp -p "$run/jpl-part1/run/OUTPUT/part-coupling.tec" "$d/run/OUTPUT/"; o=$d/run/OUTPUT
echo "  stale: jpl part 1's hand-off (ICE $(auxv "$o/part-coupling.tec" CYCLE), MOSE $(auxv "$o/part-coupling.tec" MI2_MOSE_ITERATION)) planted"
if killed_run "$d/run" "$run/stale-part1.log" aux_eq "$o/part-field.tec" ICE_ITERATION 100; then
  if grep -qF 'ICE starts anew: OUTPUT/part-coupling.tec of an earlier run removed' "$run/stale-part1.log" && [ ! -e "$o/part-coupling.tec" ]
  then ok "stale-part1: the new run removed the earlier hand-off; killed with its fields of MOSE $(auxv "$o/gas-field.tec" MOSE_ITERATION), ICE $(auxv "$o/part-field.tec" ICE_ITERATION)"
  else ko "stale-part1: the earlier hand-off was not removed ($(ls "$o" | grep -c coupling) file(s) left)"; fi
  restart "$d/run" "$run/stale" 1 200 200
  warned stale "$run/stale.log" $? "${HOW}OUTPUT/part-coupling.tec is missing" "$READ"
else ko "stale-part1: the run ended before ICE's output of iteration 100 (nothing killed)"; fi
rm -rf "$run/stale-refused"; cp -rp "$run/jpl-part1/run" "$run/stale-refused"; sed -i 's/^time-accurate *= *false/time-accurate = true/' "$run/stale-refused/input.ini"
go "$run/stale-refused" "$run/stale-refused.log"; rc=$?
refused stale-refused "$run/stale-refused.log" $rc 'advances MOSE and ICE together in physical time: a coupling step is one time step of both'
cmp -s "$run/jpl-part1/run/OUTPUT/part-coupling.tec" "$run/stale-refused/OUTPUT/part-coupling.tec" \
  && ok "stale-refused: a new run refused at set-up keeps the earlier hand-off" \
  || ko "stale-refused: a new run refused at set-up removed or changed the earlier hand-off"

# --- missing, layout: the jpl restart without its hand-off, with a renamed variable ---
restart "$run/jpl-part1/run" "$run/missing" 2 $M $K OUTPUT/part-coupling.tec
warned missing "$run/missing.log" $? "${HOW}OUTPUT/part-coupling.tec is missing" "$READ"
restart "$run/jpl-part1/run" "$run/zero-missing" 2 $M 0 OUTPUT/part-coupling.tec
refused zero-missing "$run/zero-missing.log" $? "${HOS}OUTPUT/part-coupling.tec is missing (MI2 writes it with the fields at the end of each coupling step that leaves both solvers' fields on disk and at the end of a run with ICE; an older binary did not). ICE iterates in no cycle of this run"

# --- missing-ta, outofstep-ta, missing-gas-ta: a hand-off that cannot be used in a time-accurate schedule stops ---
restart "$run/removal-part1/run" "$run/missing-ta" "1 1 1 1" "$M 0 $M 0" "0 $K 0 $K" OUTPUT/part-coupling.tec
refused missing-ta "$run/missing-ta.log" $? "${HOS}OUTPUT/part-coupling.tec is missing"
grep -qF 'ICE iterates in cycle 2, a time-accurate cycle: ICE iterates in it in physical time ([ICE-Numerics] time-accurate = true) and continues the restored run (ICE resumes its counters). Without the hand-off the first MOSE block would run without ICE' "$run/missing-ta.log" && \
  grep -qF 'start a new run from them: keep a copy of INPUT/gas-ic.tec (the initial condition it replaces); copy OUTPUT/gas-field.tec to INPUT/gas-ic.tec; keep a copy of INPUT/part-ic.tec (the initial condition it replaces); copy OUTPUT/part-field.tec to INPUT/part-ic.tec; set newrun = true in [MOSE-Parameters] and [ICE-Parameters]' "$run/missing-ta.log" \
  && ok "missing-ta: the stop names the time-accurate cycle (ICE's key) and the way out (both fields)" \
  || ko "missing-ta: the stop does not name the cycle, its clock or the way out"
way_out missing-ta-way-out "$run/missing-ta"
rm -rf "$run/oos-src"; cp -rp "$run/removal-part1/run" "$run/oos-src"
sed -i 's/\(DATASETAUXDATA MI2_MOSE_ITERATION = "\)[^"]*"/\1-7"/' "$run/oos-src/OUTPUT/part-coupling.tec"
restart "$run/oos-src" "$run/outofstep-ta" "1 1 1 1" "$M 0 $M 0" "0 $K 0 $K"; rc=$?; rm -rf "$run/oos-src"
refused outofstep-ta "$run/outofstep-ta.log" $rc "and MOSE iteration -7, the fields restored of ICE iteration"
rm -rf "$run/tta-src"; cp -rp "$run/removal-part1/run" "$run/tta-src"; f=$run/tta-src/OUTPUT/part-coupling.tec
head -c $(( $(stat -c %s "$f") / 2 )) "$f" > "$f.cut"; mv "$f.cut" "$f"
restart "$run/tta-src" "$run/truncated-ta" "1 1 1 1" "$M 0 $M 0" "0 $K 0 $K"; rc=$?; rm -rf "$run/tta-src"
refused truncated-ta "$run/truncated-ta.log" $rc "${HOS}OUTPUT/part-coupling.tec is not a file MI2 wrote in full"
rm -rf "$run/lta-src"; cp -rp "$run/removal-part1/run" "$run/lta-src"; sed -i '1s/"S1_p1"/"X1_p1"/; 1s/ S1_p1 / X1_p1 /' "$run/lta-src/OUTPUT/part-coupling.tec"
restart "$run/lta-src" "$run/layout-ta" "1 1 1 1" "$M 0 $M 0" "0 $K 0 $K"; rc=$?; rm -rf "$run/lta-src"
refused layout-ta "$run/layout-ta.log" $rc "${HOS}OUTPUT/part-coupling.tec does not match the ICE set-up of this run: its variables"
VT='/^sol-format/ s/=.*/= vtk ascii/'
d=$(mk "$cases/ice-burnout-steady" vtk-part1 "1 1" "$M 0" "0 $K" $M $K "$TA; $FO; $VT" 's/ K-burn=6.95e-07 / K-burn=6.95e-05 /')
bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/vtk-part1.log" "$exe" > /dev/null 2>&1; clean vtk-part1 "$run/vtk-part1.log" $?
restart "$run/vtk-part1/run" "$run/vtk-ta" "1 1" "$M 0" "0 $K" OUTPUT/part-coupling.tec; rc=$?
refused vtk-ta "$run/vtk-ta.log" $rc "copy OUTPUT/gas-field.vtm to INPUT/gas-ic.vtm and OUTPUT/vtk/gas-fieldBlock*.vts to INPUT/vtk/; set ic-format = vtk ascii in [MOSE-IO]"
way_out vtk-ta-way-out "$run/vtk-ta"
grep -q 'Initial conditions file *INPUT/gas-ic.vtm' "$run/vtk-ta-way-out.log" && ok "vtk-ta-way-out: MOSE starts from INPUT/gas-ic.vtm" \
  || ko "vtk-ta-way-out: MOSE does not name INPUT/gas-ic.vtm as its initial condition"
d=$(mk "$cases/ice-burn" gas-ta-part1 "1 2" "0 1" "1 0" 1 1); bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/gas-ta-part1.log" "$exe" > /dev/null 2>&1
clean gas-ta-part1 "$run/gas-ta-part1.log" $?
restart "$run/gas-ta-part1/run" "$run/missing-gas-ta" "1 2" "0 1" "1 0" OUTPUT/part-coupling.tec
refused missing-gas-ta "$run/missing-gas-ta.log" $? "OUTPUT/part-coupling.tec is missing (MI2 writes it with the fields at the end of each coupling step that leaves both solvers' fields on disk and at the end of a run with ICE; an older binary did not). ICE iterates in cycle 1, a time-accurate cycle: the gas ICE hands its sources to steps in physical time ([MOSE-Numerics] time-accurate = true)"
rm -rf "$run/layout-src"; cp -rp "$run/jpl-part1/run" "$run/layout-src"; sed -i '1s/"S1_p1"/"X1_p1"/; 1s/ S1_p1 / X1_p1 /' "$run/layout-src/OUTPUT/part-coupling.tec"
restart "$run/layout-src" "$run/layout" 2 $M $K; rc=$?; rm -rf "$run/layout-src"
warned layout "$run/layout.log" $rc "${HOW}OUTPUT/part-coupling.tec does not match the ICE set-up of this run: its variables" "$READ"
rm -rf "$run/mesh-src"; cp -rp "$run/jpl-part1/run" "$run/mesh-src"; python3 -B "$here/restart.py" perturb "$run/mesh-src/OUTPUT/part-coupling.tec"
restart "$run/mesh-src" "$run/mesh" 2 $M $K; rc=$?; rm -rf "$run/mesh-src"
warned mesh "$run/mesh.log" $rc "${HOW}OUTPUT/part-coupling.tec does not match the ICE set-up of this run: the mesh of a block" "$READ"
rm -rf "$run/trunc-src"; cp -rp "$run/jpl-part1/run" "$run/trunc-src"; f=$run/trunc-src/OUTPUT/part-coupling.tec
head -c $(( $(stat -c %s "$f") / 2 )) "$f" > "$f.cut"; mv "$f.cut" "$f"
restart "$run/trunc-src" "$run/truncated" 2 $M $K; rc=$?; rm -rf "$run/trunc-src"
warned truncated "$run/truncated.log" $rc "${HOW}OUTPUT/part-coupling.tec is not a file MI2 wrote in full" "$READ"

# --- first-coincidence: killed before the first step end at which both solvers write their fields: no hand-off ---
d=$(mk "$JPL" fc-part1 6 $M $K 150 $K); mkdir -p "$d/run"; cp -rp "$d/INPUT" "$d/MESH" "$d/input.ini" "$d/run/"; o=$d/run/OUTPUT
if killed_run "$d/run" "$run/fc-part1.log" aux_ge "$o/gas-field.tec" MOSE_ITERATION 150; then
  im=$(inum "$(auxv "$o/gas-field.tec" MOSE_ITERATION)")
  if [ ! -e "$o/part-coupling.tec" ] && [ $im -lt 300 ]; then ok "fc-part1: killed after MOSE's output of iteration $im, before the first step end with both outputs (300): no hand-off on disk"
  else ko "fc-part1: not killed before the first coincidence (MOSE field of $im, hand-off $([ -e "$o/part-coupling.tec" ] && echo present || echo absent))"; fi
  restart "$d/run" "$run/first-coincidence" 3 $M $K
  warned first-coincidence "$run/first-coincidence.log" $? "${HOW}OUTPUT/part-coupling.tec is missing" "$READ"
else ko "fc-part1: the run ended before MOSE's output of iteration 150 (nothing killed)"; fi

# --- kill-write: killed during the write of step 2's hand-off, whose temporary file is a FIFO the gate reads from ---
d=$(mk "$JPL" kw-part1 6 $M $K $M $K); mkdir -p "$d/run"; cp -rp "$d/INPUT" "$d/MESH" "$d/input.ini" "$d/run/"; o=$d/run/OUTPUT
( cd "$d/run" && mkdir -p OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited &&
  export KMP_STACKSIZE=100M OMP_NUM_THREADS=1 && exec "$exe" > "$run/kw-part1.log" 2>&1 ) &
kpid=$!
if until_or_end $kpid 600 test -e "$o/part-coupling.tec"; then
  mkfifo "$o/part-coupling.tec.part"
  if timeout 120 bash -c "exec 3<'$o/part-coupling.tec.part'; head -c 4096 <&3 > /dev/null; kill -9 $kpid"; then
    wait $kpid 2>/dev/null
    c=$(inum "$(auxv "$o/part-coupling.tec" CYCLE)")
    [ $c = $K ] && ok "kw-part1: killed during the write of step 2's hand-off (after 4096 bytes of its temporary file); step 1's hand-off whole (ICE iteration $c)" \
                || ko "kw-part1: step 1's hand-off not whole after the kill (CYCLE '$c')"
    rm -f "$o/part-coupling.tec.part"
    restart "$d/run" "$run/kill-write" 3 $M $K
    warned kill-write "$run/kill-write.log" $? "${HOW}OUTPUT/part-coupling.tec is of ICE iteration $K and MOSE iteration $M, the fields restored of ICE iteration $((2*K))" "$READ"
  else kill -9 $kpid 2>/dev/null; wait $kpid 2>/dev/null; rm -f "$o/part-coupling.tec.part"
    ko "kw-part1: the hand-off of step 2 was not written through OUTPUT/part-coupling.tec.part (nothing read from it in 120 s)"; fi
else ko "kw-part1: the run ended before its first hand-off"; fi

# --- sol-overwrite = false: the numbered outputs of a killed restart leave the hand-off of the last end alone ---
SO='/^sol-format/ a sol-overwrite = false'
d=$(mk "$JPL" so-part1 2 $M $K $M $K "$SO"); bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/so-part1.log" "$exe" > /dev/null 2>&1
clean so-part1 "$run/so-part1.log" $?
rm -rf "$run/so-b"; cp -rp "$run/so-part1/run" "$run/so-b"; sched "$run/so-b/input.ini" 4 $M $K
sed -i -e '/^\[MOSE-Parameters\]/a newrun = false' -e '/^\[ICE-Parameters\]/a newrun = false' "$run/so-b/input.ini"
if killed_run "$run/so-b" "$run/so-b.log" row_ge "$run/so-b/OUTPUT/gas-residual-history.dat" 310; then
  c=$(inum "$(auxv "$run/so-b/OUTPUT/part-coupling.tec" CYCLE)"); mi=$(inum "$(auxv "$run/so-b/OUTPUT/part-coupling.tec" MI2_MOSE_ITERATION)")
  [ $c = $((2*K)) ] && [ $mi = $((2*M)) ] && ok "so-b: killed after numbered outputs (MOSE row $(lastrow "$run/so-b/OUTPUT/gas-residual-history.dat")); the hand-off is still part 1's end (ICE $c, MOSE $mi)" \
    || ko "so-b: the hand-off of part 1's end was replaced (ICE $c, MOSE $mi)"
  sed -i '/^newrun = false$/d' "$run/so-b/input.ini"
  restart "$run/so-b" "$run/sol-overwrite" 4 $M $K; clean sol-overwrite "$run/sol-overwrite.log" $?
  restart "$run/so-part1/run" "$run/so-ref" 4 $M $K; clean so-ref "$run/so-ref.log" $?
  if grep -qF "$READ" "$run/sol-overwrite.log" && cmp -s "$run/so-ref/OUTPUT/gas-field.tec" "$run/sol-overwrite/OUTPUT/gas-field.tec" && \
     cmp -s "$run/so-ref/OUTPUT/part-field.tec" "$run/sol-overwrite/OUTPUT/part-field.tec"
  then ok "sol-overwrite: restarted again, it reads part 1's hand-off and its gas-field.tec and part-field.tec equal the restart that was not killed"
  else ko "sol-overwrite: the hand-off not read, or the fields differ from the restart that was not killed"; fi
else ko "so-b: the run ended before MOSE's history reached iteration 310 (nothing killed)"; fi

# --- zero: ICE restarted with no iteration writes no end-of-run output ---
restart "$run/jpl-part1/run" "$run/zero" 2 $M 0; clean zero "$run/zero.log" $?
p=$run/jpl-part1/run/OUTPUT; z=$run/zero/OUTPUT
if cmp -s "$p/part-field.tec" "$z/part-field.tec" && cmp -s "$p/part-residual-history.dat" "$z/part-residual-history.dat"; then
  ok "zero: ICE made no iteration: part-field.tec and part-residual-history.dat as part 1 left them ($(grep -c . "$z/part-residual-history.dat") rows, output number $(auxv "$z/part-field.tec" ICE_OUTPUT_NUMBER))"
else ko "zero: ICE made no iteration and rewrote its files (rows $(grep -c . "$p/part-residual-history.dat") -> $(grep -c . "$z/part-residual-history.dat"), output number $(auxv "$p/part-field.tec" ICE_OUTPUT_NUMBER) -> $(auxv "$z/part-field.tec" ICE_OUTPUT_NUMBER))"; fi

# --- igloo: a restart with IGLOO is a new IGLOO start: it stops in a time-accurate cycle, warns in a steady one ---
d=$(mk "$cases/igloo-evap" igloo-part1 1 50 0 50 1); bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/igloo-part1.log" "$exe" > /dev/null 2>&1
clean igloo-part1 "$run/igloo-part1.log" $?
restart "$run/igloo-part1/run" "$run/igloo" 1 50 0
refused igloo "$run/igloo.log" $? "$IGS 1, a time-accurate cycle: the gas IGLOO hands its sources to steps in physical time"
p=$run/igloo-part1/run/OUTPUT; z=$run/igloo/OUTPUT
if grep -qF 'start a new run from them: keep a copy of INPUT/gas-ic.tec (the initial condition it replaces); copy OUTPUT/gas-field.tec to INPUT/gas-ic.tec; set newrun = true in [MOSE-Parameters]' "$run/igloo.log" && \
   cmp -s "$p/gas-field.tec" "$z/gas-field.tec" && \
   cmp -s "$p/gas-residual-history.dat" "$z/gas-residual-history.dat"
then ok "igloo: the stop names the way out (OUTPUT/gas-field.tec to INPUT/gas-ic.tec, newrun = true); gas-field.tec and gas-residual-history.dat as part 1 left them"
else ko "igloo: the way out is not named, or the stopped run changed the fields (field equal: $(cmp -s "$p/gas-field.tec" "$z/gas-field.tec" && echo yes || echo no))"; fi
way_out igloo-way-out "$run/igloo"
d=$(mk "$M2/validation/evap-box" igloo-steady-part1 1 50 0 50 1); bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/igloo-steady-part1.log" "$exe" > /dev/null 2>&1
clean igloo-steady-part1 "$run/igloo-steady-part1.log" $?
restart "$run/igloo-steady-part1/run" "$run/igloo-steady" 1 50 0
warned igloo-steady "$run/igloo-steady.log" $? "$IGW" "$IGS"
rm -rf "$run/tafs-src"; cp -rp "$run/igloo-steady-part1/run" "$run/tafs-src"
sed -i '/^\[MOSE-Numerics\]/,/^\[/ s/^time-accurate *= *false/time-accurate         = true/' "$run/tafs-src/input.ini"
restart "$run/tafs-src" "$run/igloo-ta-from-steady" 1 50 0; rc=$?; rm -rf "$run/tafs-src"
warned igloo-ta-from-steady "$run/igloo-ta-from-steady.log" $rc "$IGW" "$IGS"
d=$(mk "$cases/igloo-evap" igloo-off-part1 1 50 0 50 1 's/^IGLOO-coupling *=.*/IGLOO-coupling = none/')
bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/igloo-off-part1.log" "$exe" > /dev/null 2>&1; clean igloo-off-part1 "$run/igloo-off-part1.log" $?
restart "$run/igloo-off-part1/run" "$run/igloo-off" 1 50 0; rc=$?; clean igloo-off "$run/igloo-off.log" $rc
grep -qF 'newrun = false with IGLOO' "$run/igloo-off.log" && ko "igloo-off: IGLOO-coupling = none everywhere and an IGLOO stop or warning printed" \
                                                     || ok "igloo-off: IGLOO-coupling = none everywhere: no IGLOO stop, no IGLOO warning"

# --- mixed: MOSE steady with IGLOO, then ICE time-accurate alone; IGLOO moved to ICE's cycle stops on ICE's key ---
MS='/^\[MOSE-Numerics\]/,/^\[/ s/^time-accurate *= *true/time-accurate         = false/'
d=$(mk "$cases/igloo-al" mixed-part1 "1 1" "50 0" "0 1" 50 1 "$MS"); bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/mixed-part1.log" "$exe" > /dev/null 2>&1
clean mixed-part1 "$run/mixed-part1.log" $?
restart "$run/mixed-part1/run" "$run/mixed" "1 1" "50 0" "0 1"; rc=$?
warned mixed "$run/mixed.log" $rc "$IGW" "$IGS"
grep -qF 'ICE restarts with what its last coupling step handed the gas, from OUTPUT/partE-coupling.tec' "$run/mixed.log" \
  && ok "mixed: MI2 reads ICE's hand-off (OUTPUT/partE-coupling.tec)" \
  || ko "mixed: ICE's hand-off not read: $(grep -m1 -e WARNING -e ERROR "$run/mixed.log" | cut -c1-160)"
rm -rf "$run/mixed-ice-src"; cp -rp "$run/mixed-part1/run" "$run/mixed-ice-src"
sed -i 's/^IGLOO-coupling *=.*/IGLOO-coupling = none sources/' "$run/mixed-ice-src/input.ini"
restart "$run/mixed-ice-src" "$run/mixed-ice" "1 1" "50 0" "0 1"; rc=$?; rm -rf "$run/mixed-ice-src"
refused mixed-ice "$run/mixed-ice.log" $rc "$IGS 2, a time-accurate cycle: ICE iterates in it in physical time ([ICE-Numerics] time-accurate = true)"
way_out mixed-ice-way-out "$run/mixed-ice"

# --- 3solver: MOSE + ICE + IGLOO, 1 coupling step restarted for 1 more ---
d=$(mk "$M2/validation/JPL-3solver-20micron" 3solver-part1 1 $M $K $M $K); bash "$M2/run_case.sh" "$d" "$d/run" 1 "$run/3solver-part1.log" "$exe" > /dev/null 2>&1
clean 3solver-part1 "$run/3solver-part1.log" $?
restart "$run/3solver-part1/run" "$run/3solver" 1 $M $K
warned 3solver "$run/3solver.log" $? "$IGW" "$IGS"
grep -qF 'ICE restarts with what its last coupling step handed the gas, from OUTPUT/partE-coupling.tec' "$run/3solver.log" \
  && ok "3solver: MI2 reads ICE's hand-off (OUTPUT/partE-coupling.tec) with IGLOO in the case" \
  || ko "3solver: ICE's hand-off not read: $(grep -m1 -e WARNING -e ERROR "$run/3solver.log" | cut -c1-160)"
finish
