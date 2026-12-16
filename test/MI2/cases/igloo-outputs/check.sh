#!/bin/bash
# check.sh <run-dir> <exe>
# The outputs of a time-accurate IGLOO (outputs.py holds the claims): igloo-exchange's box, IGLOO's parcels in the first
# row of cells only, toward the face y = 0, which is a wall of IGLOO's phase (301), at speeds that space their arrivals
# over the run; no drag, no heat; [IGLOO-Erosion] (Oka); the common outputs of [HYDRA-IO] sol-diter. 1 thread (run.sh).
#   names   : [MOSE-IO] sol-overwrite = false, text and binary particle files, 150 steps, an output every 50: the
#             source, wall and snapshot files of steps 50 and 100 take MOSE's output numbers 1 and 2, beside MOSE's
#             numbered fields, those of the run's end none; one exit file; every snapshot at the time of its step;
#             each wall file's mass is that of the exit records at the wall in its window, and not 0; with MOSE's
#             own outputs (text): every 50 steps, the same tags (IGLOO's set pairs with MOSE's own field of its step);
#             every 75, -1 at 50 and -3 at 100 (MOSE's numbers count its fields, its own of step 75 included)
#   over    :sol-overwrite = true, binary: one untagged set; at the end its snapshot holds the parcels of the
#             population written at the run's end, at MOSE's time
#   end     : 100 steps without a common output, then 100 more from their fields (newrun = false), against 200 in
#             one go with an output at 100: the wall file, the binary exit records and the population are the run in
#             one go's, byte for byte (the first part's end writes IGLOO's outputs, then the population)
#   common  : 200 steps with an output at 100 (hydra writes MOSE's field there), a copy taken after it and restarted
#             for the last 100: the files of the run in one go; the copy's snapshot of step 100 holds the parcels of
#             the population of step 100, at MOSE's time
#   between : 300 steps with outputs at 150 and the end, MOSE's own output at 190, a copy taken after it and restarted
#             for the last 110: the wall file of the window 151 to 300 is the run in one go's (the population carries
#             the open window)
#   frozen  : IGLOO shares 125 steps and sits the next 125 out, MOSE alone (alone: outputs of sol-dcoupling there) or
#             with ICE (ice: of sol-diter): IGLOO writes at each output, under MOSE's numbers, none at the schedule's
#             last step (250, an output of the cycle: the end writes); after step 125 its snapshots and wall files
#             repeat those of the first output after it, the parcels at the time of step 125, one notice for each
#             repeated wall window; the wall files of its shared windows hold the mass of their exit records, the
#             first after step 125 too (the window of IGLOO's steps 101 to 125, averaged over them)
#   three   : ICE shares the steps too (MOSE, ICE and IGLOO in one step), text, 150 steps, an output every 50: the
#             names and the wall files' masses of names
#   before  : 60 steps of MOSE alone (an output of sol-dcoupling at 50) before IGLOO's first shared step, then 100 steps
#             IGLOO shares: MOSE's field 1 at step 50 and no IGLOO file beside it (its parcels have no time yet)
# The restart legs check first that the wall receives parcels in each window the restart point cuts (windows).
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# key <dir> <section> <key> <value>: one key of a section of input.ini, replaced or added
key() {
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  awk -v s="[$2]" -v k="$3" '/^\[/ {in_s = ($0 == s)} in_s && $1 == k {n++} END {exit n != 1}' "$1/input.ini" ||
    ko "$(basename "$1"): [$2] $3 could not be set"
}
# judge <label> <mode> <args>...: outputs.py's lines counted; a check that does not run is a failure
judge() {
  local out; out=$(python3 -B "$here/outputs.py" "${@:2}" 2>&1)
  echo "$out" | grep -E '^(PASS|FAIL)' | sed "s/^\(PASS\|FAIL\) */\1  $1: /"
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  echo "$out" | grep -q '^== ' || ko "$1: the check did not finish: $(echo "$out" | tail -1)"
}
go() { runin "$1"; expect "$(basename "$1"): the run ends" ended "$1/run.log"; }
# again <dir> <log>: the run of <dir> once more, on its OUTPUT/
again() {
  (cd "$1" && ulimit -s unlimited && KMP_STACKSIZE=100M timeout 300 "$exe" > "$2" 2>&1)
  expect "$(basename "$1"): the run of $2 ends" ended "$1/$2"
}
# held <dir> <copy> <marker>: run <dir>, its log through a pipe; at the line holding <marker> (a step after a write of
# MOSE's field) the reader stops reading, so the run blocks within a pipe's worth of log (shared-step's igloo mid legs
# measured 3 to 81 steps past the write); the run is then stopped (SIGSTOP), <dir> copied to <copy> with that write's
# restart files, and let go to its end. Each copy here has 99 or more steps to the next write of MOSE's field.
held() {
  local pid s
  rm -f "$1/held" "$1/go" "$1/solver.pid"
  (cd "$1" && rm -rf OUTPUT && mkdir OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited \
     && { KMP_STACKSIZE=100M "$exe" 2>&1 & echo $! > solver.pid; wait $!; } \
     | awk -v m="$3" '{print; fflush()} !h && index($0, m) {h = 1; system("touch held; n=0; until [ -f go ] || [ $n -ge 6000 ]; do sleep 0.05; n=$((n+1)); done")}' \
     > run.log) &
  pid=$!
  until [ -f "$1/held" ]; do kill -0 $pid 2>/dev/null || break; sleep 0.05; done
  s=$(cat "$1/solver.pid" 2>/dev/null); [ -n "$s" ] && kill -STOP "$s" 2>/dev/null
  rm -rf "$2"; cp -rp "$1" "$2"
  [ -n "$s" ] && kill -CONT "$s" 2>/dev/null; touch "$1/go"
  wait $pid
  expect "$(basename "$1"): the run ends" ended "$1/run.log"
}
iteration() { python3 -c "import re, sys
m = re.search(r'MOSE_ITERATION = \"([^\"]+)\"', open(sys.argv[1], errors='replace').read())
print(int(float(m.group(1))) if m else -1)" "$1" 2>/dev/null || echo -1; }
# drops <dir>: ICE beside IGLOO in <dir>, ice-exchange's drops as the phase drop
drops() {
  local f
  for f in bc.txt coupling.txt ic.tec phase.txt properties.dat; do
    cp -pL "$cases/ice-exchange/INPUT/part-$f" "$1/INPUT/drop-$f"
  done
  printf '%s\n' '' '[ICE-Parameters]' 'phase = drop' 'res-threshold = 0' '' '[ICE-Numerics]' 'time-scheme = euler' \
    'cfl = 0.4' 'time-accurate = true' 'space-reconstruction = first-order' '' '[ICE-Physics]' 'drag = Stokes' \
    'heat-transfer = Stokes' '' '[ICE-Phase]' 'density = 1000' 'specific-heat = 4184' 'emissivity = 0' '' \
    '[ICE-Family1]' 'closure = MK' '' '[ICE-IO]' 'shell-diter = 100' 'sol-diter = 1000000000' \
    'sol-format = tecplot ascii' 'ic-format = tecplot ascii' >> "$1/input.ini"
}
# deck <name> <N-coupling> <sol-overwrite> [binary]: igloo-exchange, one cycle of steps MOSE and IGLOO take together,
# the parcels of the first row toward the wall y = 0, no drag, no heat, Oka's erosion; MOSE's own outputs off
deck() {
  local d; d=$(variant "$1" "$cases/igloo-exchange")
  key "$d" HYDRA-Parameters N-coupling "$2"
  key "$d" HYDRA-Parameters MOSE-iter 1
  key "$d" HYDRA-Parameters IGLOO-coupling sources
  key "$d" HYDRA-Parameters time-threshold 1.0
  key "$d" MOSE-IO sol-diter 1000000000; key "$d" MOSE-IO shell-diter 100; key "$d" MOSE-IO sol-overwrite "$3"
  key "$d" IGLOO-Physics drag NoDrag; key "$d" IGLOO-Physics heat-transfer NoHeat
  python3 -B "$here/outputs.py" walls "$d" || ko "$1: the deck could not be set"
  printf '%s\n' '' '[IGLOO-Erosion]' 'model = Oka' 'wall-density = 1800.0' 'Hv = 1.43' 'a = 0.05' 'b = 1.2' \
    'K = 65.0' 'k1 = -0.12' 'k2-s = 2.3' 'k2-q = 0.038' 'k3 = 0.19' 'n1-s = 0.71' 'n1-q = 0.14' 'n2-s = 2.4' \
    'n2-q = -0.94' 'v-ref = 104.0' 'D-ref = 326.0e-6' >> "$d/input.ini"
  [ "${4:-}" = binary ] && printf '%s\n' '' '[IGLOO-IO]' 'particle-format = binary' >> "$d/input.ini"
  echo "$d"
}

# --- names, over ----------------------------------------------------------------------------------------------------
for f in text binary; do
  d=$(deck names-$f 150 false $f); key "$d" HYDRA-IO sol-diter 50; go "$d"
  judge "names, $f" names "$d" "-1:50,-2:100,:150" $f
  judge "names, $f" mass "$d" "-1:50,-2:100,:150"
done
d=$(deck names-own50 150 false); key "$d" HYDRA-IO sol-diter 50; key "$d" MOSE-IO sol-diter 50; go "$d"
judge "names, MOSE's own every 50" names "$d" "-1:50,-2:100,:150" text
d=$(deck names-own75 150 false); key "$d" HYDRA-IO sol-diter 50; key "$d" MOSE-IO sol-diter 75; go "$d"
judge "names, MOSE's own every 75" names "$d" "-1:50,-3:100,:150" text
d=$(deck over 150 true binary); key "$d" HYDRA-IO sol-diter 50; go "$d"
judge over names "$d" ":150" binary
judge over snapshot "$d" OUTPUT/part-snapshot-A.bin OUTPUT/part-population.bin 150

# --- end --------------------------------------------------------------------------------------------------------------
one=$(deck end-one-go 200 true binary); two=$(deck end-restart 100 true binary)
key "$one" HYDRA-IO sol-diter 100
for d in "$one" "$two"; do key "$d" MOSE-IO sol-diter 100; done
go "$one"; go "$two"
key "$two" MOSE-Parameters newrun false
again "$two" run2.log
expect "end: IGLOO reads its population back" grep -q 'IGLOO restarts with its population from' "$two/run2.log"
judge end windows "$one" 100
judge end same "$one" "$two" part-wall.tec part-outloc-A.bin part-population.bin gas-field.tec

# --- common -----------------------------------------------------------------------------------------------------------
d=$(deck common 200 true); key "$d" HYDRA-IO sol-diter 100
held "$d" "$d-restart" ' [MI2-report] cycle 1 step 101 '
i=$(iteration "$d-restart/OUTPUT/gas-field.tec")
expect "common: the copy holds MOSE's field of iteration 100 (found $i)" [ "$i" = 100 ]
judge common snapshot "$d-restart" OUTPUT/part-snapshot-A.dat OUTPUT/part-population.bin 100
key "$d-restart" HYDRA-Parameters N-coupling 100; key "$d-restart" MOSE-Parameters newrun false
again "$d-restart" run2.log
judge common windows "$d" 100
judge common same "$d" "$d-restart" part-wall.tec part-population.bin gas-field.tec

# --- between ----------------------------------------------------------------------------------------------------------
d=$(deck between 300 true); key "$d" HYDRA-IO sol-diter 150; key "$d" MOSE-IO sol-diter 190
held "$d" "$d-restart" ' [MI2-report] cycle 1 step 191 '
i=$(iteration "$d-restart/OUTPUT/gas-field.tec")
expect "between: the copy holds MOSE's field of iteration 190 (found $i)" [ "$i" = 190 ]
key "$d-restart" HYDRA-Parameters N-coupling 110; key "$d-restart" MOSE-Parameters newrun false
again "$d-restart" run2.log
judge between windows "$d" 150,190
judge between same "$d" "$d-restart" part-wall.tec part-population.bin gas-field.tec

# --- frozen -----------------------------------------------------------------------------------------------------------
for how in alone ice; do
  d=$(deck frozen-$how '125 125' false)
  key "$d" HYDRA-Parameters MOSE-iter '1 1'; key "$d" HYDRA-Parameters IGLOO-coupling 'sources none'
  if [ $how = ice ]; then drops "$d"; key "$d" HYDRA-Parameters ICE-iter '0 1'
  else key "$d" HYDRA-IO sol-dcoupling 50; fi
  key "$d" HYDRA-IO sol-diter 50
  go "$d"
  judge "frozen, $how" frozen "$d" "-1:50,-2:100,-3:150,-4:200,:250" 125
  judge "frozen, $how" mass "$d" "-1:50,-2:100,-3:125"
done

# --- three ------------------------------------------------------------------------------------------------------------
d=$(deck three 150 false); drops "$d"
key "$d" ICE-Numerics time-scheme RK3; key "$d" HYDRA-Parameters ICE-iter 1; key "$d" HYDRA-IO sol-diter 50
go "$d"
judge three names "$d" "-1:50,-2:100,:150" text
judge three mass "$d" "-1:50,-2:100,:150"

# --- before -----------------------------------------------------------------------------------------------------------
d=$(deck before '60 100' false)
key "$d" HYDRA-Parameters MOSE-iter '1 1'; key "$d" HYDRA-Parameters IGLOO-coupling 'none sources'
key "$d" HYDRA-IO sol-dcoupling 50
go "$d"
expect "before: MOSE's field 1 of step 50 is written" [ -e "$d/OUTPUT/gas-field1.tec" ]
judge before names "$d" ":160" text
finish
