#!/bin/bash
# check.sh <run-dir> <exe>
# The outputs [HYDRA-IO] times (hydraMI2_Output); judge.py holds the claims. 1 thread (run.sh).
# Cycles that do not share their steps: ch-steady (MOSE, IGLOO and ICE in pseudo-time) with MOSE-iter 5 and ICE-iter 1
# per coupling step, IGLOO in every cycle, [ICE-IO] sol-diter 1000000000, both solvers' sol-overwrite = false:
#   dcoup     : sol-dcoupling = 15, N-coupling = 1 5 20 20 (the user's example): MOSE, ICE and IGLOO at steps 15, 30
#               and 45; IGLOO alone at the cycle ends 1, 6, 26 (tags -step<n>) and untagged at the last sweep, 46
#   ends      : no sol-dcoupling, N-coupling = 1 4 2 8 (the user's 1 20 10 100, scaled): IGLOO at 1, 5, 7 and 15 only
#   every     : sol-dcoupling = 1 on dcoup's schedule: every sweep writes, MOSE and ICE at every step
#   own       : every with [MOSE-IO] sol-diter = 5 and [ICE-IO] sol-diter = 1: the solvers' own outputs fall on every
#               step's end, hydra adds none; their numbered files equal every's, byte for byte
#   solver-off: sol-dcoupling = 5, MOSE-iter 5 0 5 5, ICE-iter 1 1 0 1: a solver that does not run writes its state
#               once, at the first common output after its last iteration
#   over      : sol-dcoupling = 5 on ends' schedule, sol-overwrite = true: one untagged set of each solver; hydra's
#               writes of MOSE and ICE counted from the log: steps 5 and 10, two each (step 15 is the run's last, its
#               end-of-run output)
#   tail      : ends' schedule with IGLOO-coupling = sources sources sources none: the last sweep is the end of
#               cycle 3 (step 7), untagged; the cycle without IGLOO after it changes nothing
#   own-mid   : N-coupling = 2 3, MOSE-iter 130, [MOSE-IO] sol-diter = 100, no sol-dcoupling: MOSE writes its own at
#               100, 200, ..., 600; at the end of cycle 1 (iteration 260) its last file (#2, iteration 200) is not of
#               the step's end, so IGLOO's set takes -step2, not -2
#   inert     : ends with [HYDRA-IO] sol-diter = 7: no shared step, the Outputs item says so, OUTPUT as ends'
#   dcoup against every: residual histories, final fields but their output-number line, numbered fields of the same
#               iteration, IGLOO's files of the same coupling step, byte for byte
#   restart   : validation/JPL-Eulerian-20micron (MOSE and ICE steady, 100 and 50 iterations per step), sol-dcoupling
#               = 2, 3 steps, then 3 more from its fields (newrun = false): the counter starts again, part 2 writes at
#               its step 2 (MOSE iteration 500, ICE 250), not at 4 and 6 of one count (400, 200)
#   k-add, k-change: 10 steps of MOSE-iter 100, ini-diter = 5; once IGLOO's first sweep is in the log, sol-dcoupling is
#               added (3) or changed (4 -> 3), which the re-read of step 5 takes: the count of coupling steps runs on
#               from the run's start, so the writes fall at steps 6 and 9 (k-change: and 4 before), not at 8; k-add's
#               sweep of step 4, before the re-read, writes too (-step4)
#   zero      : sol-dcoupling = 0 stops at set-up
#   reread    : 10 steps of MOSE-iter 100, [HYDRA-IO] ini-diter = 5: the sweeps before the re-reads of steps 5 and 10
#               write (-step4, -step9) and the last, untagged; their files are those of the same sweeps with ini-diter
#               = 1 (every sweep writes), byte for byte
#   off, off-k, off-over: reread's deck; once IGLOO's first sweep is in the log, input.ini gets IGLOO-coupling = none,
#               which the re-read of step 5 takes: IGLOO's last sweep is that of step 4, before the re-read, and it
#               writes. off without sol-dcoupling (-step4 only), off-k with sol-dcoupling = 3 (-1 of step 3 and
#               -step4), off-over the same with both solvers' sol-overwrite = true (steps 3 and 4 write, untagged): the
#               end-of-run notice names the tag of step 4's files (none when untagged), never a sweep not on disk
# Shared steps: ice-exchange in one cycle of 40 steps that MOSE and ICE take together:
#   shared-diter: [MOSE-IO] sol-diter = 10, [HYDRA-IO] sol-diter = 11 (the user's 10000 and 11000, scaled): MOSE at 10
#               11 20 22 30 33 and its end 40, ICE at 11 22 33
#   shared-both : [MOSE-IO] sol-diter = 10, [HYDRA-IO] sol-diter = 20: at 20 MOSE's own output, hydra adds none
#   shared-dtime: [HYDRA-IO] sol-dtime = 1.1e-5, ICE's dt-max 3.2e-6: MOSE and ICE at the steps that cross a multiple
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd)

# key <dir> <section> <key> <value>: one key of a section of input.ini, replaced or added
key() {
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  awk -v s="[$2]" -v k="$3" '/^\[/ {in_s = ($0 == s)} in_s && $1 == k {n++} END {exit n != 1}' "$1/input.ini" ||
    ko "$(basename "$1"): [$2] $3 could not be set"
}
# judge <label> <mode> <args...>: judge.py's lines counted; a check that does not run is a failure
judge() {
  local out; out=$(python3 -B "$here/judge.py" "${@:2}" 2>&1)
  echo "$out" | grep -E '^(PASS|FAIL)' | sed "s/^\(PASS\|FAIL\) */\1  $1: /"
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  echo "$out" | grep -q '^== ' || ko "$1: the check did not finish: $(echo "$out" | tail -1)"
}
go() { runin "$1"; local rc=$?; expect "$(basename "$1"): the run ends (exit $rc)" ended "$1/run.log"; }
# keep <dir>: run in <dir> with its OUTPUT/ kept (a restart)
keep() {
  (cd "$1" && mkdir -p OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited \
     && KMP_STACKSIZE=100M timeout "${RUN_TIMEOUT:-3600}" "$exe" > run.log 2>&1)
  local rc=$?; expect "$(basename "$1"): the run ends (exit $rc)" ended "$1/run.log"
}
# steady <name> <N-coupling> <MOSE-iter> <ICE-iter> [sol-dcoupling]: ch-steady on that schedule
steady() {
  local d s; d=$(variant "$1" "$cases/ch-steady")
  key "$d" HYDRA-Parameters N-coupling "$2"
  key "$d" HYDRA-Parameters MOSE-iter "$3"
  key "$d" HYDRA-Parameters ICE-iter "$4"
  key "$d" HYDRA-Parameters IGLOO-coupling "$(echo "$2" | sed 's/[0-9][0-9]*/sources/g')"
  key "$d" ICE-IO sol-diter 1000000000
  for s in MOSE ICE; do key "$d" $s-IO sol-overwrite false; done
  [ -n "${5:-}" ] && key "$d" HYDRA-IO sol-dcoupling "$5"
  echo "$d"
}
# together <name> <steps>: ice-exchange in one cycle of steps that MOSE and ICE take together
together() {
  local d s; d=$(variant "$1" "$cases/ice-exchange")
  key "$d" HYDRA-Parameters N-coupling "$2"
  key "$d" HYDRA-Parameters MOSE-iter 1
  key "$d" HYDRA-Parameters ICE-iter 1
  for s in MOSE ICE; do key "$d" $s-IO sol-diter 1000000000; key "$d" $s-IO shell-diter 100
                        key "$d" $s-IO sol-overwrite false; done
  echo "$d"
}
# midrun <dir> <section> <key> <value>: run in <dir>; once IGLOO's first sweep is in the log, <key> of input.ini is set
# (a rename: the re-read sees the old file or the new one); 100 MOSE iterations a step leave the edit about three
# steps before the re-read of step 5, and the claims count the sweeps, so a late edit is seen
midrun() {
  local d=$1 n=0 pid rc; shift
  (cd "$d" && rm -rf OUTPUT && mkdir OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited \
     && KMP_STACKSIZE=100M timeout "${RUN_TIMEOUT:-3600}" "$exe" > run.log 2>&1) &
  pid=$!
  until grep -qF ' [IGLOO] this sweep writes' "$d/run.log" 2>/dev/null; do
    kill -0 $pid 2>/dev/null || break; n=$((n + 1)); [ $n -lt 6000 ] || break; sleep 0.1
  done
  key "$d" "$@"
  wait $pid; rc=$?
  expect "$(basename "$d"): the run ends (exit $rc)" ended "$d/run.log"
}
seqs() { local i out=""; for i in $(seq 1 "$1"); do out="$out,$i:$((i * $2))"; done; echo "${out#,}"; }
tags() { local i out=""; for i in $(seq 1 "$1"); do out="$out,-$i"; done; echo "${out#,},''"; }
# ltags <a> <b>: -a .. -b and '', the writes of the last cycle with IGLOO, the only ones with euler<fam> files
ltags() { local i out=""; for i in $(seq "$1" "$2"); do out="$out,-$i"; done; echo "${out#,},''"; }

# --- cycles that do not share their steps ---------------------------------------------------------------------------
d=$(steady dcoup "1 5 20 20" "5 5 5 5" "1 1 1 1" 15); go "$d"
judge dcoup files "$d" --steady --sweeps 46 --every 15 --mose 1:75,2:150,3:225 --ice 1:15,2:30,3:45 \
  --igloo="-step1,-step6,-1,-step26,-2,-3,''" --igloo-last="-2,-3,''"

d=$(steady ends "1 4 2 8" "5 5 5 5" "1 1 1 1"); go "$d"
judge ends files "$d" --steady --sweeps 15 --mose '' --ice '' --igloo="-step1,-step5,-step7,''" --igloo-last="''"

d=$(steady every "1 5 20 20" "5 5 5 5" "1 1 1 1" 1); go "$d"
judge every files "$d" --steady --sweeps 46 --every 1 --mose "$(seqs 45 5)" --ice "$(seqs 45 1)" --igloo="$(tags 45)" \
  --igloo-last="$(ltags 27 45)"

d=$(steady own "1 5 20 20" "5 5 5 5" "1 1 1 1" 1); key "$d" MOSE-IO sol-diter 5; key "$d" ICE-IO sol-diter 1; go "$d"
judge own files "$d" --steady --sweeps 46 --mose "$(seqs 46 5)" --ice "$(seqs 46 1)" --igloo="$(tags 45)" \
  --igloo-last="$(ltags 27 45)"
judge own-vs-every bytes "$run/own" "$run/every" --upto 45

d=$(steady solver-off "1 5 20 20" "5 0 5 5" "1 1 0 1" 5); go "$d"
judge solver-off files "$d" --steady --sweeps 46 --mose 1:5,2:25,3:50,4:75,5:100,6:125,7:150,8:175,9:200 \
  --ice 1:5,2:6,3:10,4:15,5:20,6:25 --igloo="-step1,-1,-step6,-2,-3,-4,-5,-step26,-6,-7,-8,-9,''" \
  --igloo-last="-6,-7,-8,-9,''"

d=$(steady over "1 4 2 8" "5 5 5 5" "1 1 1 1" 5); for s in MOSE ICE; do key "$d" $s-IO sol-overwrite true; done; go "$d"
judge over files "$d" --steady --sweeps 15 --overwrite --igloo="''" --writes 5 --hydra-writes 4

d=$(steady tail "1 4 2 8" "5 5 5 5" "1 1 1 1"); key "$d" HYDRA-Parameters IGLOO-coupling "sources sources sources none"
go "$d"
judge tail files "$d" --steady --sweeps 7 --mose '' --ice '' --igloo="-step1,-step5,''" --igloo-last="''"
expect "tail: no notice of the last sweep's tag" eval "! grep -q 'carry the tag' '$d/run.log'"

d=$(steady own-mid "2 3" "130 130" "1 1"); key "$d" MOSE-IO sol-diter 100; go "$d"
judge own-mid files "$d" --steady --sweeps 5 --mose 1:100,2:200,3:300,4:400,5:500,6:600 --ice '' \
  --igloo="-step2,''" --igloo-last="''"

d=$(steady inert "1 4 2 8" "5 5 5 5" "1 1 1 1"); key "$d" HYDRA-IO sol-diter 7; go "$d"
expect "inert: the Outputs item says sol-diter times the shared steps only" \
  grep -qF '[HYDRA-IO] sol-diter, sol-dtime time the shared steps only: this run has none' "$d/run.log"
expect "inert: OUTPUT/ byte-identical to ends'" diff -rq "$d/OUTPUT" "$run/ends/OUTPUT"

judge dcoup-vs-every same "$run/dcoup" "$run/every" --map="-step1=-1,-step6=-6,-1=-15,-step26=-26,-2=-30,-3=-45,="

# restart: two parts of 3 steps
d=$run/restart; rm -rf "$d" "$d-2"; mkdir -p "$d"
cp -rpL "$M2/validation/JPL-Eulerian-20micron/INPUT" "$M2/validation/JPL-Eulerian-20micron/MESH" \
        "$M2/validation/JPL-Eulerian-20micron/input.ini" "$d/"
key "$d" HYDRA-Parameters N-coupling 3; key "$d" HYDRA-Parameters MOSE-iter 100; key "$d" HYDRA-Parameters ICE-iter 50
key "$d" ICE-Parameters res-threshold 0
for s in MOSE ICE; do key "$d" $s-IO sol-diter 1000000000; key "$d" $s-IO sol-overwrite false; done
key "$d" HYDRA-IO sol-dcoupling 2
go "$d"
judge restart-1 files "$d" --steady --mp gas- --ip part- --mose 1:200 --ice 1:100
cp -rp "$d" "$d-2"; key "$d-2" MOSE-Parameters newrun false; key "$d-2" ICE-Parameters newrun false; keep "$d-2"
judge restart-2 files "$d-2" --steady --mp gas- --ip part- --mose 1:200,2:500 --ice 1:100,2:250

# the sweep before each re-read of input.ini writes; its files are those of the same sweep when every sweep writes
d=$(steady reread "10" "100" "1"); key "$d" HYDRA-IO ini-diter 5; go "$d"
judge reread files "$d" --sweeps 10 --igloo="-step4,-step9,''"
e=$(steady reread-every "10" "100" "1"); key "$e" HYDRA-IO ini-diter 1; go "$e"
judge reread-every files "$e" --sweeps 10 --igloo="-step1,-step2,-step3,-step4,-step5,-step6,-step7,-step8,-step9,''"
judge reread igloo-same "$d" "$e"

# IGLOO switched off mid-cycle by a re-read: its last sweep (step 4), the one before the re-read, writes
d=$(steady off "10" "100" "1"); key "$d" HYDRA-IO ini-diter 5; midrun "$d" HYDRA-Parameters IGLOO-coupling none
judge off off "$d" --sweeps 4 --igloo=-step4 --disk=-step4
d=$(steady off-k "10" "100" "1" 3); key "$d" HYDRA-IO ini-diter 5; midrun "$d" HYDRA-Parameters IGLOO-coupling none
judge off-k off "$d" --sweeps 4 --igloo=-1,-step4 --disk=-step4
judge off-k files "$d" --steady --mose 1:300,2:600,3:900 --ice 1:3,2:6,3:9
d=$(steady off-over "10" "100" "1" 3); key "$d" HYDRA-IO ini-diter 5
for s in MOSE ICE; do key "$d" $s-IO sol-overwrite true; done; midrun "$d" HYDRA-Parameters IGLOO-coupling none
judge off-over off "$d" --sweeps 4 --writes 2 --igloo="''"

# sol-dcoupling added and changed by a re-read: the count of coupling steps runs on
d=$(steady k-add "10" "100" "1"); key "$d" HYDRA-IO ini-diter 5; midrun "$d" HYDRA-IO sol-dcoupling 3
judge k-add files "$d" --steady --sweeps 10 --mose 1:600,2:900 --ice 1:6,2:9 --igloo="-step4,-1,-2,''"
d=$(steady k-change "10" "100" "1" 4); key "$d" HYDRA-IO ini-diter 5; midrun "$d" HYDRA-IO sol-dcoupling 3
judge k-change files "$d" --steady --sweeps 10 --mose 1:400,2:600,3:900 --ice 1:4,2:6,3:9 --igloo="-1,-2,-3,''"

d=$(steady zero "1" "5" "1" 0); RUN_TIMEOUT=300 runin "$d"; rc=$?
expect "zero: sol-dcoupling = 0 stops at set-up (exit $rc)" eval "[ $rc != 0 ] && \
  grep -qF '[ERROR] HYDRA-IO: sol-dcoupling, sol-diter and sol-dtime must be > 0.' '$d/run.log' && \
  ! grep -q 'GAME OVER' '$d/run.log'"

# --- shared steps -----------------------------------------------------------------------------------------------------
d=$(together shared-diter 40); key "$d" MOSE-IO sol-diter 10; key "$d" HYDRA-IO sol-diter 11; go "$d"
judge shared-diter files "$d" --mp gas- --ip part- --mose 1:10,2:11,3:20,4:22,5:30,6:33,7:40 --ice 1:11,2:22,3:33

d=$(together shared-both 40); key "$d" MOSE-IO sol-diter 10; key "$d" HYDRA-IO sol-diter 20; go "$d"
judge shared-both files "$d" --mp gas- --ip part- --mose 1:10,2:20,3:30,4:40 --ice 1:20

d=$(together shared-dtime 40); key "$d" ICE-Numerics dt-max 3.2e-6; key "$d" HYDRA-IO sol-dtime 1.1e-5; go "$d"
judge shared-dtime dtime "$d" --mp gas- --ip part- --dtime 1.1e-5

finish
