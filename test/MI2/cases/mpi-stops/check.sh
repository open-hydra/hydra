#!/bin/bash
# check.sh <run-dir> <exe>
# The refusals, the stops and the readings that every rank must take together, on 2 MPI ranks (an MPI build of
# hydra-MI2), on mpi-ice's deck unless said. A refusal or a stop ends every rank with its message and an exit code that
# is neither 0 nor the time limit's 124 (a rank left waiting for the others would reach the limit). Claims:
#  igloo   : igloo-exchange (IGLOO) on 2 ranks is refused at set-up;
#  abort   : OUTPUT/part-coupling.tec.part a folder: rank 0 cannot write ICE's hand-off and stops alone (MI2_Abort):
#            MPI_ABORT ends the other rank;
#  setup   : rank 0 runs in one folder, rank 1 in another whose input.ini differs (an allowed key that MI2 refuses):
#            both ranks say that they did not read the same input.ini;
#  reread  : the same two folders, the files equal at the start, input.ini read again at every coupling step; rank 1's
#            file loses its N-coupling line during the run (after cycle 2's fifth report): rank 0's text is every
#            rank's, so the run ends, its OUTPUT/ and report equal those of the run without the change;
#  handoff : mpi-ice on 2 ranks leaves ICE's hand-off; restarted from it (newrun = false for MOSE and ICE) on 2 ranks,
#            every rank reads it back, and OUTPUT/ and the report equal those of the restart on 1 rank; restarted with
#            rank 1 in a copy without the hand-off, every rank goes without it (ICE iterates in a time-accurate cycle:
#            every rank stops), with rank 1's reason and its number.
# MI2_MPIEXEC names the launcher (default mpiexec); one thread per rank.
export LC_ALL=C OMP_NUM_THREADS=1
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
M2=$(dirname "$cases"); mpx=${MI2_MPIEXEC:-mpiexec}; lim=${RUN_TIMEOUT:-300}
command -v "$mpx" > /dev/null || { ko "no $mpx on PATH: load the MPI environment"; finish; }
# stopped <label> <exit> <log> <message>...: refused or stopped with every message in the log, before GAME OVER
stopped() {
  local l=$1 rc=$2 log=$3 m ok=1; shift 3
  [ "$rc" != 0 ] && [ "$rc" != 124 ] && ! grep -q 'GAME OVER' "$log" || ok=0
  for m in "$@"; do grep -qF -- "$m" "$log" || ok=0; done
  expect "$l (exit $rc)" [ $ok = 1 ]
}
# prep <dir> [keep]: its filelist.txt, and an empty OUTPUT/ unless keep
prep() { (cd "$1" && { [ "${2:-}" = keep ] || { rm -rf OUTPUT && mkdir OUTPUT; }; } && ls INPUT/*phase.txt > filelist.txt); }
# go <dir> <ranks>: the run of <dir> as it is (its OUTPUT/ kept)
go() { (cd "$1" && ulimit -s unlimited && KMP_STACKSIZE=100M timeout "$lim" "$mpx" -n "$2" "$exe" > run.log 2>&1); }
# pair <a> <b>: rank 0 in <a>, rank 1 in <b>, each with its own files; log <a>/run.log
pair() { (cd "$1" && ulimit -s unlimited && KMP_STACKSIZE=100M timeout "$lim" "$mpx" -n 1 "$exe" : -n 1 \
            bash -c "cd '$2' && exec '$exe'" > run.log 2>&1); }
restart() {  # restart <run dir> <dir>: a copy of the run, newrun = false for MOSE and ICE
  rm -rf "$2"; cp -rp "$1" "$2"; rm -f "$2"/MI2-rank*.log
  sed -i -e '/^\[MOSE-Parameters\]/a newrun = false' -e '/^\[ICE-Parameters\]/a newrun = false' "$2/input.ini"
  [ "$(grep -c '^newrun = false$' "$2/input.ini")" = 2 ] || ko "$(basename "$2"): newrun not set"
}

# --- igloo
d=$(variant igloo "$cases/igloo-exchange"); prep "$d"; go "$d" 2; rc=$?
stopped "igloo: IGLOO on 2 ranks refused" $rc "$d/run.log" '[ERROR] MI2: IGLOO on more than one MPI rank is not available yet'

# --- abort
d=$(variant abort "$cases/mpi-ice"); prep "$d"; mkdir "$d/OUTPUT/part-coupling.tec.part"; go "$d" 2; rc=$?
stopped "abort: rank 0 cannot write the hand-off and ends every rank" $rc "$d/run.log" \
  '[ERROR] MI2: cannot write OUTPUT/part-coupling.tec.part'
expect "abort: by MPI_ABORT (the launcher's line: Open MPI's or Intel MPI's)" \
  grep -qE 'MPI_ABORT was invoked on rank 0|MPI_Abort\(MPI_COMM_WORLD, 1\) - process 0' "$d/run.log"

# --- setup
a=$(variant setup-a "$cases/mpi-ice"); b=$(variant setup-b "$cases/mpi-ice")
printf '\n[HYDRA-Multigrid]\ncycle = v\n' >> "$b/input.ini"; prep "$a"; prep "$b"; pair "$a" "$b"; rc=$?
SAME='[ERROR] MI2: the MPI ranks did not all read the same input.ini'
stopped "setup: input.ini differs between the ranks at set-up: rank 0 says so" $rc "$a/run.log" "$SAME"
expect "setup: rank 1 says so in its log" grep -qF -- "$SAME" "$b/MI2-rank1.log"

# --- reread
u=$(variant reread-one "$cases/mpi-ice"); sed -i 's/^ini-diter *=.*/ini-diter = 1/' "$u/input.ini"
grep -q '^ini-diter = 1$' "$u/input.ini" || ko "reread: no ini-diter line to edit"
a=$(variant reread-a "$u"); b=$(variant reread-b "$u")
prep "$u"; go "$u" 2; expect "reread: the run on two ranks in one folder ends" ended "$u/run.log"
prep "$a"; prep "$b"
( cd "$a" && ulimit -s unlimited && GFORTRAN_UNBUFFERED_PRECONNECTED=y KMP_STACKSIZE=100M timeout "$lim" "$mpx" -n 1 "$exe" \
    : -n 1 bash -c "cd '$b' && exec '$exe'" > run.log 2>&1; echo $? > rc ) &
pid=$!
n=0
until grep -q '\[MI2-report\] cycle 2 step 5 ' "$a/run.log" 2> /dev/null || [ $n -ge 1200 ] || ! kill -0 $pid 2> /dev/null; do
  sleep 0.05; n=$((n + 1))
done
grep -v '^N-coupling' "$b/input.ini" > "$b/input.new" && mv "$b/input.new" "$b/input.ini"
at=$(grep -c '\[MI2-report\] cycle 2 step ' "$a/run.log"); gone=$(grep -c '^N-coupling' "$b/input.ini")
wait $pid; rc=$(cat "$a/rc")
expect "reread: rank 1's input.ini without N-coupling ($gone lines left) from cycle 2's report $at of 200 on" \
  eval "[ $gone = 0 ] && [ $at -ge 5 ] && [ $at -lt 190 ]"
expect "reread: the run goes on with rank 0's text (exit $rc)" eval "[ $rc = 0 ] && ended '$a/run.log'"
expect "reread: OUTPUT/ and [MI2-report] equal those of the run without the change" \
  python3 "$M2/rank_compare.py" "$u" "$a" 0

# --- handoff
w=$(variant handoff "$cases/mpi-ice"); prep "$w"; go "$w" 2
expect "handoff: the run on 2 ranks ends with ICE's hand-off" eval "ended '$w/run.log' && [ -f '$w/OUTPUT/part-coupling.tec' ]"
USED="[MI2] ICE restarts with what its last coupling step handed the gas"
for r in 1 2; do restart "$w" "$run/read-r$r"; prep "$run/read-r$r" keep; go "$run/read-r$r" $r; done
expect "handoff: restarted on 2 ranks, every rank reads it back" \
  eval "ended '$run/read-r2/run.log' && grep -qF -- '$USED' '$run/read-r2/run.log' && grep -qF -- '$USED' '$run/read-r2/MI2-rank1.log'"
expect "handoff: the restart on 2 ranks = the restart on 1 rank (OUTPUT/ and [MI2-report])" \
  python3 "$M2/rank_compare.py" "$run/read-r1" "$run/read-r2" 0
restart "$w" "$run/miss-a"; restart "$w" "$run/miss-b"; rm -f "$run/miss-b/OUTPUT/part-coupling.tec"
prep "$run/miss-a" keep; prep "$run/miss-b" keep; pair "$run/miss-a" "$run/miss-b"; rc=$?
MISS='OUTPUT/part-coupling.tec is missing'; WHO='(on MPI rank 1; another rank had none)'
stopped "handoff: rank 1 without it: every rank goes without it and stops, rank 0 with rank 1's reason" $rc \
  "$run/miss-a/run.log" "$MISS" "$WHO"
expect "handoff: rank 1 says the same in its log" eval "grep -qF -- '$MISS' '$run/miss-b/MI2-rank1.log' && grep -qF -- '$WHO' '$run/miss-b/MI2-rank1.log'"
finish
