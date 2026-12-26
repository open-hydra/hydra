#!/bin/bash
#===============================================================================
#  test/coupled-307/switch_time_accurate.sh [scratch-root] [hydra_MF]
#
#  [HYDRA-Ablation] coefficient-relaxation below 1 is accepted when the coupling is not time-accurate and refused in a
#  time-accurate run (refusals.sh (20), (21), at setup). hydra-MF reads input.ini again during the run, every
#  [HYDRA-IO] ini-diter coupling steps, and [HYDRA-Parameters] time-accurate with it: a run started with
#  time-accurate = false and coefficient-relaxation = 0.8 whose input.ini then says time-accurate = true must stop at
#  the first exchange of the ablating wall after the reading that finds the change, before a relaxed coefficient is
#  handed FUSS. Two runs of this case's deck (generate.py), input.ini read at every coupling
#  step (ini-diter = 1): (1) MOSE and FUSS RK3, stage by stage once time-accurate; (2) FUSS RK2 under MOSE RK3, each
#  solver its own stages. The log of each run goes through a pipe; at the coupler's report of step 5 the reader stops
#  reading, so the run cannot go further than the log the pipe and the two buffers around it hold; input.ini is then
#  replaced by its switched copy through a rename (a reading sees the old file or the new one, never a part of each)
#  and the run let go. Each run must exit 1 with the refusal's text and the clause that names the change during the
#  run, after step 5 and before its last step (600); a run that ended before the switch is a failure of its own.
#  Prints PASS/FAIL lines; exits non-zero on a failure. Works on the checkout it is in.
#  Defaults: scratch /tmp/coupled-307-switch-$USER, executable <checkout>/bin/hydra_MF.
#===============================================================================
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
SCRATCH=${1:-${COUPLED307_SCRATCH:-/tmp/coupled-307-switch-$USER}}
MF=${2:-$ROOT/bin/hydra_MF}
CHANGED='[HYDRA-Parameters] time-accurate became true during the run'
rc=0

# deck <name>: the deck with coefficient-relaxation = 0.8, input.ini read at every coupling step and the solid's vnn
# 2.5e-7; input.ini.switched
# is that file, input.ini the same with time-accurate = false in [HYDRA-Parameters] (one line apart)
deck () {
  local D=$SCRATCH/$1
  python3 "$HERE/generate.py" "$D" > /dev/null || { echo "FAIL  generate.py"; exit 1; }
  sed -i "s/^wall-file \(.*\)$/wall-file \1\ncoefficient-relaxation = 0.8/" "$D/input.ini"
  sed -i 's/^coupling-overwrite = false$/coupling-overwrite = false\nini-diter = 1/' "$D/input.ini"
  # the solid's own step of the loose start is proportional to its vnn: the deck's 0.25 takes the plate's
  # leading-edge cell out of its energy table in the first coupling step; 2.5e-7 gives a step of the order of
  # the gas's time-accurate one
  sed -i '/^\[FUSS-Numerics\]/,/^\[/ s/^vnn .*$/vnn                   = 2.5e-7/' "$D/input.ini"
  cp "$D/input.ini" "$D/input.ini.switched"
  sed -i '/^\[HYDRA-Parameters\]/,/^\[/ s/^time-accurate = true$/time-accurate = false/' "$D/input.ini"
}

# made <name>: the deck's edits all landed (each sed can match nothing)
made () {
  local D=$SCRATCH/$1 n
  n=$(diff "$D/input.ini" "$D/input.ini.switched" | grep -c '^[<>]')
  if [ "$(grep -c '^coefficient-relaxation = 0.8$' "$D/input.ini")" = 1 ] && \
     [ "$(grep -c '^ini-diter = 1$' "$D/input.ini")" = 1 ] && [ "$n" = 2 ] && \
     [ "$(grep -c '^vnn                   = 2.5e-7$' "$D/input.ini")" = 1 ] && \
     grep -q '^time-accurate = false$' "$D/input.ini" && grep -q '^time-accurate = true$' "$D/input.ini.switched"; then
    return 0
  fi
  echo "FAIL  $1: the deck's edits did not land (lines apart: $n)"; rc=1; return 1
}

# switched <case-dir>: one thread, from the case directory, the log through a pipe into run.log; at the first line
# holding the report of step 5 the reader stops reading until input.ini.switched is renamed over input.ini. The exit
# code of the run in <case-dir>/exit; <case-dir>/switched when the rename was made while the run was going
switched () {
  local d=$1 pid
  ( cd "$d" || exit 9
    ls INPUT/*phase.txt > filelist.txt
    mkdir -p bin OUTPUT
    cp "$MF" bin/hydra
    ulimit -s unlimited
    { OMP_NUM_THREADS=1 KMP_STACKSIZE=100M ./bin/hydra 2>&1; echo $? > exit; } |
      awk '{print; fflush()} !h && index($0, "[hydra 307] step 5  t") {h = 1; system("touch held; n=0; until [ -f go ] || [ $n -ge 6000 ]; do sleep 0.05; n=$((n+1)); done")}' \
      > run.log ) &
  pid=$!
  until [ -f "$d/held" ]; do kill -0 $pid 2>/dev/null || break; sleep 0.05; done
  if [ -f "$d/held" ] && [ ! -f "$d/exit" ]; then mv "$d/input.ini.switched" "$d/input.ini" && touch "$d/switched"; fi
  touch "$d/go"
  wait $pid
}

# verdict <name> <case-dir> <text>: switched while running, exit 1, the refusal's text and the clause on one line,
# the last report after step 5 and before step 600
verdict () {
  local d=$2 e last
  e=$(cat "$d/exit" 2>/dev/null || echo none)
  last=$(grep -o '\[hydra 307\] step [0-9]*' "$d/run.log" | tail -1 | awk '{print $4}')
  if [ ! -f "$d/switched" ]; then
    echo "FAIL  $1: the run ended before the switch (exit $e, last step ${last:-none}): $(grep -m1 '\[ERROR\]' "$d/run.log" | sed 's/^ *//')"
    rc=1
  elif [ "$e" = 1 ] && grep -F -- "$3" "$d/run.log" | grep -qF -- "$CHANGED" && \
       [ "${last:-0}" -ge 5 ] && [ "${last:-0}" -lt 600 ]; then
    echo "PASS  $1 (exit 1 after step $last)"
  else
    echo "FAIL  $1 (exit $e, last step ${last:-none}): $(grep -m1 '\[ERROR\]' "$d/run.log" | sed 's/^ *//')"; rc=1
  fi
}

[ -x "$MF" ] || { echo "FAIL  no executable $MF"; exit 1; }
rm -rf "$SCRATCH"; mkdir -p "$SCRATCH"

# (1) stage by stage once time-accurate: MOSE and FUSS RK3, as the deck
deck switch-stages
if made switch-stages; then
  switched "$SCRATCH/switch-stages"
  verdict "hydra-MF stops a loose run with coefficient-relaxation < 1 set to time-accurate, stage by stage" \
    "$SCRATCH/switch-stages" "coefficient-relaxation must be 1 when MOSE and FUSS advance stage by stage"
fi

# (2) the per-solver path once time-accurate: FUSS RK2 under MOSE RK3
deck switch-per-solver
for f in input.ini input.ini.switched; do
  sed -i '/^\[FUSS-Numerics\]/,/^\[/ s/^time-scheme .*$/time-scheme           = RK2/' "$SCRATCH/switch-per-solver/$f"
done
if made switch-per-solver; then
  if [ "$(grep -c '^time-scheme           = RK2$' "$SCRATCH/switch-per-solver/input.ini")" = 1 ]; then
    switched "$SCRATCH/switch-per-solver"
    verdict "hydra-MF stops a loose run with coefficient-relaxation < 1 set to time-accurate, on the per-solver path" \
      "$SCRATCH/switch-per-solver" "coefficient-relaxation must be 1 in a time-accurate run"
  else
    echo "FAIL  switch-per-solver: FUSS's time-scheme was not set to RK2"; rc=1
  fi
fi

[ $rc = 0 ] && echo PASS || echo FAIL
exit $rc
