#!/bin/bash
#===============================================================================
#  test/coupled-307/switch_mid_run.sh [scratch-root] [hydra_MF]
#
#  hydra-MF reads input.ini again during the run, every [HYDRA-IO] ini-diter coupling steps, and
#  [HYDRA-Parameters] time-accurate with it: a run can change between the step in which each solver takes its
#  own stages and the stage-by-stage step. [HYDRA-Ablation] env-dump keeps one form of rows (a row per FUSS
#  step, or a row per stage): a run that changes its step while it holds rows of one form must stop at the first
#  exchange of the other, instead of leaving those rows out of the file. Two runs of this case's deck
#  (generate.py) with env-dump set, input.ini read at every coupling step (ini-diter = 1) and [FUSS-Numerics]
#  vnn = 2.5e-7 (a step of its own with which FUSS runs this deck; with the deck's 0.25 its first step fails):
#  (1) started with time-accurate = false (each solver its own stages), then set to true: stage by stage;
#  (2) started with time-accurate = true (stage by stage), then set to false.
#  A third run, without env-dump, 10 coupling steps: (3) [HYDRA-IO] coupling-wall set to false: the steps after the
#  change make no exchange and iterate no stage, and the report's line of each must end without the iteration's
#  counts and count no held face (both are those of the step that ends, not of the last step that exchanged); the
#  wall file's h_r of three faces is raised above the wall's enthalpy, so that MOSE's coefficient there is negative
#  and held at every exchange. Exit 0; the counts and held faces on the steps up to the change (at least 1 to 5),
#  no counts and held 0 on those after it (at least the last).
#  A fourth, in the loose mode ([HYDRA-Parameters] time-accurate = false, the solid's vnn 2.5e-7), 10 coupling steps:
#  (4) [HYDRA-Ablation] coefficient-relaxation set from 1 to 0.25 at the same point: hydra reads the factor at setup
#  only, so the run must go on with 1: exit 0, no warning of the factor, and on every report line the coefficient's
#  change equal to MOSE's raw change (max d(rhoeUeCH)/rhoeUeCH = max dC_raw/C, as printed).
#  The log of each run goes through a pipe; at the coupler's report of step 5 the reader stops reading, so that
#  the run cannot go further than the log the pipe and the two buffers around it hold; input.ini is then
#  replaced by its switched copy through a rename (a reading sees the old file or the new one, never a part of
#  each) and the run let go. Each run must exit 1 with the refusal's text, the two steps named in the order of
#  its change, after step 5 and before its last step (600); a run that ended before the switch is a failure of
#  its own. Prints PASS/FAIL lines; exits non-zero on a failure. Works on the checkout it is in.
#  Defaults: scratch /tmp/coupled-307-switch-$USER, executable <checkout>/bin/hydra_MF.
#===============================================================================
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
SCRATCH=${1:-${COUPLED307_SCRATCH:-/tmp/coupled-307-switch-$USER}}
MF=${2:-$ROOT/bin/hydra_MF}
ONE_FORM='[HYDRA-Ablation] env-dump keeps one form of rows, and this run changed its step while running'
rc=0

# deck <name> <start> <then>: the deck with env-dump, input.ini read at every coupling step and FUSS's vnn,
# [HYDRA-Parameters] time-accurate = <start> in input.ini and <then> in input.ini.switched (one line apart).
# 0 when every edit landed (a sed can match nothing)
deck () {
  local D=$SCRATCH/$1 n
  python3 "$HERE/generate.py" "$D" > /dev/null || { echo "FAIL  generate.py"; exit 1; }
  sed -i 's/^wall-file \(.*\)$/wall-file \1\nenv-dump       = env.txt/' "$D/input.ini"
  sed -i 's/^coupling-overwrite = false$/coupling-overwrite = false\nini-diter = 1/' "$D/input.ini"
  sed -i '/^\[FUSS-Numerics\]/,/^\[/ s/^vnn .*$/vnn                   = 2.5e-7/' "$D/input.ini"
  cp "$D/input.ini" "$D/input.ini.switched"
  sed -i "/^\[HYDRA-Parameters\]/,/^\[/ s/^time-accurate = true\$/time-accurate = $2/" "$D/input.ini"
  sed -i "/^\[HYDRA-Parameters\]/,/^\[/ s/^time-accurate = true\$/time-accurate = $3/" "$D/input.ini.switched"
  n=$(diff "$D/input.ini" "$D/input.ini.switched" | grep -c '^[<>]')
  if [ "$(grep -c '^env-dump       = env.txt$' "$D/input.ini")" = 1 ] && \
     [ "$(grep -c '^ini-diter = 1$' "$D/input.ini")" = 1 ] && [ "$n" = 2 ] && \
     [ "$(sed -n '/^\[HYDRA-Parameters\]/,/^\[/p' "$D/input.ini" | grep -c "^time-accurate = $2\$")" = 1 ] && \
     [ "$(sed -n '/^\[HYDRA-Parameters\]/,/^\[/p' "$D/input.ini.switched" | grep -c "^time-accurate = $3\$")" = 1 ] && \
     [ "$(sed -n '/^\[FUSS-Numerics\]/,/^\[/p' "$D/input.ini" | grep -c '^vnn                   = 2.5e-7$')" = 1 ]; then
    return 0
  fi
  echo "FAIL  $1: the deck's edits did not land (lines apart: $n)"; rc=1; return 1
}

# switched <case-dir>: the run on one thread from the case directory, its log through a pipe into run.log. At the
# first line holding the report of step 5 the reader stops reading until the file "go" is there; meanwhile
# input.ini.switched is renamed over input.ini, only while the run still goes (no exit code yet). The run's exit
# code in <case-dir>/exit; <case-dir>/switched when the rename was made
switched () {
  local d=$1 pid
  ( cd "$d" || exit 9
    ls INPUT/*phase.txt > filelist.txt
    mkdir -p bin OUTPUT
    cp "$MF" bin/hydra
    ulimit -s unlimited
    { OMP_NUM_THREADS=1 KMP_STACKSIZE=100M ./bin/hydra 2>&1; echo $? > exit; } |
      awk '{print; fflush()}
           !h && index($0, "[hydra 307] step 5  t") {
             h = 1
             system("touch held; n=0; until [ -f go ] || [ $n -ge 6000 ]; do sleep 0.05; n=$((n+1)); done")
           }' > run.log ) &
  pid=$!
  until [ -f "$d/held" ]; do kill -0 $pid 2>/dev/null || break; sleep 0.05; done
  if [ -f "$d/held" ] && [ ! -f "$d/exit" ]; then mv "$d/input.ini.switched" "$d/input.ini" && touch "$d/switched"; fi
  touch "$d/go"
  wait $pid
}

# verdict <name> <case-dir> <text>: switched while running, exit 1, the refusal with its two steps in that order on
# one line, the last report after step 5 and before step 600
verdict () {
  local d=$2 e last err
  e=$(cat "$d/exit" 2>/dev/null || echo none)
  last=$(grep -o '\[hydra 307\] step [0-9]*' "$d/run.log" | tail -1 | awk '{print $4}')
  err=$(grep -m1 '\[ERROR\]' "$d/run.log" | sed 's/^ *//' | cut -c1-200)
  if [ ! -f "$d/switched" ]; then
    echo "FAIL  $1: the run ended before the switch (exit $e, last step ${last:-none}): $err"
    rc=1
  elif [ "$e" = 1 ] && grep -F -- "$ONE_FORM" "$d/run.log" | grep -qF -- "$3" && \
       [ "${last:-0}" -ge 5 ] && [ "${last:-0}" -lt 600 ]; then
    echo "PASS  $1 (exit 1 after step $last)"
  else
    echo "FAIL  $1 (exit $e, last step ${last:-none}): $err"; rc=1
  fi
}

[ -x "$MF" ] || { echo "FAIL  no executable $MF"; exit 1; }
rm -rf "$SCRATCH"; mkdir -p "$SCRATCH"

# (1) each solver its own stages, then stage by stage
if deck to-stages false true; then
  switched "$SCRATCH/to-stages"
  verdict "hydra-MF with env-dump stops a run set to time-accurate while running (rows per FUSS step, then stage by stage)" \
    "$SCRATCH/to-stages" "FUSS step(s) with each solver taking its own stages, now stage by stage"
fi

# (2) stage by stage, then each solver its own stages
if deck to-per-solver true false; then
  switched "$SCRATCH/to-per-solver"
  verdict "hydra-MF with env-dump stops a time-accurate run set to time-accurate = false while running (rows per stage first)" \
    "$SCRATCH/to-per-solver" "step(s) stage by stage, now each solver takes its own stages"
fi

# (3) the coupled walls' exchange switched off while running, on the stage-by-stage path
D=$SCRATCH/coupling-off
python3 "$HERE/generate.py" "$D" > /dev/null || { echo "FAIL  generate.py"; exit 1; }
sed -i 's/^N-coupling = 600$/N-coupling = 10/' "$D/input.ini"
W=$D/INPUT/plate-ablation-wall.dat
awk '$1 == 1 && $2 <= 3 && $3 == 30 && $4 == 1 && $5 == 4 && NF >= 6 { $6 = "1.0e7" } { print }' "$W" > "$W.held" &&
  mv "$W.held" "$W"
sed -i 's/^coupling-overwrite = false$/coupling-overwrite = false\nini-diter = 1/' "$D/input.ini"
cp "$D/input.ini" "$D/input.ini.switched"
sed -i '/^\[HYDRA-IO\]/,/^\[/ s/^coupling-wall  = true$/coupling-wall  = false/' "$D/input.ini.switched"
if [ "$(grep -c '^N-coupling = 10$' "$D/input.ini")" = 1 ] && [ "$(grep -c '^ini-diter = 1$' "$D/input.ini")" = 1 ] && \
   [ "$(diff "$D/input.ini" "$D/input.ini.switched" | grep -c '^[<>]')" = 2 ] && \
   grep -q '^coupling-wall  = false$' "$D/input.ini.switched" && [ "$(grep -c '^1 [123] 30 1 4 1.0e7 ' "$W")" = 3 ]; then
  switched "$D"
  e=$(cat "$D/exit" 2>/dev/null || echo none)
  # the report's lines in order, 1 with the counts and 0 without; k = the lines with them before the first without
  marks=$(grep '\[hydra 307\] step' "$D/run.log" | awk '{print (index($0, "  iter max ") ? 1 : 0)}' | tr -d '\n')
  k=$(echo "$marks" | awk '{print index($0 "0", "0") - 1}')
  # the held faces of each line, in order
  held=$(grep '\[hydra 307\] step' "$D/run.log" | sed 's/.* held \([0-9]*\) .*/\1/' | tr '\n' ' ')
  hk=$(echo "$held" | awk -v k="$k" '{ n = 0; for (i = 1; i <= NF; i++) if ((i <= k) == ($i > 0)) n++; print n }')
  what="the report's line without the iteration's counts on the steps without an exchange after coupling-wall is set to"
  what="$what false while running, and held 0"
  if [ -f "$D/switched" ] && [ "$e" = 0 ] && [ ${#marks} = 10 ] && [ "$k" -ge 5 ] && [ "$k" -lt 10 ] && \
     ! echo "${marks:$k}" | grep -q 1 && [ "$hk" = 10 ]; then
    echo "PASS  hydra-MF: $what (counts on steps 1-$k of 10, exit 0)"
  else
    echo "FAIL  hydra-MF: $what (exit $e, switched $([ -f "$D/switched" ] && echo yes || echo no), the lines with" \
         "the counts, in order: ${marks:-none}; held: ${held:-none}):" \
         "$(grep -m1 '\[ERROR\]' "$D/run.log" | sed 's/^ *//' | cut -c1-200)"
    rc=1
  fi
else
  echo "FAIL  coupling-off: the deck's edits did not land"; rc=1
fi

# (4) coefficient-relaxation changed from 1 to 0.25 while running, in the loose mode
D=$SCRATCH/relax-change
python3 "$HERE/generate.py" "$D" > /dev/null || { echo "FAIL  generate.py"; exit 1; }
sed -i 's/^N-coupling = 600$/N-coupling = 10/' "$D/input.ini"
sed -i 's/^coupling-overwrite = false$/coupling-overwrite = false\nini-diter = 1/' "$D/input.ini"
sed -i '/^\[HYDRA-Parameters\]/,/^\[/ s/^time-accurate = true$/time-accurate = false/' "$D/input.ini"
sed -i '/^\[FUSS-Numerics\]/,/^\[/ s/^vnn .*$/vnn                   = 2.5e-7/' "$D/input.ini"
sed -i 's/^wall-file \(.*\)$/wall-file \1\ncoefficient-relaxation = 1/' "$D/input.ini"
cp "$D/input.ini" "$D/input.ini.switched"
sed -i 's/^coefficient-relaxation = 1$/coefficient-relaxation = 0.25/' "$D/input.ini.switched"
if [ "$(grep -c '^N-coupling = 10$' "$D/input.ini")" = 1 ] && [ "$(grep -c '^ini-diter = 1$' "$D/input.ini")" = 1 ] && \
   [ "$(sed -n '/^\[HYDRA-Parameters\]/,/^\[/p' "$D/input.ini" | grep -c '^time-accurate = false$')" = 1 ] && \
   [ "$(sed -n '/^\[FUSS-Numerics\]/,/^\[/p' "$D/input.ini" | grep -c '^vnn                   = 2.5e-7$')" = 1 ] && \
   [ "$(grep -c '^coefficient-relaxation = 1$' "$D/input.ini")" = 1 ] && \
   [ "$(diff "$D/input.ini" "$D/input.ini.switched" | grep -c '^[<>]')" = 2 ]; then
  switched "$D"
  e=$(cat "$D/exit" 2>/dev/null || echo none)
  n=$(grep -c '\[hydra 307\] step' "$D/run.log")
  w=$(grep -c 'while FUSS advances in physical time' "$D/run.log")
  # the report lines whose coefficient's change differs from MOSE's raw change
  apart=$(grep '\[hydra 307\] step' "$D/run.log" | \
    sed 's/.*max d(rhoeUeCH)\/rhoeUeCH *\([^ ]*\) .*max dC_raw\/C *\([^ ]*\).*/\1 \2/' | awk '$1 != $2' | wc -l)
  what="the factor read at setup only: coefficient-relaxation set from 1 to 0.25 while running changes nothing"
  if [ -f "$D/switched" ] && [ "$e" = 0 ] && [ "$n" = 10 ] && [ "$w" = 0 ] && [ "$apart" = 0 ]; then
    echo "PASS  hydra-MF: $what (10 report lines, the changes equal on each, no warning, exit 0)"
  else
    echo "FAIL  hydra-MF: $what (exit $e, switched $([ -f "$D/switched" ] && echo yes || echo no), $n report lines," \
         "$apart with the changes apart, $w warning lines): $(grep -m1 '\[ERROR\]' "$D/run.log" | sed 's/^ *//' | cut -c1-200)"
    rc=1
  fi
else
  echo "FAIL  relax-change: the deck's edits did not land"; rc=1
fi

[ $rc = 0 ] && echo PASS || echo FAIL
exit $rc
