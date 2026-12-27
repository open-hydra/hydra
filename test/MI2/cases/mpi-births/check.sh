#!/bin/bash
# check.sh <run-dir> <exe> [legs]
# MOSE, ICE and a steady IGLOO with mass channels on 1, 2 and 4 MPI ranks (an MPI build of hydra-MI2). The deck of this
# folder is ch-gas-igloo (igloo-al: liquid aluminium burning with the steam of the gas, the alumina it generates born
# in ICE's phase partE) cut into four blocks of 5 cells along x (make_blocks.py; the x pair periodic across blocks 1
# and 4, the y pair of each block with itself), its gas -> IGLOO channel cond and a second one cond2, both born at
# birth-d = 2e-6 m (births of IGLOO's phase in every cell of the gas), the four streams one per block. MOSE's
# partition: block b on rank (b - 1) mod r (2 ranks: blocks 1 and 3 on rank 0, 2 and 4 on rank 1). The streams barely
# move (0.5 m/s): no parcel crosses a face between blocks, but a stream starts on rank 0 (it has no injection cell), so
# those of the blocks of other ranks are handed over once at time 0 (K = 1).
# Legs (the third argument: a comma-separated list, default all):
#   births : the deck as it is (six coupling steps of 50 MOSE iterations with IGLOO's sources, then one ICE step);
#   gen    : no channel; four sweeps on the frozen gas (MOSE-iter = 0), then two coupling steps of 3 MOSE iterations
#            with IGLOO's last sources in force and IGLOO's generated alumina handed to ICE, ICE not stepped;
#   steady : MOSE, ICE and IGLOO steady with ch-steady's three channels x1 (IGLOO -> ICE, born), x2 (ICE -> IGLOO,
#            relaxation), x3 (gas -> ICE): seven sweeps on the frozen gas (MOSE-iter = 0, ICE-iter = 0; the channels
#            settle after each sweep), three coupling steps of 20 MOSE iterations and 5 ICE iterations with IGLOO not
#            run (IGLOO-coupling = none: the channels whose mass IGLOO holds settle it, Hold), then six sweeps on the
#            gas and ICE they left, both frozen (x2 relaxes ICE's alumina, which ICE took in during the second cycle,
#            into IGLOO's parcels). A channel with an IGLOO end makes the sweeps a fixed-point iteration (the books of
#            a sweep set IGLOO's rates in the next); on ranks a stream of another rank's block, handed over at time 0,
#            runs one iteration behind, so the runs meet only as the books converge: the leg compares the sweeps of
#            converged books (the 7th, the 15th and 16th) and the files at the end.
# Claims:
#  run     : each run ends (GAME OVER, no [ERROR] and no ABORT in any rank's log); rank: MOSE's partition line;
#  moved   : births: each channel moved mass (its report line 'channel <name> moved' > 0 at some step) on every run;
#  births  : births on 2 and 4 ranks: a line ' [IGLOO] block mode: births drained per pass (AL2O3(L)): ...' with two
#            passes or more holding births (a rank drains the births of its blocks pass by pass, birth_pass);
#  floor   : gen, steady: F > 0 from the one-rank run and its three twins at MOSE's cfl raised by k, 2k, 3k ulps (k the
#            first of 1, 16, 256 that moves a resolved output);
#  moved   : steady: x1, x2 and x3 moved mass on every run;
#  near    : gen, steady: on 2 and 4 ranks every file of OUTPUT/ but IGLOO's particle files (steady: but the grid files
#            of sweeps 1 to 6 and 11 to 14), and the report from step 3 on (steady: 15), against one rank's under the
#            floor (rank_compare.py 10 --floor over the three twins, roundoff.txt; steady: --resolved RES), the
#            channels' report lines among them; gen: the report's igloo-gen lines of steps 5 and 6 hold alumina (> 0);
#  same    : steady: IGLOO's particle files of the 7th sweep (the first cycle's last: the gas and ICE frozen) equal one
#            rank's within TOL7 of each column's scale (IGLOO's tests/tools/rank_compare.py: the born parcels' IDs
#            among them); whether they are bit for bit, and those of the last sweep, on the gas MOSE moved, are
#            measured and printed: their z velocity is round-off, which IGLOO's rule (a tolerance times each column's
#            scale) cannot hold.
# MI2_MPIEXEC names the launcher (default mpiexec).
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
case $run in *,*) ko "the run directory $run holds a comma: the floor runs are named comma-separated"; finish;; esac
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd)
MPIEXEC=${MI2_MPIEXEC:-mpiexec}
LEGS=,${3:-births,gen,steady},
PFILES='(trajectories|outloc|scatter|snapshot|planes|injection)-[^/]*\.dat$'
# IGLOO_TOOLS names IGLOO's tests/tools (default src/lib/IGLOO/tests/tools of this tree)
IGLOO_RC=${IGLOO_TOOLS:-$(cd "$M2/../.." && pwd)/src/lib/IGLOO/tests/tools}/rank_compare.py
command -v "$MPIEXEC" > /dev/null || { ko "no $MPIEXEC on PATH: load the MPI environment"; finish; }
[ -f "$IGLOO_RC" ] || { ko "no $IGLOO_RC: IGLOO 2.4 or later (IGLOO_TOOLS)"; finish; }
key() {  # key <dir> <section> <key> <value>: the one line of the key in the section, added at its end when absent
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  awk -v s="[$2]" -v k="$3" '/^\[/ {in_s = ($0 == s)} in_s && $1 == k {n++} END {exit n != 1}' "$1/input.ini" ||
    ko "$(basename "$1"): [$2] $3 could not be set"
}
channels() {  # channels <dir> <line>...: [MI2-Channels] holds these lines only (none: the section removed)
  local d=$1; shift
  awk '/^\[/ {skip = ($0 == "[MI2-Channels]")} !skip' "$d/input.ini" > "$d/ini" && mv "$d/ini" "$d/input.ini"
  [ $# -gt 0 ] && { echo; echo '[MI2-Channels]'; printf '%s\n' "$@"; } >> "$d/input.ini"
}
# variant <name> <leg>: the deck set for the leg (births: as it is)
setleg() {
  local d=$1
  case $2 in
    gen)
      channels "$d"
      key "$d" HYDRA-Parameters N-coupling '4 2'; key "$d" HYDRA-Parameters MOSE-iter '0 3'
      key "$d" HYDRA-Parameters IGLOO-coupling 'sources none'; key "$d" HYDRA-Parameters ICE-iter '0 0' ;;
    steady)
      channels "$d" 'x1 = IGLOO:AL2O3(L) ICE:AL2O3(L) constant rate=1e-3 birth-d=3e-6' \
        'x2 = ICE:AL2O3(L) IGLOO:AL2O3(L) relaxation k=10' 'x3 = gas:H2O ICE:AL2O3(L) constant rate=1e-4 birth-d=3e-6'
      key "$d" HYDRA-Parameters N-coupling '7 3 6'; key "$d" HYDRA-Parameters MOSE-iter '0 20 0'
      key "$d" HYDRA-Parameters IGLOO-coupling 'sources none sources'; key "$d" HYDRA-Parameters ICE-iter '0 5 0'
      key "$d" HYDRA-Parameters time-accurate false; key "$d" MOSE-Numerics time-accurate false
      # every sweep's files, each with its tag (sol-overwrite false)
      key "$d" ICE-Numerics time-accurate false; key "$d" HYDRA-IO sol-dcoupling 1; key "$d" MOSE-IO sol-overwrite false ;;
  esac
}
# leg <name> <leg> <ranks> [ulps] [N-coupling]: a run of the deck
leg() {
  local d; d=$(variant "$1" "$here")
  setleg "$d" "$2" "${5:-}"
  [ -n "${4:-}" ] && { python3 "$M2/make_blocks.py" bump "$d/input.ini" "$4" MOSE-Numerics:cfl > /dev/null ||
                       ko "$1: [MOSE-Numerics] cfl could not be raised"; }
  MI2_LAUNCH="$MPIEXEC -n $3" OMP_NUM_THREADS=1 runin "$d"
  expect "run    $1: the run ends, no rank refused" eval "ended '$d/run.log' && ! grep -q 'ABORT\|\[ERROR' \
'$d/run.log' $(ls "$d"/MI2-rank*.log 2> /dev/null | tr '\n' ' ')"
  [ "$3" -gt 1 ] && expect "rank   $1: MOSE's partition over $3 ranks" \
    grep -q "MPI partition: 4 blocks over $3 ranks" "$d/run.log"
}
moved() {  # moved <log> <channel>: its moved line > 0 at some step
  awk -v c="$2" '$1 == "[MI2-report]" && $2 == "channel" && $3 == c && $4 == "moved" && $6 + 0 > 0 {n++}
                 END {exit !n}' "$1"
}
twins() {  # twins <label> <leg> [N-coupling]: the floor F of the one-rank run, three twins at MOSE's cfl; sets F, floors
  local k f tf
  F=0
  for k in 1 16 256; do
    leg $1-r1p$k $2 1 $k "${3:-}"
    F=$(python3 "$M2/rank_compare.py" "$run/$1-r1" "$run/$1-r1p$k" 0 --measure --skip "$PFILES|\\.bin\$" |
        awk '/^worst/ {print $2}')
    awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}' && break
  done
  for f in $((2 * k)) $((3 * k)); do
    leg $1-r1p$f $2 1 $f "${3:-}"
    tf=$(python3 "$M2/rank_compare.py" "$run/$1-r1" "$run/$1-r1p$f" 0 --measure --skip "$PFILES|\\.bin\$" |
         awk '/^worst/ {print $2}')
    F=$(awk -v a="$F" -v b="$tf" 'BEGIN {print (b + 0 > a + 0 ? b : a)}')
  done
  floors="$run/$1-r1p$k,$run/$1-r1p$((2 * k)),$run/$1-r1p$((3 * k))"
  expect "floor  $1: [MOSE-Numerics] cfl + $k, $((2 * k)), $((3 * k)) ulps reach a resolved output (F = $F)" \
    awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}'
}
want() {  # want <run> <file>: the files of OUTPUT/ but IGLOO's particle files, the report, the balances if printed
  { (cd "$1/OUTPUT" && ls) | grep -Ev "$PFILES|\\.bin\$"; echo '[MI2-report]'
    grep -q '^ Balances of the run' "$1/run.log" && echo '[balances]'; } > "$2"
}
on() { case "$LEGS" in *",$1,"*) return 0;; esac; return 1; }
# a floor run moves a resolved column of IGLOO's grid files and of the report by at most RES of its scale
# (rank_compare.py --resolved): on the gas MOSE moved, a twin flips accepts and rejects of IGLOO's adaptive steps,
# which moved them by up to 5.2e-6 of their scale in the steady leg (the default 1e-8 is MOSE's and ICE's)
RES=1e-5
# the 7th sweep's particle files: the channels' books, a fixed-point iteration over the sweeps (a sweep's books set the
# rates of the next), contract on the frozen gas (x1's moved mass on one rank: its change from the books of sweep 3 to
# those of sweep 4 is 9.3e-5 of its change from sweep 2 to 3), and a rank's streams handed over at time 0 run one
# iteration behind: at the 7th sweep the runs part by far less than TOL7
TOL7=1e-10
# half decades from 1e-12: the values pfloor tries
LADDER="1e-12 3.162e-12 1e-11 3.162e-11 1e-10 3.162e-10 1e-9 3.162e-9 1e-8 3.162e-8 1e-7 3.162e-7 1e-6 3.162e-6 1e-5
3.162e-5 1e-4"
pfiles() { echo "-(trajectories|outloc|scatter|snapshot)-[A-Za-z0-9()]+$([ "$1" = - ] || echo "$1")\\.dat\$"; }
# pfloor <one> <twin,twin,...> <tag>: the smallest value of LADDER under which IGLOO's rule (--tol) holds every twin's
# particle files of the sweep of that tag against the one-rank run's ('' when none)
pfloor() {
  local one=$1 tw=$2 n=$3 i=1 x
  set -- $LADDER
  for x in ${tw//,/ }; do
    while [ $i -le $# ]; do
      python3 "$IGLOO_RC" "$one/OUTPUT" "$x/OUTPUT" --files "$(pfiles "$n")" --tol "${!i}" > /dev/null && break
      i=$((i + 1))
    done
  done
  [ $i -le $# ] && echo "${!i}"
}
if on births; then
  for r in 1 2 4; do
    leg births-r$r births $r; d=$run/births-r$r
    for c in cond cond2; do expect "moved  births r$r: channel $c moved mass" moved "$d/run.log" $c; done
    [ $r -gt 1 ] && expect "births births r$r: births in two passes or more on one line ($(grep -c \
      'births drained per pass' "$d/run.log") lines)" eval "grep -h '^ \[IGLOO\] block mode: births drained per pass \
(AL2O3(L)):' '$d/run.log' | awk -F: '{n = 0; m = split(\$NF, w, \" \"); for (i = 1; i <= m; i++) if (w[i] > 0) n++;
      if (n >= 2) f = 1} END {exit !f}'"
  done
fi
if on gen; then
  leg gen-r1 gen 1; twins gen gen
  for r in 2 4; do
    leg gen-r$r gen $r; want "$run/gen-r1" "$run/gen-r$r.expect"
    printf '%s\n' "$run/gen-r1" "$run/gen-r$r" 10 --floor "$floors" --skip "$PFILES|\\.bin\$" --expect \
      "$run/gen-r$r.expect" --roundoff "$here/roundoff.txt" --leg gen --steps-from 3 > "$run/gen-r$r.near"
    expect "near   gen r$r ~ r1: OUTPUT/ and the report from step 3 under the floor of r1 and its three twins" \
      python3 "$M2/rank_compare.py" "$run/gen-r1" "$run/gen-r$r" 10 --floor "$floors" --skip "$PFILES|\\.bin\$" \
        --expect "$run/gen-r$r.expect" --roundoff "$here/roundoff.txt" --leg gen --steps-from 3
  done
  expect "gen    gen r1: IGLOO's generated alumina reaches ICE in steps 5 and 6 (the igloo-gen lines)" eval \
    "awk '\$1 == \"[MI2-report]\" && \$2 == \"cycle\" {s++} \$1 == \"[MI2-report]\" && \$2 ~ /^igloo-gen-/ &&
      s + 1 >= 5 && \$3 + 0 > 0 {n++} END {exit n < 2}' '$run/gen-r1/run.log'"
fi
if on steady; then
  leg steady-r1 steady 1; twins steady steady
  for c in x1 x2 x3; do expect "moved  steady r1: channel $c moved mass" moved "$run/steady-r1/run.log" $c; done
  # the tags of the 7th sweep (the first cycle's last, on the frozen gas and ICE) and of the last; the grid files of
  # the sweeps whose channels' books still move (1 to 6, 11 to 14) left out of near
  n7=$(python3 "$M2/sweeps.py" tags "$run/steady-r1" | awk '$1 == 7 {print $2}')
  [ -z "$(python3 "$M2/sweeps.py" tags "$run/steady-r1" | awk '{print $2}' | sort | uniq -d)" ] ||
    ko "tags   steady: two sweeps write the same files (each sweep's claim would read the last one's)"
  n=$(python3 "$M2/sweeps.py" tags "$run/steady-r1" | tail -1 | awk '{print $2}')
  skip="$PFILES|\\.bin\$"
  for x in $(python3 "$M2/sweeps.py" tags "$run/steady-r1" | awk '($1 <= 6 || ($1 >= 11 && $1 <= 14)) && $2 != "-" {print $2}')
  do skip="$skip|^part[A-Za-z0-9]*-[a-z0-9]+$x\\.tec\$"; done
  for r in 2 4; do
    leg steady-r$r steady $r; want "$run/steady-r1" "$run/steady-r$r.expect"
    grep -Ev "$skip" "$run/steady-r$r.expect" > "$run/steady-r$r.x" && mv "$run/steady-r$r.x" "$run/steady-r$r.expect"
    printf '%s\n' "$run/steady-r1" "$run/steady-r$r" 10 --floor "$floors" --skip "$skip" --expect \
      "$run/steady-r$r.expect" --roundoff "$here/roundoff.txt" --leg steady --steps-from 15 --resolved "$RES" \
      > "$run/steady-r$r.near"
    for c in x1 x2 x3; do expect "moved  steady r$r: channel $c moved mass" moved "$run/steady-r$r/run.log" $c; done
    expect "near   steady r$r ~ r1: OUTPUT/ and the report from step 15 under the floor of r1 and its three twins" \
      python3 "$M2/rank_compare.py" "$run/steady-r1" "$run/steady-r$r" 10 --floor "$floors" --skip "$skip" \
        --expect "$run/steady-r$r.expect" --roundoff "$here/roundoff.txt" --leg steady --steps-from 15 --resolved "$RES"
    expect "same   steady r$r: IGLOO's particle files of the 7th sweep (${n7:-none}) within $TOL7 of each column's scale" \
      eval "[ -n '$n7' ] && python3 '$IGLOO_RC' '$run/steady-r1/OUTPUT' '$run/steady-r$r/OUTPUT' --files \
      '$(pfiles "${n7:--}")' --tol $TOL7"
    echo "      measured, not gated: steady r$r's particle files of the 7th sweep bit for bit: $(python3 "$IGLOO_RC" \
"$run/steady-r1/OUTPUT" "$run/steady-r$r/OUTPUT" --files "$(pfiles "${n7:--}")" > /dev/null && echo yes || echo no); \
of the last ($n): within $(pfloor "$run/steady-r1" "$run/steady-r$r" "${n:--}" | sed 's/^$/none of the half decades \
to 1e-4/') (a column of round-off, the z velocity, defeats a scale per column)"
  done
fi
finish
