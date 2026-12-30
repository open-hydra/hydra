#!/bin/bash
# check.sh <run-dir> <exe> [legs]
# MOSE and a steady IGLOO on 1, 2 and 4 MPI ranks (an MPI build of hydra-MI2). The deck of this folder is mpi-igloo's
# four blocks of 5 cells along x (connections 101 between them, the outer pair periodic 201, symmetry planes y and z),
# the gas at rest at 400 K and 450 K in turn, its density divided by 1 + 0.05 sin(0.9 j + b) in row j of block b at the
# same pressure (make_blocks.py rowgas: the temperature, hence the viscosity, varied by row and block). The parcels are
# 400 injection streams of a steady IGLOO, one per cell, made from igloo-exchange's population (make_blocks.py
# population, then streams; README): the rows alternately at +40 and -40 m/s along x times 1 + 0.3 sin(1.3 j + b), each
# moved by 0.137 of the cell off the cells' centre lines, the mass flow of each stream times 1 + 0.3 sin(0.7 j + b);
# each sweep integrates every stream until time-end. MOSE's partition: on 2 ranks the map INPUT/gas-ranks-2.map
# (blocks 1 and 2 on rank 0, 3 and 4 on rank 1: two faces between ranks, one inside each rank), on 4 ranks block b on
# rank b - 1. A steady IGLOO on several ranks stops a parcel where it enters a block of another rank and hands it over
# at the end of the sweep: on a frozen gas a sweep equals one rank's from the (K + 1)-th on, K the most hand-overs of
# one parcel (a stream starts on rank 0: one more for a stream in another rank's block). Closed form (README,
# test/MI2/steady_k.py): K = 2 on 2 ranks, 3 on 4 ranks.
# Legs (the third argument: a comma-separated list, default all):
#   o1, o2 : the frozen gas (MOSE-iter = 0), gas order 1 and 2, IGLOO's sources, 6 sweeps;
#   eu2    : hold's schedule (below) with IGLOO's Eulerian coupling: in the cycle of MOSE alone MOSE takes IGLOO's last
#            Eulerian field, on ranks, and near compares the gas it leaves;
#   sw     : two IGLOO cycles of 5 sweeps on the frozen gas: hydra switches IGLOO's Eulerian field on at the start of
#            the last cycle that runs IGLOO (its moments join the error control of IGLOO's steps: that cycle lags C
#            sweeps, the faces crossed, as after a move of the gas); sw1: hold's schedule
#            with a last cycle of one sweep, on 4 ranks (measured, not gated: the rule of docs/user/mi2.md asks K + 1
#            sweeps there);
#   hold   : 5 sweeps on the frozen gas, MOSE alone for 2 coupling steps of 20 iterations (IGLOO's last sources in
#            force), 5 sweeps on the gas MOSE left (gas order 2: IGLOO's ghost values across ranks computed again
#            from the gas that moved);
#   cs2, ce2: the channel (channel/input.ini on mpi-injection's blocks, test/MI2/cases/igloo-injection's injection.py
#            deck: a 403 gas inlet on face 1 of block 1, its mass flux times 1 + 0.3 sin(0.7 j + 1) in row j, an outlet
#            on face 2 of block 4; IGLOO's parcels enter at a 401 inlet there at half the gas speed and 0.75 of its
#            temperature): MOSE alone for 20 coupling steps of 100 iterations, then 6 sweeps on the gas it left,
#            frozen, gas order 2, IGLOO's sources (cs2) or its Eulerian coupling (ce2). Each parcel crosses every face
#            between blocks: K = 1 on 2 ranks, 3 on 4. (Coupled, this channel does not settle: between steps 59 and
#            60 of 100 MOSE iterations each, the gas's density moved by 9.0e-3 of its scale, IGLOO's x force by 0.25.)
#   relax  : MOSE's under-relaxation of IGLOO's sources ([HYDRA-Parameters] relaxation = true) and its store
#            (OUTPUT/gas-igloo-relaxation.bin, written by rank 0 with the field): part1, 5 sweeps on the frozen gas
#            then 20 MOSE iterations, on 1 and 4 ranks; restarted (MOSE's newrun = false) for 4 sweeps on the gas it
#            left, then 20 MOSE iterations on IGLOO's last sources blended with the store, the 4-rank part1 on 2 ranks
#            and the 1-rank part1 on 1 rank; apart: that restart on 2 ranks within 120 s, rank 0 in one copy of the
#            4-rank part1, rank 1 in another without the store: the ranks read the store at set-up, and the run then
#            stops at IGLOO's first merge of its rank files (rank 1 writes its own in its folder, where rank 0 does not
#            look).
# Claims, per leg:
#  run    : each run ends (GAME OVER, no [ERROR]); rank: the runs on several ranks say so (MOSE's partition line);
#  depth  : on each rank count the closed form's K and C equal those of the one-rank run's trajectories (steady_k.py;
#           C the most faces between ranks one path crosses: the hand-overs but the one at time 0 of a stream that
#           starts in another rank's block, whose parcel goes on from its injection state whatever the gas), the run on
#           ranks gives K (the most of one parcel on its hand-over line; a line without it fails) and the largest
#           segment of its last trajectories is C (sweeps.py depth); C >= 1, and each cycle holds its lag + 1 sweeps
#           (sw1's last one apart): the lag K for the first cycle, C for one after MOSE moved the gas;
#  witness: the last hand-over line's sweeps count c > 0 and c = h;
#  lag    : on ranks the K-th sweep of the first IGLOO cycle differs from one rank's (IGLOO's particle files, bit for
#           bit), the C-th sweep of the cycle that switches the Eulerian field on (sw's second) too, and the C-th sweep
#           of a cycle after MOSE moved the gas (hold's and eu2's last) differs beyond 10 FP; the first K sweeps of any other
#           cycle (none here) are printed, equal or not, and not judged;
#  floorp : after MOSE iterated (hold, eu2), FP > 0: the largest move of the three twins' particle files of those sweeps
#           against the one-rank run's, |a - b| over the column's scale (the scale of IGLOO's --tol; sweeps.py pmove),
#           at most 1e-4;
#  same   : from the sweep after the lag on, IGLOO's particle files equal one rank's by IGLOO's rule
#           (tests/tools/rank_compare.py: rows keyed by parcel ID; segments joined): bit for bit while MOSE has not
#           iterated, within 10 FP of each column's scale after (the last cycle of hold and eu2);
#  floor  : F > 0 from the one-rank run and its three twins at the knob raised by k, 2k, 3k ulps (frozen legs: IGLOO's
#           relative-tol, the step that binds there; hold, eu2: MOSE's cfl), k the first of 1, 16, 256 that moves a
#           resolved output (test/MI2/rank_compare.py --measure);
#  near   : on several ranks every file of OUTPUT/ but IGLOO's particle files and the grid files of the sweeps of a
#           cycle's lag, and the report lines of the steps after the last of those sweeps, against one rank's under
#           that floor (rank_compare.py 10 --floor over the three twins, the round-off columns of roundoff.txt,
#           --steps-from, --resolved RES); MOSE's residual history left out where MOSE never iterates (its row 0 is
#           then written from memory MOSE never set);
#  faces  : the Eulerian field (OUTPUT/part-euler1.tec) holds parcels in the cells on both sides of each face between
#           blocks (sweeps.py faces), so that near compares it there;
#  channel: cs2, ce2: floor, lag, same and near as above on the channel (the K-th sweep of the IGLOO cycle differs
#           beyond 10 FP, the sweeps after it equal one rank's within 10 FP); FP is measured and printed, and where
#           the twins give none (a column their 2000 MOSE iterations leave apart beyond 1e-4 of its scale) same asks
#           the particle files bit for bit;
#  store  : relax: the store of part1 on 4 ranks against the one of part1 on 1 rank, every block holding values, within
#           10 F of each variable's largest magnitude (F of three twins of part1 and its restart at MOSE's cfl); the
#           restart on 2 ranks reads the store of 4 ranks (its message) and its OUTPUT/ and its report from the
#           restart's step 4 on under that floor against the 1-rank restart of the 1-rank store; apart: the run stops by
#           itself within its 120 s; rank 0 warns that it goes without the store, with rank 1's reason and number, in
#           run.log, and no rank says that it goes on from the store; rank 1 warns the same: the warning twice over
#           run.log and the MI2-rank*.log of both folders. Rank 1's lines are in its MI2-rank1.log where unit * is the
#           reopened unit 6 (gfortran, ifx -assume noold_unit_star) and in the launcher's output, run.log, from ifx
#           without that option: the claims hold for either build.
# IGLOO_TOOLS names IGLOO's tests/tools (default src/lib/IGLOO/tests/tools of this tree: give the tools of the IGLOO the
# executable was built with); MI2_MPIEXEC names the launcher (default mpiexec).
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
case $run in *,*) ko "the run directory $run holds a comma: the floor runs are named comma-separated"; finish;; esac
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd); H=$(cd "$M2/../.." && pwd)
MPIEXEC=${MI2_MPIEXEC:-mpiexec}
LEGS=,${3:-o1,o2,eu2,sw,hold,cs2,ce2,relax},
PFILES='(trajectories|outloc|scatter|snapshot|planes|injection)-[^/]*\.dat$'
IGLOO_RC=${IGLOO_TOOLS:-$H/src/lib/IGLOO/tests/tools}/rank_compare.py
POPOPT='--alternate --dy 0.137 --dx 0.137 --n 0.3,0.7,4 --speed 0.3,1.3,4'   # make_blocks.py population (README)
MDOT=1e-6                                                                   # kg/s of a stream of mean weight
OWN=([2]=0,0,1,1 [4]=0,1,2,3)                                               # the blocks' ranks (MOSE's partition)
HANDED=' [IGLOO] block mode: parcels handed over'
command -v "$MPIEXEC" > /dev/null || { ko "no $MPIEXEC on PATH: load the MPI environment"; finish; }
[ -f "$IGLOO_RC" ] || { ko "no $IGLOO_RC: IGLOO 2.4 or later (IGLOO_TOOLS)"; finish; }
key() {  # key <dir> <section> <key> <value>: the one line of the key in the section, added at its end when absent
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  awk -v s="[$2]" -v k="$3" '/^\[/ {in_s = ($0 == s)} in_s && $1 == k {n++} END {exit n != 1}' "$1/input.ini" ||
    ko "$(basename "$1"): [$2] $3 could not be set"
}
# leg <name> <ranks> <order> <N-coupling> <MOSE-iter> <IGLOO-coupling> [<section:key> <ulps>]: a run of the deck
leg() {
  local d; d=$(variant "$1" "$here")
  python3 "$M2/make_blocks.py" population "$cases/igloo-exchange/INPUT/part-population.txt" 40.0 \
    "$d/population.txt" $POPOPT > /dev/null && python3 "$M2/make_blocks.py" streams "$d/population.txt" \
    "$d/input.ini" $MDOT > /dev/null || ko "$1: the streams could not be set"
  key "$d" HYDRA-Parameters N-coupling "$4"; key "$d" HYDRA-Parameters MOSE-iter "$5"
  key "$d" HYDRA-Parameters IGLOO-coupling "$6"; key "$d" IGLOO-Numerics gas-order "$3"
  [ "$2" = 2 ] && key "$d" MOSE-IO decomposition-map ranks-2.map
  if [ -n "${RELAX:-}" ]; then  # relax: the under-relaxation on, MOSE's field (and the store) written at the end only
    key "$d" HYDRA-Parameters relaxation true; key "$d" MOSE-IO sol-overwrite true
    awk '!/^sol-dcoupling *=/' "$d/input.ini" > "$d/ini" && mv "$d/ini" "$d/input.ini"
  fi
  [ -n "${7:-}" ] && { python3 "$M2/make_blocks.py" bump "$d/input.ini" "$8" "$7" > /dev/null ||
                       ko "$1: [${7%%:*}] ${7#*:} could not be raised"; }
  MI2_LAUNCH="$MPIEXEC -n $2" OMP_NUM_THREADS=1 runin "$d"
  expect "run    $1: the run ends" ended "$d/run.log"
}
tags() { python3 "$M2/sweeps.py" tags "$1"; }
# a floor run moves a resolved column of IGLOO's grid files by at most RES of its scale (rank_compare.py --resolved):
# a twin flips accepts and rejects of IGLOO's adaptive steps, which moved its sources and its Eulerian field by up to
# 2.7e-8 of their scale on this deck (the default 1e-8 is MOSE's and ICE's)
RES=1e-6
# pfloor <one> <twin,twin,...> <first step>: FP, the largest move of a twin's particle files against the one-rank run's
# over the sweeps written from that coupling step on (test/MI2/sweeps.py pmove: |a - b| over the column's scale, the
# scale of IGLOO's --tol); '' when the keys differ or the move exceeds 1e-4 (the paths apart: no bound then)
pfloor() {
  local one=$1 tw=$2 s0=$3 s n x m M=0
  for x in ${tw//,/ }; do
    while read -r s n; do
      [ "$s" -ge "$s0" ] || continue
      m=$(python3 "$M2/sweeps.py" pmove "$one/OUTPUT" "$x/OUTPUT" "$(pfiles "$n")" "$(dirname "$IGLOO_RC")" |
          awk '/^PMOVE/ {print $2}')
      M=$(awk -v a="$M" -v b="${m:-inf}" 'BEGIN {print (a == "inf" ? a : (b == "inf" || b + 0 > a + 0 ? b : a))}')
    done <<< "$(tags "$one")"
  done
  awk -v m="$M" 'BEGIN {exit !(m != "inf" && m + 0 <= 1e-4)}' && echo "$M"
}
pfiles() { echo "-(trajectories|outloc|scatter)-[A-Za-z0-9]+$([ "$1" = - ] || echo "$1")\\.dat\$"; }
# legs <label> <order> <knob> <N-coupling> <MOSE-iter> <IGLOO-coupling> [ranks...]: one rank, its floor (three
# twins), then each rank count (default 2 and 4)
legs() {
  local L=$1 o=$2 knob=$3 N=$4 MI=$5 IC=$6 k f F=0 tf r c n K C Kr a s t mf floors tol skip want nl bs x y mv
  shift 6
  [ -n "$*" ] || set -- 2 4
  # the first coupling step on which MOSE iterates (1000000000: none; MOSE's residual history then holds only its row 0,
  # written from memory MOSE never set: two runs of one binary differ there, so the file is not compared)
  mf=$(echo "$N|$MI" | awk -F'|' '{n = split($1, c, " "); split($2, m, " "); s = 1; f = 1e9
       for (i = 1; i <= n; i++) {if (m[i] > 0 && f == 1e9) f = s; s += c[i]}; print f}')
  bs="$PFILES|\\.bin\$"; [ "$mf" -ge 1000000000 ] && bs="$bs|^gas-residual-history\\.dat\$"
  leg $L-r1 1 $o "$N" "$MI" "$IC"
  for k in 1 16 256; do
    leg $L-r1p$k 1 $o "$N" "$MI" "$IC" $knob $k
    tf=$(python3 "$M2/rank_compare.py" "$run/$L-r1" "$run/$L-r1p$k" 0 --measure --skip "$bs" |
         awk '/^worst/ {print $2}'); F=$tf
    awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}' && break
  done
  for f in $((2 * k)) $((3 * k)); do
    leg $L-r1p$f 1 $o "$N" "$MI" "$IC" $knob $f
    tf=$(python3 "$M2/rank_compare.py" "$run/$L-r1" "$run/$L-r1p$f" 0 --measure --skip "$bs" |
         awk '/^worst/ {print $2}')
    F=$(awk -v a="$F" -v b="$tf" 'BEGIN {print (b + 0 > a + 0 ? b : a)}')
  done
  floors="$run/$L-r1p$k,$run/$L-r1p$((2 * k)),$run/$L-r1p$((3 * k))"
  expect "floor  $L: [${knob%%:*}] ${knob#*:} + $k, $((2 * k)), $((3 * k)) ulps reach a resolved output (F = $F)" \
    awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}'
  tol=
  if [ "$mf" -lt 1000000000 ]; then
    tol=$(pfloor "$run/$L-r1" "$floors" "$mf")
    expect "floorp $L: IGLOO's particle files of the sweeps from coupling step $mf on, the three twins against the \
one-rank run: the largest move ${tol:-above 1e-4} (FP)" eval "[ -n '$tol' ]"
    tol=$(awk -v f="${tol:-0}" 'BEGIN {printf "%.3e", 10 * f}')  # no FP: 0, the particle files bit for bit
  fi
  for r in "$@"; do
    leg $L-r$r $r $o "$N" "$MI" "$IC"
    expect "rank   $L r$r: MOSE's partition over $r ranks" grep -q "MPI partition: 4 blocks over $r ranks" \
      "$run/$L-r$r/run.log"
    Kr=$(python3 "$M2/steady_k.py" "$run/$L-r1" "${OWN[$r]}"); K=$(echo "$Kr" | sed 's/.* closed=\([0-9]*\).*/\1/')
    C=$(echo "$Kr" | sed 's/.* crossed=\([0-9]*\) .*/\1/')
    echo "      $L r$r: $Kr; $(python3 "$M2/sweeps.py" depth "$run/$L-r$r")"
    expect "depth  $L r$r: K = $K and C = $C, the closed form's and the one-rank trajectories'; the run's line gives \
K, the largest segment of its last trajectories is C" eval "echo '$Kr' | grep -q 'closed=$K rows=$K ' &&
       echo '$Kr' | grep -q 'crossed=$C crossed-rows=$C\$' && python3 '$M2/sweeps.py' depth '$run/$L-r$r' |
       awk -v k=$K -v c=$C '{split(\$2, l, \"=\"); split(\$3, s, \"=\"); exit l[2] != k || s[2] != c || c < 1}'"
    c=$(awk -v h="$HANDED" 'index($0, h) == 1 {n = substr($0, length(h) + 1); gsub(/[(),]/, " ", n);
         split(n, w, " "); v = (w[7] > 0 && w[7] == w[1]) ? w[7] : -1} END {print (v == "" ? -1 : v)}' \
         "$run/$L-r$r/run.log")
    expect "witness $L r$r: the hand-over line's sweeps count, all of its hand-overs ($c)" eval "[ '$c' -gt 0 ]"
    # the IGLOO cycles as <first sweep's ordinal>:<sweeps>
    # the IGLOO cycles as <first sweep's ordinal>:<sweeps>:<kind>, kind 1 the first, 2 one after MOSE moved the gas
    # or where hydra switches IGLOO's Eulerian field on (the last IGLOO cycle after one with sources only), 0 another
    a=$(echo "$N|$IC|$MI" | awk -F'|' '{n = split($1, c, " "); split($2, g, " "); split($3, m, " "); s = 1; k = 1
         for (i = 1; i <= n; i++) if (g[i] != "none") last = i
         for (i = 1; i <= n; i++) {if (g[i] != "none") {if (k == 0 && i == last && pg == "sources") k = 2
           printf "%d:%d:%d ", s, c[i], k; k = 0; pg = g[i]}
           if (m[i] > 0 && k != 1) k = 2; s += c[i]}}')
    skip=$bs; nl=1
    for s in $a; do
      x=${s#*:}; x=${x%%:*}; y=$K; [ "${s##*:}" = 2 ] && y=$C
      [ "$x" -ge $((y + 1)) ] || ko "depth  $L r$r: a cycle of $x sweeps, fewer than its lag + 1"
      [ $(( ${s%%:*} + y )) -gt $nl ] && nl=$(( ${s%%:*} + y ))
    done
    t=$(tags "$run/$L-r1")
    [ "$t" = "$(tags "$run/$L-r$r")" ] && [ -n "$t" ] || ko "tags   $L r$r: the sweeps' tags differ from one rank's"
    [ -z "$(echo "$t" | awk '{print $2}' | sort | uniq -d)" ] ||
      ko "tags   $L r$r: two sweeps write the same files (each sweep's claim would read the last one's)"
    while read -r s n; do
      c=; mv=; for x in $a; do y=${x#*:}; y=${y%%:*}
        [ "$s" -ge "${x%%:*}" ] && [ "$s" -lt $(( ${x%%:*} + y )) ] && { c=${x%%:*}; mv=${x##*:}; }; done
      [ -n "$c" ] || { ko "tags   $L r$r: sweep $s outside every IGLOO cycle"; continue; }
      y=$K; [ "$mv" = 2 ] && y=$C
      if [ "$s" -lt $((c + y)) ]; then
        [ "$n" != - ] && skip="$skip|part-[a-z0-9]+$n\\.tec\$"
        if [ "$mv" = 1 ]; then
          [ "$s" = $((c + K - 1)) ] && expect "lag    $L r$r sweep $s: IGLOO's particle files differ from one rank's \
(the K-th sweep of its cycle)" eval "! python3 '$IGLOO_RC' '$run/$L-r1/OUTPUT' '$run/$L-r$r/OUTPUT' --files \
'$(pfiles "$n")' > /dev/null"
        elif [ "$mv" = 2 ] && [ "$s" -lt "$mf" ]; then
          [ "$s" = $((c + C - 1)) ] && expect "lag    $L r$r sweep $s: IGLOO's particle files differ from one rank's \
(the C-th sweep of the cycle that switches the Eulerian field on)" eval "! python3 '$IGLOO_RC' '$run/$L-r1/OUTPUT' \
'$run/$L-r$r/OUTPUT' --files '$(pfiles "$n")' > /dev/null"
        elif [ "$mv" = 2 ]; then
          [ "$s" = $((c + C - 1)) ] && expect "lag    $L r$r sweep $s: IGLOO's particle files differ from one rank's \
beyond $tol of each column's scale (the C-th sweep of a cycle after MOSE moved the gas)" eval "! python3 '$IGLOO_RC' \
'$run/$L-r1/OUTPUT' '$run/$L-r$r/OUTPUT' --files '$(pfiles "$n")' --tol '$tol' > /dev/null"
        elif python3 "$IGLOO_RC" "$run/$L-r1/OUTPUT" "$run/$L-r$r/OUTPUT" --files "$(pfiles "$n")" > /dev/null; then
          echo "      $L r$r sweep $s: IGLOO's particle files equal one rank's (a cycle like the one before)"
        else
          echo "      $L r$r sweep $s: IGLOO's particle files differ from one rank's (a cycle like the one before)"
        fi
      elif [ "$s" -lt "$mf" ]; then
        expect "same   $L r$r sweep $s ($n): IGLOO's particle files bit for bit" \
          python3 "$IGLOO_RC" "$run/$L-r1/OUTPUT" "$run/$L-r$r/OUTPUT" --files "$(pfiles "$n")"
      else
        expect "same   $L r$r sweep $s ($n): IGLOO's particle files within $tol of each column's scale" \
          python3 "$IGLOO_RC" "$run/$L-r1/OUTPUT" "$run/$L-r$r/OUTPUT" --files "$(pfiles "$n")" --tol "$tol"
      fi
    done <<< "$t"
    want=$run/$L-r$r.expect
    { (cd "$run/$L-r1/OUTPUT" && ls) | grep -Ev "$skip"; echo '[MI2-report]'; } > "$want"
    # the comparison's arguments, one a line, for a replay on edited outputs
    printf '%s\n' "$run/$L-r1" "$run/$L-r$r" 10 --floor "$floors" --skip "$skip" --expect "$want" --roundoff \
      "$here/roundoff.txt" --leg "$L" --steps-from $((nl + 1)) --resolved "$RES" > "$run/$L-r$r.near"
    expect "near   $L r$r ~ r1: OUTPUT/ ($(grep -vc '^\[' "$want") files) and the report from step $((nl + 1)) under \
the floor of r1 and its three twins" python3 "$M2/rank_compare.py" "$run/$L-r1" "$run/$L-r$r" 10 --floor "$floors" \
      --skip "$skip" --expect "$want" --roundoff "$here/roundoff.txt" --leg "$L" --steps-from $((nl + 1)) \
      --resolved "$RES"
    if [ -f "$run/$L-r1/OUTPUT/part-euler1.tec" ]; then
      f=$(python3 "$M2/sweeps.py" faces "$run/$L-r1/OUTPUT/part-euler1.tec")
      expect "faces  $L r$r: the Eulerian field holds parcels on both sides of every face between blocks ($f)" \
        eval "echo '$f' | awk '{for (i = 2; i <= NF; i++) {split(\$i, w, \"[:,]\"); if (w[2] < 1 || w[3] < 1) bad = 1}}
              END {exit bad}'"
    fi
  done
}
# short <label> <ranks>: sw's deck with a last cycle of one sweep, its last files against one rank's, measured
short() {
  leg $1-r1 1 2 '5 2 1' '0 20 0' 'sources none sources'; leg $1-r$2 $2 2 '5 2 1' '0 20 0' 'sources none sources'
  echo "      measured, not gated: $1 r$2's last sweep against one rank's, the largest |a - b| over each column's scale \
over every column: $(python3 "$M2/rank_compare.py" "$run/$1-r1" "$run/$1-r$2" 0 --measure --only \
    'part-(source|euler1)\.tec$' | awk '/^MEAS/ {sub(/^MEAS +/, ""); printf "%s; ", $0}')IGLOO's particle files: \
$(python3 "$M2/sweeps.py" pmove "$run/$1-r1/OUTPUT" "$run/$1-r$2/OUTPUT" "$(pfiles -)" "$(dirname "$IGLOO_RC")")"
}
# cleg <name> <ranks> <IGLOO-coupling> <N-coupling> <MOSE-iter> [ulps]: a run of the channel
cleg() {
  local d; d=$(variant "$1" "$cases/mpi-injection")
  cp "$here/channel/input.ini" "$d/input.ini"; rm -f "$d/INPUT/part-population.txt"
  python3 -B "$cases/shared-step/shared.py" perfect-gas "$d" 1044 400 > /dev/null || ko "$1: the gas could not be set"
  python3 -B "$cases/igloo-injection/injection.py" deck "$d" 0.3,0.7 > "$d/deck.log" 2>&1 ||
    ko "$1: the channel could not be set: $(tail -1 "$d/deck.log")"
  key "$d" HYDRA-Parameters IGLOO-coupling "$3"; key "$d" HYDRA-Parameters N-coupling "$4"
  # every sweep's files, each with its tag (sol-overwrite false)
  key "$d" HYDRA-Parameters MOSE-iter "$5"; key "$d" HYDRA-IO sol-dcoupling 1; key "$d" MOSE-IO sol-overwrite false
  [ "$2" = 2 ] && { cp "$here/INPUT/gas-ranks-2.map" "$d/INPUT/"; key "$d" MOSE-IO decomposition-map ranks-2.map; }
  [ -n "${6:-}" ] && { python3 "$M2/make_blocks.py" bump "$d/input.ini" "$6" MOSE-Numerics:cfl > /dev/null ||
                       ko "$1: [MOSE-Numerics] cfl could not be raised"; }
  MI2_LAUNCH="$MPIEXEC -n $2" OMP_NUM_THREADS=1 runin "$d"
  expect "run    $1: the run ends" ended "$d/run.log"
}
# conv <label> <IGLOO-coupling>: the channel: MOSE alone for 20 coupling steps of 100 iterations (IGLOO-coupling none),
# then 6 sweeps of IGLOO on the gas MOSE left, frozen; on 1 rank, its three twins at MOSE's cfl, then 2 and 4 ranks
conv() {
  local L=$1 IC="none $2" N='20 6' MI='100 0' c=21 k f F=0 tf r K t s n skip want floors tol
  cleg $L-r1 1 "$IC" "$N" "$MI"
  for k in 1 16 256; do
    cleg $L-r1p$k 1 "$IC" "$N" "$MI" $k
    F=$(python3 "$M2/rank_compare.py" "$run/$L-r1" "$run/$L-r1p$k" 0 --measure --skip "$PFILES|\.bin\$" |
        awk '/^worst/ {print $2}')
    awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}' && break
  done
  for f in $((2 * k)) $((3 * k)); do
    cleg $L-r1p$f 1 "$IC" "$N" "$MI" $f
    tf=$(python3 "$M2/rank_compare.py" "$run/$L-r1" "$run/$L-r1p$f" 0 --measure --skip "$PFILES|\.bin\$" |
         awk '/^worst/ {print $2}')
    F=$(awk -v a="$F" -v b="$tf" 'BEGIN {print (b + 0 > a + 0 ? b : a)}')
  done
  floors="$run/$L-r1p$k,$run/$L-r1p$((2 * k)),$run/$L-r1p$((3 * k))"
  expect "floor  $L: [MOSE-Numerics] cfl + $k, $((2 * k)), $((3 * k)) ulps reach a resolved output (F = $F)" \
    awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}'
  # FP measured, not claimed: MOSE's 2000 iterations can leave the twins' paths apart by more than 1e-4 in some column;
  # with no FP, same asks the particle files bit for bit (tol 0)
  tol=$(pfloor "$run/$L-r1" "$floors" $c)
  echo "      measured: $L's particle files of the sweeps from coupling step $c on, the three twins against the one-rank \
run, the largest move ${tol:-above 1e-4: none} (FP)"
  tol=$(awk -v f="${tol:-0}" 'BEGIN {printf "%.3e", 10 * f}')  # no FP: 0, the particle files bit for bit
  t=$(tags "$run/$L-r1")
  for r in 2 4; do
    cleg $L-r$r $r "$IC" "$N" "$MI"
    expect "rank   $L r$r: MOSE's partition over $r ranks" grep -q "MPI partition: 4 blocks over $r ranks" \
      "$run/$L-r$r/run.log"
    K=$([ $r = 2 ] && echo 1 || echo 3)
    expect "depth  $L r$r: K = $K, every face between ranks crossed: the run's line and its largest segment \
($(python3 "$M2/sweeps.py" depth "$run/$L-r$r"))" eval "python3 '$M2/sweeps.py' depth '$run/$L-r$r' |
      awk -v k=$K '{split(\$2, l, \"=\"); split(\$3, s, \"=\"); exit l[2] != k || s[2] != k}'"
    [ "$t" = "$(tags "$run/$L-r$r")" ] && [ -n "$t" ] || ko "tags   $L r$r: the sweeps' tags differ from one rank's"
    [ -z "$(echo "$t" | awk '{print $2}' | sort | uniq -d)" ] ||
      ko "tags   $L r$r: two sweeps write the same files (each sweep's claim would read the last one's)"
    skip="$PFILES|\.bin\$"
    while read -r s n; do
      if [ "$s" -lt $((c + K)) ]; then
        [ "$n" != - ] && skip="$skip|part-[a-z0-9]+$n\.tec\$"
        [ "$s" = $((c + K - 1)) ] && expect "lag    $L r$r sweep $s: IGLOO's particle files differ from one rank's \
beyond $tol of each column's scale (the K-th sweep of its cycle)" eval "! python3 '$IGLOO_RC' '$run/$L-r1/OUTPUT' \
'$run/$L-r$r/OUTPUT' --files '$(pfiles "$n")' --tol '$tol' > /dev/null"
      else
        expect "same   $L r$r sweep $s ($n): IGLOO's particle files within $tol of each column's scale" \
          python3 "$IGLOO_RC" "$run/$L-r1/OUTPUT" "$run/$L-r$r/OUTPUT" --files "$(pfiles "$n")" --tol "$tol"
      fi
    done <<< "$t"
    want=$run/$L-r$r.expect
    { (cd "$run/$L-r1/OUTPUT" && ls) | grep -Ev "$skip"; echo '[MI2-report]'; } > "$want"
    printf '%s\n' "$run/$L-r1" "$run/$L-r$r" 10 --floor "$floors" --skip "$skip" --expect "$want" --roundoff \
      "$here/roundoff.txt" --leg "$L" --steps-from $((c + K + 1)) --resolved "$RES" > "$run/$L-r$r.near"
    # the report's line of a step holds the sources of the sweep before: from step c + K + 1 on
    expect "near   $L r$r ~ r1: OUTPUT/ ($(grep -vc '^\[' "$want") files) and the report from step $((c + K + 1)) \
under the floor of r1 and its three twins" python3 "$M2/rank_compare.py" "$run/$L-r1" "$run/$L-r$r" 10 --floor \
      "$floors" --skip "$skip" --expect "$want" --roundoff "$here/roundoff.txt" --leg "$L" --steps-from $((c + K + 1)) \
      --resolved "$RES"
    if [ -f "$run/$L-r1/OUTPUT/part-euler1.tec" ]; then
      f=$(python3 "$M2/sweeps.py" faces "$run/$L-r1/OUTPUT/part-euler1.tec")
      expect "faces  $L r$r: the Eulerian field holds parcels on both sides of every face between blocks ($f)" \
        eval "echo '$f' | awk '{for (i = 2; i <= NF - 1; i++) {split(\$i, w, \"[:,]\"); if (w[2] < 1 || w[3] < 1)
              bad = 1}} END {exit bad}'"
    fi
  done
}
# rleg <name> <ranks> [ulps]: relax's part1; again <name> <part1> <ranks>: its restart
rleg() {
  RELAX=1 leg "$1" "$2" 2 '5 1' '0 20' 'sources sources' ${3:+MOSE-Numerics:cfl "$3"}
}
again() {
  local d=$run/$1; rm -rf "$d"; cp -rp "$2" "$d"
  key "$d" HYDRA-Parameters N-coupling '4 1'; key "$d" HYDRA-Parameters MOSE-iter '0 20'
  key "$d" HYDRA-Parameters IGLOO-coupling 'sources none'; key "$d" MOSE-Parameters newrun false
  if [ "$3" = 2 ]; then key "$d" MOSE-IO decomposition-map ranks-2.map
  else awk '!/^decomposition-map *=/' "$d/input.ini" > "$d/ini" && mv "$d/ini" "$d/input.ini"; fi
  (cd "$d" && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited && OMP_NUM_THREADS=1 KMP_STACKSIZE=100M \
     timeout "${RUN_TIMEOUT:-3600}" $MPIEXEC -n "$3" "$exe" > run.log 2>&1)
  expect "run    $1: the run ends" ended "$d/run.log"
}
# apart <a> <b> <part1>: again's restart of <part1> on 2 ranks within 120 s, rank 0 in the copy <a>, rank 1 in the copy
# <b> without the store; arc: its exit status. The ranks read the store at set-up; the run then stops at IGLOO's first
# merge of its rank files, rank 1's being in <b>
apart() {
  local a=$run/$1 b=$run/$2 n
  for n in "$a" "$b"; do
    rm -rf "$n"; cp -rp "$3" "$n"; rm -f "$n"/MI2-rank*.log
    key "$n" HYDRA-Parameters N-coupling '4 1'; key "$n" HYDRA-Parameters MOSE-iter '0 20'
    key "$n" HYDRA-Parameters IGLOO-coupling 'sources none'; key "$n" MOSE-Parameters newrun false
    key "$n" MOSE-IO decomposition-map ranks-2.map
    (cd "$n" && ls INPUT/*phase.txt > filelist.txt)
  done
  rm -f "$b/OUTPUT/gas-igloo-relaxation.bin"
  (cd "$a" && ulimit -s unlimited && OMP_NUM_THREADS=1 KMP_STACKSIZE=100M timeout 120 \
     $MPIEXEC -n 1 "$exe" : -n 1 bash -c "cd '$b' && exec '$exe'" > run.log 2>&1); arc=$?
}
relax() {
  local k f F=0 tf floors want s READ
  READ="IGLOO's under-relaxation goes on from the source the gas had at MOSE iteration 20, read from \
OUTPUT/gas-igloo-relaxation.bin"
  rleg rp1-r1 1; again rre-r1 "$run/rp1-r1" 1
  for k in 1 16 256; do
    rleg rp1-r1p$k 1 $k; again rre-r1p$k "$run/rp1-r1p$k" 1
    F=$(python3 "$M2/rank_compare.py" "$run/rre-r1" "$run/rre-r1p$k" 0 --measure --skip "$PFILES|\.bin\$" |
        awk '/^worst/ {print $2}')
    awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}' && break
  done
  for f in $((2 * k)) $((3 * k)); do
    rleg rp1-r1p$f 1 $f; again rre-r1p$f "$run/rp1-r1p$f" 1
    tf=$(python3 "$M2/rank_compare.py" "$run/rre-r1" "$run/rre-r1p$f" 0 --measure --skip "$PFILES|\.bin\$" |
         awk '/^worst/ {print $2}')
    F=$(awk -v a="$F" -v b="$tf" 'BEGIN {print (b + 0 > a + 0 ? b : a)}')
  done
  floors="$run/rre-r1p$k,$run/rre-r1p$((2 * k)),$run/rre-r1p$((3 * k))"
  expect "floor  relax: [MOSE-Numerics] cfl + $k, $((2 * k)), $((3 * k)) ulps reach a resolved output (F = $F)" \
    awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}'
  rleg rp1-r4 4
  s=$(python3 "$M2/sweeps.py" store "$run/rp1-r1/OUTPUT/gas-igloo-relaxation.bin" \
      "$run/rp1-r4/OUTPUT/gas-igloo-relaxation.bin" 2>&1)
  expect "store  relax: part1's store on 4 ranks against 1 rank's ($s), every block held, within 10 F" eval \
    "echo '$s' | awk -v f=$F '\$1 == \"STORE\" {split(\$2, w, \"=\"); split(\$4, b, \"=\"); n = split(b[2], c, \",\");
      for (i = 1; i <= n; i++) if (c[i] < 1) bad = 1; ok = !bad && w[2] + 0 <= 10 * f} END {exit !ok}'"
  again rre-r2 "$run/rp1-r4" 2
  expect "store  relax r2: every rank reads the store of 4 ranks back" eval "grep -qF \"$READ\" '$run/rre-r2/run.log'"
  apart rre-a0 rre-a1 "$run/rp1-r4"
  WHOLE="[WARNING] MI2: IGLOO's under-relaxation store OUTPUT/gas-igloo-relaxation.bin is not used: it is missing \
(on MPI rank 1; another rank had none)"
  # rank 0's lines: run.log; those of both ranks: run.log (rank 1's too from an ifx build without -assume
  # noold_unit_star) and the MI2-rank*.log of both folders
  w0=$(grep -cF -- "$WHOLE" "$run/rre-a0/run.log" 2> /dev/null)
  w=$(cat "$run/rre-a0/run.log" "$run"/rre-a[01]/MI2-rank*.log 2> /dev/null | grep -cF -- "$WHOLE")
  r=$(cat "$run/rre-a0/run.log" "$run"/rre-a[01]/MI2-rank*.log 2> /dev/null | grep -cF -- "$READ")
  expect "store  relax apart: the run stops by itself within its 120 s (exit $arc)" [ "$arc" != 124 ]
  expect "store  relax apart: rank 0 warns with rank 1's reason (run.log: ${w0:-0}), no rank goes on from the store \
(reads $r)" eval "[ '${w0:-0}' -ge 1 ] && [ '$r' = 0 ]"
  expect "store  relax apart: rank 1 warns the same: the warning twice over the logs of both ranks ($w)" [ "$w" = 2 ]
  want=$run/rre-r2.expect
  { (cd "$run/rre-r1/OUTPUT" && ls) | grep -Ev "$PFILES|\.bin\$"; echo '[MI2-report]'; } > "$want"
  printf '%s\n' "$run/rre-r1" "$run/rre-r2" 10 --floor "$floors" --skip "$PFILES|\.bin\$" --expect "$want" \
    --roundoff "$here/roundoff.txt" --leg relax --steps-from 4 --resolved "$RES" > "$run/relax-r2.near"
  expect "near   relax r2 ~ r1: the restart's OUTPUT/ and its report from step 4 under the floor" \
    python3 "$M2/rank_compare.py" "$run/rre-r1" "$run/rre-r2" 10 --floor "$floors" --skip "$PFILES|\.bin\$" \
      --expect "$want" --roundoff "$here/roundoff.txt" --leg relax --steps-from 4 --resolved "$RES"
}
on() { case "$LEGS" in *",$1,"*) return 0;; esac; return 1; }
on o1   && legs o1   1 IGLOO-Numerics:relative-tol 6     0       sources
on o2   && legs o2   2 IGLOO-Numerics:relative-tol 6     0       sources
on eu2  && legs eu2  2 MOSE-Numerics:cfl           '5 2 5' '0 20 0' 'euler none euler'
on sw   && legs sw   2 IGLOO-Numerics:relative-tol '5 5' '0 0'   'sources sources'
on sw   && short sw1 4
on hold && legs hold 2 MOSE-Numerics:cfl           '5 2 5' '0 20 0' 'sources none sources'
on cs2  && conv cs2 sources
on ce2  && conv ce2 euler
on relax && relax
finish
