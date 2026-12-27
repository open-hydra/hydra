#!/bin/bash
# check.sh <run-dir> <exe>
# MOSE, ICE and a time-accurate IGLOO sharing each step, on 1, 2 and 4 MPI ranks (an MPI build of hydra-MI2). The deck
# of this folder is three-exchange cut into four blocks along x (test/MI2/make_blocks.py), the blocks at 400 K and
# 450 K in turn, with [ICE-Numerics] tau-factor = 1e-3, so that the step of the three (1/dt = 1/(ICE's relaxation step)
# + 1/(IGLOO's offer), MI2's Both_Step) binds: ICE's relaxation step then comes from the drops' relaxation time in the
# blocks of each rank, which differs between the 400 K and the 450 K blocks, and every rank must take the least. The
# parcels (make_blocks.py population, README): one per cell, at 40 m/s along x, the rows alternately along +x and -x,
# each parcel moved by 0.137 of the cell toward the nearer face y = const and along its motion, N varied by row and
# block; closed form (README): 80 of the 400 parcels cross a face between blocks, the one cell of each row of a block
# nearest the face it moves toward, while ICE shares the step.
# Claims:
#  run    : each run ends (GAME OVER, no [ERROR]);
#  rank   : the runs on 2 and 4 ranks say so (MOSE's partition line);
#  cross  : on one rank, 80 parcels end in another block than they started in, every travel in (1.815, 6.815) mm, for
#           which one cell of each row of a block crosses (test/MI2/pop_cross.py: the start block from the parcel's x,
#           the end block from its live slot, the travel from the snapshot);
#  handed : IGLOO handed at least those 80 parcels from rank to rank (every face between blocks is one between ranks on
#           2 and 4 ranks): a + b of its last ' [IGLOO] block mode: parcels handed over' line (none: FAIL);
#  binds  : every step of the one-rank run is below half the median step of the same run at tau-factor 1 (MOSE's
#           step binds there: three-exchange's README), so the step of the three sets them;
#  floor  : F > 0, F the floor of the one-rank run and its three twins at tau-factor raised by k, 2k and 3k ulps (the
#           knob of the step that binds; test/MI2/rank_compare.py --measure: the worst relative change of a resolved
#           column), k the first of 1, 16, 256 whose twin reaches the outputs (none: FAIL);
#  near   : on 2 and 4 ranks every file of OUTPUT/ but IGLOO's, every [MI2-report] line and the balances against one
#           rank's under that floor (rank_compare.py 10 --floor over the three twins: a resolved column within 10 F of
#           its scale, a column of round-off within 10 times its largest floor difference; the files and parts of
#           rank-files.txt);
#  clock  : the step lines of the report equal one rank's as text (IGLOO's tool keys a particle file's rows by time);
#  same   : IGLOO's particle files (*-{trajectories,outloc,scatter,snapshot,planes,injection}-*.dat) and the population
#           file (on copies named popout.bin) bit for bit, by IGLOO's own rule (IGLOO's tests/tools/rank_compare.py,
#           rows keyed by parcel ID; measured on 2 and 4 ranks: the deck starts one parcel per cell).
# IGLOO_TOOLS names IGLOO's tests/tools (default src/lib/IGLOO/tests/tools of this tree: give the tools of the IGLOO the
# executable was built with); MI2_MPIEXEC names the launcher (default mpiexec).
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
case $run in *,*) ko "the run directory $run holds a comma: the floor runs are named comma-separated"; finish;; esac
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd); H=$(cd "$M2/../.." && pwd)
MPIEXEC=${MI2_MPIEXEC:-mpiexec}
PFILES='(trajectories|outloc|scatter|snapshot|planes|injection)-[^/]*\.dat$'
clock() { grep '^ \[MI2-report\] cycle ' "$1/run.log"; }
HANDED=' [IGLOO] block mode: parcels handed over'   # IGLOO: <h> (stages <a>, events <b>, sweeps <c>)
handed_ab() {  # the last hand-over line of a log: a + b (time-accurate hand-overs); none: -1
  awk -v h="$HANDED" 'index($0, h) == 1 {n = substr($0, length(h) + 1); gsub(/[(),]/, " ", n); split(n, w, " ");
    v = w[3] + w[5]} END {print (v == "" ? -1 : v)}' "$1"
}
field() { echo "$1" | tr ' ' '\n' | awk -F= -v k="$2" '$1 == k {print $2}'; }    # field <CROSS line> <key>
within() { echo "$1" | awk -v lo="$2" -v hi="$3" '{for (i = 1; i <= NF; i++) if ($i ~ /^(up|down)=/) {
  a = substr($i, index($i, "=") + 1); b = $(i + 1); if (a == "-") continue; if (!(a + 0 > lo && b + 0 < hi)) bad = 1}}
  END {exit bad}'; }
IGLOO_RC=${IGLOO_TOOLS:-$H/src/lib/IGLOO/tests/tools}/rank_compare.py
command -v "$MPIEXEC" > /dev/null || { ko "no $MPIEXEC on PATH: load the MPI environment"; finish; }
[ -f "$IGLOO_RC" ] || { ko "no $IGLOO_RC: IGLOO 2.4 or later (IGLOO_TOOLS)"; finish; }
python3 -c 'import numpy' 2> /dev/null || { ko "no numpy: IGLOO's tool reads the population file with it"; finish; }
leg() {  # leg <name> <ranks> [ulps | tau1]: a run of the deck
  local d
  d=$(variant "$1" "$here")
  case "${3:-}" in
    tau1) sed -i 's/^tau-factor *=.*/tau-factor           = 1/' "$d/input.ini" ;;
    '')   ;;
    *)    python3 "$M2/make_blocks.py" bump "$d/input.ini" "$3" ICE-Numerics:tau-factor > /dev/null ||
            ko "$1: [ICE-Numerics] tau-factor could not be raised" ;;
  esac
  MI2_LAUNCH="$MPIEXEC -n $2" OMP_NUM_THREADS=1 runin "$d"
  expect "run    $1: the run ends" ended "$d/run.log"
}
steps() {  # the steps t1 - t0 of a run's [MI2-report] step lines
  awk '$2 == "cycle" && $4 == "step" {print $9 - $7}' "$1/run.log"
}
leg r1 1
c=$(python3 -B "$M2/pop_cross.py" "$run/r1" "$(dirname "$IGLOO_RC")"); nc=$(field "$c" n); echo "      r1: $c"
expect "cross  r1: 80 of the 400 parcels end in another block than they started in, every travel in (0.001815, \
0.006815) m ($nc)" eval "[ '$nc' = 80 ] && [ '$(field "$c" live)' = 400 ] && within '$c' 0.001815 0.006815"
leg r1t 1 tau1
expect "binds  : every step of r1 below half the median step of r1t" awk -v s="$(steps "$run/r1t" | sort -g | \
  awk '{v[NR] = $1} END {print v[int((NR + 1) / 2)]}')" \
  'NR == FNR {n++; if (!($1 < 0.5 * s)) bad = 1} END {exit !(n > 0 && s > 0 && !bad)}' <(steps "$run/r1")
twin() {  # twin <ulps>: the one-rank run's twin at tau-factor + <ulps> ulps; F of the pair in tf
  leg r1p$1 1 $1
  python3 "$M2/rank_compare.py" "$run/r1" "$run/r1p$1" 0 --measure --skip "$PFILES|\\.bin\$" > "$run/floor-$1.txt"
  grep -E '^(ROUNDOFF|worst|FAIL)' "$run/floor-$1.txt" | sed "s/^/      floor $1: /"
  tf=$(awk '/^worst/ {print $2}' "$run/floor-$1.txt")
}
F=0
for k in 1 16 256; do
  twin $k; F=$tf
  awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}' && break
done
for f in $((2 * k)) $((3 * k)); do
  twin $f; F=$(awk -v a="$F" -v b="$tf" 'BEGIN {print (b + 0 > a + 0 ? b : a)}')
done
floors="$run/r1p$k,$run/r1p$((2 * k)),$run/r1p$((3 * k))"
expect "floor  : tau-factor + $k, $((2 * k)), $((3 * k)) ulps reach a resolved output (F = $F, the largest)" \
  awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}'
for r in 2 4; do
  leg r$r $r
  expect "rank   r$r: MOSE's partition over $r ranks" grep -q "MPI partition: 4 blocks over $r ranks" "$run/r$r/run.log"
  ab=$(handed_ab "$run/r$r/run.log")
  expect "handed r$r: at least the $nc crossings of r1 handed over at stages and events (a + b = $ab)" \
    eval "[ '${nc:-0}' -gt 0 ] && [ '$ab' -ge '$nc' ]"
  expect "near   r$r ~ r1: OUTPUT/, [MI2-report] and the balances under the floor of r1 and its three twins" \
    python3 "$M2/rank_compare.py" "$run/r1" "$run/r$r" 10 --floor "$floors" --skip "$PFILES|\\.bin\$" \
      --expect "$here/rank-files.txt" --roundoff "$here/roundoff.txt" --leg three
  expect "clock  r$r ~ r1: the report's step lines equal as text" cmp -s <(clock "$run/r1") <(clock "$run/r$r")
  expect "same   r$r ~ r1: IGLOO's particle files bit for bit (IGLOO's rule)" \
    python3 "$IGLOO_RC" "$run/r1/OUTPUT" "$run/r$r/OUTPUT" --files "$PFILES"
  mkdir -p "$run/pop-r1" "$run/pop-r$r"
  cp "$run/r1/OUTPUT/part-population.bin" "$run/pop-r1/popout.bin"
  cp "$run/r$r/OUTPUT/part-population.bin" "$run/pop-r$r/popout.bin"
  expect "same   r$r ~ r1: the population file bit for bit (IGLOO's --pop rule)" \
    python3 "$IGLOO_RC" "$run/pop-r1" "$run/pop-r$r" --files 'popout\.bin$' --pop
done
finish
