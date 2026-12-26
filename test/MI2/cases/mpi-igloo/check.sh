#!/bin/bash
# check.sh <run-dir> <exe>
# MOSE and a time-accurate IGLOO on 1, 2, 4 and 5 MPI ranks (an MPI build of hydra-MI2). The deck of this folder is
# igloo-exchange cut into four blocks of 5 cells along x (test/MI2/make_blocks.py: connections 101 between the blocks,
# the outer pair periodic 201), the blocks at 400 K and 450 K in turn, one parcel per cell at 40 m/s along x, each row
# of parcels moved by 0.137 of the cell along y toward the nearer face y = const (make_blocks.py population: off the
# rows' centre lines, the dual-node lines of gas order 2; the blocks are cut along x only, so no face between ranks
# lies across y). MOSE's partition
# puts block b on rank (b - 1) mod r (equal blocks, ties in mesh order): on 2 and 4 ranks every face between two blocks
# is a face between two ranks; on 5 ranks one rank holds no block. Closed form (README): 320 of the 400 parcels cross a
# face between blocks in the 200 steps.
# Legs: gas order 2 (the gas behind a face between ranks from MOSE's ghosts, IGLOO's set_partner_face), gas order 1,
# gas order 2 on the blocks with their faces curved along y (make_blocks.py wave: every node's x moved by
# 0.3 dx sin(0.6 j)), and the curved leg again with outlets for the faces y = const (side/: there IGLOO's ghost nodes
# at the ends of a face between ranks read the second of the two layers behind it, README).
# Claims, per leg:
#  run    : each run ends (GAME OVER, no [ERROR]);
#  rank   : the runs on several ranks say so (MOSE's partition line);
#  cross  : on one rank, 320 parcels end in another block than they started in, the closed form (README): the start
#           block of parcel n is the (n - 1) mod 20 // 5 + 1-th along x (INPUT/part-population.txt, IDs in its order),
#           its end block the cell of its live slot in the population file;
#  handed : IGLOO handed at least 320 parcels from rank to rank (each crossing of a face between ranks at least once):
#           a + b of its last ' [IGLOO] block mode: parcels handed over <h> (stages <a>, events <b>, sweeps <c>)' line
#           (none: FAIL);
#  floor  : F > 0, F the floor of the one-rank run and its three twins at MOSE's cfl raised by k, 2k and 3k ulps (the
#           step that binds, hence every step perturbed at round-off, independent of the threads;
#           test/MI2/rank_compare.py --measure: the worst relative change of a resolved column), k the first of 1, 16,
#           256 whose twin reaches the outputs (none: FAIL);
#  near   : on several ranks every file of OUTPUT/ but IGLOO's, every [MI2-report] line and the balances against one
#           rank's under that floor (rank_compare.py 10 --floor over the three twins: a resolved column within 10 F of
#           its scale, a column of round-off within 10 times its largest floor difference; the files and parts of
#           rank-files.txt);
#  clock  : the step lines of the report ([MI2-report] cycle ... t0 ... t1 ...) equal one rank's as text: IGLOO's tool
#           keys a particle file's rows by (ID, time);
#  same   : IGLOO's particle files (*-{trajectories,outloc,scatter,snapshot,planes,injection}-*.dat) and hydra's
#           population file (OUTPUT/part-population.bin, gathered by IGLOO, renamed by rank 0; compared on copies named
#           popout.bin) by IGLOO's own rule (IGLOO's tests/tools/rank_compare.py: rows keyed by parcel ID, as the files
#           of a run on ranks hold them in another order, live slots by material, group and ID): bit for bit at gas
#           orders 2 and 1 (measured on 2, 4 and 5 ranks, not proven: one parcel per cell, off the dual-node lines),
#           within 10 F of each column's scale (--tol) on the curved faces (measured bit for bit there too; parcels
#           on the rows' centre lines differed at 5.5e-13 of the scale of the gas's v, README).
# IGLOO_TOOLS names IGLOO's tests/tools (default src/lib/IGLOO/tests/tools of this tree: give the tools of the IGLOO the
# executable was built with); MI2_MPIEXEC names the launcher (default mpiexec).
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd); H=$(cd "$M2/../.." && pwd)
MPIEXEC=${MI2_MPIEXEC:-mpiexec}
PFILES='(trajectories|outloc|scatter|snapshot|planes|injection)-[^/]*\.dat$'
HANDED=' [IGLOO] block mode: parcels handed over'   # IGLOO: <h> (stages <a>, events <b>, sweeps <c>)
handed_ab() {  # the last hand-over line of a log: a + b (time-accurate hand-overs); none: -1
  awk -v h="$HANDED" 'index($0, h) == 1 {n = substr($0, length(h) + 1); gsub(/[(),]/, " ", n); split(n, w, " ");
    v = w[3] + w[5]} END {print (v == "" ? -1 : v)}' "$1"
}
clock() { grep '^ \[MI2-report\] cycle ' "$1/run.log"; }
crossers() {  # crossers <run>: the parcels whose end block (their live slot's cell) differs from their start block
  python3 - "$1" "$(dirname "$IGLOO_RC")" <<'PY'
import os, sys
sys.path.insert(0, sys.argv[2])
from step_tools import decode_pop
run = sys.argv[1]
_, _, mats = decode_pop(os.path.join(run, 'OUTPUT', 'part-population.bin'))[:3]
live = [s for _, groups in mats for _, slots in groups for s in slots if s['time'] >= 0.0]
n = sum(1 for l in open(os.path.join(run, 'INPUT', 'part-population.txt')).read().split('\n')[1:] if l.strip())
print(sum(1 for s in live if s['i'][0] != (s['ID'] - 1) % 20 // 5 + 1) if len(live) == n == 400 else -1)
PY
}
IGLOO_RC=${IGLOO_TOOLS:-$H/src/lib/IGLOO/tests/tools}/rank_compare.py
command -v "$MPIEXEC" > /dev/null || { ko "no $MPIEXEC on PATH: load the MPI environment"; finish; }
[ -f "$IGLOO_RC" ] || { ko "no $IGLOO_RC: IGLOO 2.4 or later (IGLOO_TOOLS)"; finish; }
python3 -c 'import numpy' 2> /dev/null || { ko "no numpy: IGLOO's tool reads the population file with it"; finish; }
leg() {  # leg <name> <ranks> <order> <wave 0|1> [ulps]: a run of the deck (of side/ for a name side-*)
  local d
  d=$(variant "$1" "$here")
  if [ "${1%%-*}" = side ]; then
    cp "$here/side/input.ini" "$d/input.ini" && cp "$here/side/gas-bc.txt" "$here/side/part-bc.txt" "$d/INPUT/" ||
      ko "$1: the side deck could not be set"
  fi
  sed -i "s/^gas-order *=.*/gas-order     = $3/" "$d/input.ini"
  [ "$4" = 1 ] && { python3 "$M2/make_blocks.py" wave "$d" 0.3 0.6 > /dev/null || ko "$1: the faces could not be curved"; }
  [ -n "${5:-}" ] && { python3 "$M2/make_blocks.py" bump "$d/input.ini" "$5" MOSE-Numerics:cfl > /dev/null ||
                       ko "$1: [MOSE-Numerics] cfl could not be raised"; }
  MI2_LAUNCH="$MPIEXEC -n $2" OMP_NUM_THREADS=1 runin "$d"
  expect "run    $1: the run ends" ended "$d/run.log"
}
# twin <label> <order> <wave> <ulps>: the one-rank run's twin at MOSE's cfl + <ulps> ulps; F of the pair in tf
twin() {
  leg $1-r1p$4 1 $2 $3 $4
  python3 "$M2/rank_compare.py" "$run/$1-r1" "$run/$1-r1p$4" 0 --measure --skip "$PFILES|\\.bin\$" > "$run/floor-$1-$4.txt"
  grep -E '^(ROUNDOFF|worst|FAIL)' "$run/floor-$1-$4.txt" | sed "s/^/      floor $4: /"
  tf=$(awk '/^worst/ {print $2}' "$run/floor-$1-$4.txt")
}
# legs <label> <order> <wave> <exact|band> <ranks>...: one rank, its floor (three twins), then each rank count
legs() {
  local L=$1 o=$2 w=$3 rule=$4 k r F=0 f nc ab tol floors tf; shift 4
  leg $L-r1 1 $o $w
  nc=$(crossers "$run/$L-r1")
  expect "cross  $L r1: 320 of the 400 parcels end in another block than they started in ($nc)" test "$nc" -eq 320
  for k in 1 16 256; do
    twin $L $o $w $k; F=$tf
    awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}' && break
  done
  for f in $((2 * k)) $((3 * k)); do
    twin $L $o $w $f; F=$(awk -v a="$F" -v b="$tf" 'BEGIN {print (b + 0 > a + 0 ? b : a)}')
  done
  floors="$run/$L-r1p$k,$run/$L-r1p$((2 * k)),$run/$L-r1p$((3 * k))"
  expect "floor  $L: MOSE's cfl + $k, $((2 * k)), $((3 * k)) ulps reach a resolved output (F = $F, the largest)" \
    awk -v f="$F" 'BEGIN {exit !(f + 0 > 0)}'
  [ "$rule" = band ] && tol="--tol $(awk -v f="$F" 'BEGIN {printf "%.3e", 10 * f}')" || tol=
  for r in "$@"; do
    leg $L-r$r $r $o $w
    expect "rank   $L r$r: MOSE's partition over $r ranks" grep -q "MPI partition: 4 blocks over $r ranks" "$run/$L-r$r/run.log"
    ab=$(handed_ab "$run/$L-r$r/run.log")
    expect "handed $L r$r: at least 320 parcels handed over at stages and events (a + b = $ab)" test "$ab" -ge 320
    expect "near   $L r$r ~ r1: OUTPUT/, [MI2-report] and the balances under the floor of r1 and its three twins" \
      python3 "$M2/rank_compare.py" "$run/$L-r1" "$run/$L-r$r" 10 --floor "$floors" --skip "$PFILES|\\.bin\$" \
        --expect "$here/rank-files.txt" --roundoff "$here/roundoff.txt" --leg "$L"
    expect "clock  $L r$r ~ r1: the report's step lines equal as text" \
      cmp -s <(clock "$run/$L-r1") <(clock "$run/$L-r$r")
    expect "same   $L r$r ~ r1: IGLOO's particle files ${tol:-bit for bit} (IGLOO's rule)" \
      python3 "$IGLOO_RC" "$run/$L-r1/OUTPUT" "$run/$L-r$r/OUTPUT" $tol --files "$PFILES"
    mkdir -p "$run/pop-$L-r1" "$run/pop-$L-r$r"
    cp "$run/$L-r1/OUTPUT/part-population.bin" "$run/pop-$L-r1/popout.bin"
    cp "$run/$L-r$r/OUTPUT/part-population.bin" "$run/pop-$L-r$r/popout.bin"
    expect "same   $L r$r ~ r1: hydra's population file ${tol:-bit for bit} (IGLOO's --pop rule)" \
      python3 "$IGLOO_RC" "$run/pop-$L-r1" "$run/pop-$L-r$r" $tol --files 'popout\.bin$' --pop
  done
}
legs o2 2 0 exact 2 4 5
legs o1 1 0 exact 2 4
legs wave 2 1 band 2 4
legs side 2 1 band 2 4
finish
