#!/bin/bash
# check.sh <run-dir> <exe>
# MOSE and a time-accurate IGLOO on 1, 2, 4 and 5 MPI ranks (an MPI build of hydra-MI2). The deck of this folder is
# igloo-exchange cut into four blocks of 5 cells along x (test/MI2/make_blocks.py: connections 101 between the blocks,
# the outer pair periodic 201), the blocks at 400 K and 450 K in turn, one parcel per cell (make_blocks.py population,
# README): the rows alternately at +40 and -40 m/s along x, each parcel moved by 0.137 of the cell toward the nearer
# face y = const and along its motion (off the cells' centre lines, the lines of gas order 2's dual nodes; the blocks
# are cut along x only, so no face between ranks lies across y), N times 1 + 0.3 sin(0.7 j + b) (row j, block b), so
# that no two rows and no two blocks hold alike parcels. MOSE's partition puts block b on rank (b - 1) mod r (equal
# blocks, ties in mesh order): on 2 and 4 ranks every face between two blocks is a face between two ranks; on 5 ranks
# one rank holds no block. Closed form (README): 320 of the 400 parcels cross a face between blocks in the 200 steps
# (4 cells of each row of a block, for a travel between 16.815 and 21.815 mm), the -x rows through the periodic pair.
# Legs: gas order 2 (IGLOO's ghost values behind a face between ranks computed by the rank that owns the block behind
# it), gas order 1,
# gas order 2 on the blocks with their faces curved along y (make_blocks.py wave: every node's x moved by
# 0.3 dx sin(0.6 j)) and the parcels at v = 4 m/s toward the nearer face y = const (they change row and reflect at the
# symmetry planes beside the faces between ranks), and the curved leg with outlets for the faces y = const and v = 0
# (side/: there IGLOO's ghost nodes at the ends of a face between ranks are no mirrors, README; with v the edge rows
# would leave through the outlets), and gas order 2 on the deck re-cut into three blocks (make_blocks.py tee: block 1
# the half x < 0.05, blocks 2 and 3 the other half, rows 1 to 7 and 8 to 20; face 2 of block 1 and the periodic pair
# each meet two blocks, a T junction; MOSE's own partition {1}, {2, 3} on 2 ranks and one block per rank on 3), where
# 160 parcels cross a face between blocks (4 cells of each row before each of the two faces along x).
# Claims, per leg:
#  run    : each run ends (GAME OVER, no [ERROR]);
#  rank   : the runs on several ranks say so (MOSE's partition line);
#  cross  : on one rank (test/MI2/pop_cross.py: a parcel's start block from its column, its end block from its live
#           slot, its travel from the snapshot): on the straight faces 320 parcels end in another block than they
#           started in and every travel lies in (16.815, 21.815) mm, the closed form; on the curved faces the count;
#  rows   : the wave leg's parcels change row and reflect (pop_cross.py: rows from y, a reflection a v of the other
#           sign), at least one of each;
#  handed : IGLOO handed at least as many parcels from rank to rank as cross on one rank (each crossing of a face
#           between ranks at least once): a + b of its last ' [IGLOO] block mode: parcels handed over <h> (stages <a>,
#           events <b>, sweeps <c>)' line (none: FAIL);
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
#  disagree: the deck with the gas boundary file's connection of blocks 1 and 2 made walls (make_blocks.py disagree),
#           IGLOO's kept, at gas orders 2 and 1 on 1 and 2 ranks: the runs end, the 2-rank run hands over at least the
#           parcels that cross on one rank, every file of OUTPUT/ but the population byte for byte and the report's
#           step lines equal (IGLOO follows its own file, MOSE its own: README);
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
case $run in *,*) ko "the run directory $run holds a comma: the floor runs are named comma-separated"; finish;; esac
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd); H=$(cd "$M2/../.." && pwd)
MPIEXEC=${MI2_MPIEXEC:-mpiexec}
PFILES='(trajectories|outloc|scatter|snapshot|planes|injection)-[^/]*\.dat$'
HANDED=' [IGLOO] block mode: parcels handed over'   # IGLOO: <h> (stages <a>, events <b>, sweeps <c>)
handed_ab() {  # the last hand-over line of a log: a + b (time-accurate hand-overs); none: -1
  awk -v h="$HANDED" 'index($0, h) == 1 {n = substr($0, length(h) + 1); gsub(/[(),]/, " ", n); split(n, w, " ");
    v = w[3] + w[5]} END {print (v == "" ? -1 : v)}' "$1"
}
clock() { grep '^ \[MI2-report\] cycle ' "$1/run.log"; }
crossers() { python3 -B "$M2/pop_cross.py" "$1" "$(dirname "$IGLOO_RC")"; }  # CROSS n=... (test/MI2/pop_cross.py)
field() { echo "$1" | tr ' ' '\n' | awk -F= -v k="$2" '$1 == k {print $2}'; }    # field <CROSS line> <key>
# within <line> <lo> <hi>: every travel of both directions inside (lo, hi) m (a direction without parcels: none)
within() { echo "$1" | awk -v lo="$2" -v hi="$3" '{for (i = 1; i <= NF; i++) if ($i ~ /^(up|down)=/) {
  a = substr($i, index($i, "=") + 1); b = $(i + 1); if (a == "-") continue; if (!(a + 0 > lo && b + 0 < hi)) bad = 1}}
  END {exit bad}'; }
IGLOO_RC=${IGLOO_TOOLS:-$H/src/lib/IGLOO/tests/tools}/rank_compare.py
POPOPT='--alternate --dy 0.137 --dx 0.137 --n 0.3,0.7,4'   # INPUT/part-population.txt: make_blocks.py population (README)
LO=0.016815; HI=0.021815   # the travel for which 4 of the 5 cells of each row of a block cross (README)
command -v "$MPIEXEC" > /dev/null || { ko "no $MPIEXEC on PATH: load the MPI environment"; finish; }
[ -f "$IGLOO_RC" ] || { ko "no $IGLOO_RC: IGLOO 2.4 or later (IGLOO_TOOLS)"; finish; }
python3 -c 'import numpy' 2> /dev/null || { ko "no numpy: IGLOO's tool reads the population file with it"; finish; }
leg() {  # leg <name> <ranks> <order> <wave 0|1> [ulps]: a run of the deck (of side/ for a name side-*; wave-*: v;
         # tee-*: re-cut into three blocks, make_blocks.py tee, rows 1 to 7 and 8 to 20 behind block 1)
  local d
  d=$(variant "$1" "$here")
  if [ "${1%%-*}" = tee ]; then
    python3 "$M2/make_blocks.py" tee "$d" 7 > /dev/null || ko "$1: the deck could not be re-cut"
  fi
  if [ "${1%%-*}" = side ]; then
    cp "$here/side/input.ini" "$d/input.ini" && cp "$here/side/gas-bc.txt" "$here/side/part-bc.txt" "$d/INPUT/" ||
      ko "$1: the side deck could not be set"
  fi
  if [ "${1%%-*}" = wave ]; then  # the population with v = 4 m/s toward the nearer face y = const
    python3 "$M2/make_blocks.py" population "$H/test/MI2/cases/igloo-exchange/INPUT/part-population.txt" 40.0 \
      "$d/INPUT/part-population.txt" $POPOPT --v 4.0 > /dev/null || ko "$1: the population could not be set"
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
  local L=$1 o=$2 w=$3 rule=$4 k r F=0 f c nc ab tol floors tf nb=4 nx=320; shift 4
  [ "$L" = tee ] && { nb=3; nx=160; }   # tee: the faces between blocks at x = 0.05 and the periodic pair only (README)
  leg $L-r1 1 $o $w
  c=$(crossers "$run/$L-r1"); nc=$(field "$c" n); echo "      $L r1: $c"
  if [ "$w" = 0 ]; then
    expect "cross  $L r1: $nx of the 400 parcels end in another block than they started in, every travel in ($LO, $HI) \
m ($nc)" eval "[ '$nc' = $nx ] && [ '$(field "$c" live)' = 400 ] && within '$c' $LO $HI"
  else
    expect "cross  $L r1: the parcels that end in another block than they started in, counted ($nc of $(field "$c" live) \
live)" eval "[ '$(field "$c" live)' = 400 ] && [ '${nc:-0}' -gt 0 ]"
  fi
  [ "$L" = wave ] && expect "rows   $L r1: parcels change row and reflect at the planes y = const ($(field "$c" rows) in \
another row, $(field "$c" reflected) reflected)" eval "[ '$(field "$c" rows)' -gt 0 ] && [ '$(field "$c" reflected)' -gt 0 ]"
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
    expect "rank   $L r$r: MOSE's partition over $r ranks" grep -q "MPI partition: $nb blocks over $r ranks" "$run/$L-r$r/run.log"
    ab=$(handed_ab "$run/$L-r$r/run.log")
    expect "handed $L r$r: at least the $nc crossings of r1 handed over at stages and events (a + b = $ab)" \
      eval "[ '${nc:-0}' -gt 0 ] && [ '$ab' -ge '$nc' ]"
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
legs tee 2 0 exact 2 3
# --- disagree: the gas boundary file without the connection of blocks 1 and 2, IGLOO's with it -------------------------
dis() {  # dis <name> <ranks> <order>: the deck with make_blocks.py disagree 1:2,2:1, run
  local d; d=$(variant "$1" "$here")
  python3 "$M2/make_blocks.py" disagree "$d" 1:2,2:1 > /dev/null || ko "$1: the gas file could not be changed"
  sed -i "s/^gas-order *=.*/gas-order     = $3/" "$d/input.ini"
  MI2_LAUNCH="$MPIEXEC -n $2" OMP_NUM_THREADS=1 runin "$d"
}
dfiles() { (cd "$1/OUTPUT" && ls | grep -v '^part-population\.bin$'); }
dsame() {  # every file of OUTPUT/ but the population (slot order) byte for byte, at least one
  local f; [ -n "$(dfiles "$1")" ] && [ "$(dfiles "$1")" = "$(dfiles "$2")" ] || return 1
  for f in $(dfiles "$1"); do cmp -s "$1/OUTPUT/$f" "$2/OUTPUT/$f" || return 1; done
}
for o in 2 1; do
  for r in 1 2; do dis disagree-o$o-r$r $r $o; expect "run    disagree o$o r$r: the run ends" ended "$run/disagree-o$o-r$r/run.log"
  done
  a=$run/disagree-o$o-r1; z=$run/disagree-o$o-r2
  c=$(crossers "$a"); nc=$(field "$c" n); ab=$(handed_ab "$z/run.log")
  expect "handed disagree o$o r2: at least the $nc crossings of r1 handed over between the ranks at stages and events \
(a + b = $ab)" eval "[ '${nc:-0}' -gt 0 ] && [ '$ab' -ge '$nc' ]"
  expect "same   disagree o$o r2 = r1: the disagreement acts as on one rank, every file of OUTPUT/ but the population \
byte for byte ($(dfiles "$a" | wc -l) files)" dsame "$a" "$z"
  expect "clock  disagree o$o r2 = r1: the report's step lines equal as text" cmp -s <(clock "$a") <(clock "$z")
done
finish
