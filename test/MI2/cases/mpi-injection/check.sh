#!/bin/bash
# check.sh <run-dir> <exe> [legs]
# A time-accurate IGLOO's inlet faces on 1, 2 and 4 MPI ranks (an MPI build of hydra-MI2). The deck of this folder is
# igloo-exchange cut into four blocks of 5 cells along x (test/MI2/make_blocks.py), every block at 400 K; each run takes
# igloo-injection's input.ini and deck (../igloo-injection/injection.py deck: the gas uniform at 150 m/s, the 403 gas
# inlet and IGLOO's 401 inlet on face 1 of block 1, the 400 outlets on face 2 of block 4): 20 sites, all on block 1.
# Layouts: 1 rank; 2 ranks with the decomposition map 1 0 1 0 (the sites on rank 1, the outlet on rank 0); 4 ranks with
# 3 2 1 0 (the sites on rank 3): every face between blocks is a face between ranks, and rank 0 holds no site. Closed
# form (README): 124 releases a site, the first at step 5, then every 4 steps; 5860 crossings of the faces between
# blocks and 1420 exits in the 500 steps.
# Claims:
#  run     : each run ends (GAME OVER, no [ERROR]);
#  rank    : the runs on 2 and 4 ranks say so (MOSE's partition line and the map it read; across, curve and atrain on
#            2 ranks: MOSE's partition line, and IGLOO's blocks on ranks for curve and atrain);
#  train   : on every layout, igloo-injection's claims on the run alone (injection.py train): each site's release
#            times against IGLOO's rule on the run's clock, each parcel's mass, the IDs, each row, the exits, the books
#            of every step (igloo-injected, igloo-parcels) -- closed forms, no other run;
#  cross   : the crossings of faces between blocks on one rank, from its records (injection.py crossings: each parcel
#            from its release X to its exit or snapshot X, none moving back along x): 5860 on the train, the closed form
#            (README); counted on the slip leg, whose parcels slow down (no closed form);
#  handed  : IGLOO handed at least as many parcels from rank to rank as they cross faces between blocks on one rank,
#            every face between blocks a face between ranks here (the maps): a + b of its last
#            ' [IGLOO] block mode: parcels handed over <h> (stages <a>, events <b>, sweeps <c>)' line (none: FAIL);
#  floor   : F > 0, F the floor of the one-rank run and its six twins at MOSE's cfl raised by k, 2k, ... 6k ulps (the
#            step that binds; six, as the closures of the balances move by up to 45 times more in one of three twins
#            than in another): the worst relative change of a resolved column of the release and exit records, the
#            report and the population (injection.py twin --measure --pop) and of the other files
#            (test/MI2/rank_compare.py --measure), k the first of 1, 16, 256 whose twin reaches them (none: FAIL);
#  same    : on 2 and 4 ranks against one rank (injection.py twin 10 --floor --pop): the IDs of both records, of the
#            snapshot and of the population's live slots, none held twice, X Y Z d_p m_p of each release, the bc of each
#            exit, each slot's cell and random state equal (rows matched by (group, ID)); every other column, the
#            report's t0, t1, igloo-injected and igloo-parcels at every step and the slots' reals under the floor of the
#            six twins (a resolved column within 10 F of its scale, a column of round-off, named in roundoff.txt, within
#            10 times its largest floor difference);
#  near    : the gas field and the other text files of OUTPUT/, the [MI2-report] lines and the balances under that floor
#            (rank_compare.py 10 --floor, the files and parts of rank-files.txt, the round-off columns of roundoff.txt;
#            *.bin left out);
#  zero    : parcels-per-cell = 0, no population, 20 steps, on 1 and 2 ranks: no parcel at all; injection.py zero on
#            each, and OUTPUT/ and the report of the two runs equal byte for byte (nothing of IGLOO's reaches the gas);
#  restart : 249 steps on 2 ranks, then 251 from their files on 4 ranks (the first step of the restart, the train's
#            step 250, has parcels crossing faces between ranks: README): both runs end, IGLOO reads its population
#            back; same: the restart's report lines, records, snapshot and population against one rank's run in one go,
#            under the train's floor; near: the run against the same two runs on one rank (249, then 251 from their
#            files) under the floor of those and their six twins at the train's k, 2k, ... 6k;
#  slip    : kV = 2, 250 steps, on the three layouts: injection.py slip on each (the books of every step, releases and
#            exits, the gas moved); floor, same, near as above with the slip deck's own floor. Here the face state
#            MOSE hands changes with the gas: a release on the sites' rank starts at kV times the face state of its
#            step only if that rank received it (on the uniform train IGLOO's set-up seed equals it).
#  across  : ycut/ (igloo-exchange cut along y into two blocks, each from inlet to outlet) on 1 and 2 ranks, kV = 2,
#            250 steps, the inflow of each record varied by row and block (FLUX): the inlet face on both ranks (10
#            records each). injection.py slip on each; no parcel handed over; at every step the inflow handed IGLOO and
#            its record count equal one rank's as text, each on its own line (a sum over the ranks replaced by one
#            rank's own value is red there); same and near as above under the floor of r1 and three twins: a cell sums
#            its parcels' sources in slot order and a new parcel takes the first free slot of its rank, so on 2 ranks
#            the parcels sharing a cell are summed in another order (README);
#  restart : across, 125 steps then 125 from their files, on 1 then 1, 2 then 1 and 1 then 2 ranks: IGLOO reads its
#            population back each time; 1 then 1 equals across r1, every file of OUTPUT/ byte for byte; same and near
#            of the last two against it under the floor of 1 then 1 and three twins;
#  curve   : across at gas order 2, the faces y = const of both blocks curved along x (make_blocks.py wave ... j:
#            every node's y moved by 0.3 dy sin(0.6 i)): the face between the ranks meets the inlet and the outlet,
#            where IGLOO places ghost nodes at its ends from the partner block; on 1 and 2 ranks, injection.py slip on
#            each, no parcel handed over (the rows next to the face start 2.5 mm from it, the face moves by up to 1.5 mm:
#            README), same and near under the floor of r1 and three twins.
#  Then the train (kV 1, 500 steps) on the two blocks, on 1 and 2 ranks: injection.py train on each (the IDs in site
#  order over the sites of both blocks).
# MI2_MPIEXEC names the launcher (default mpiexec).
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd); H=$(cd "$M2/../.." && pwd)
MPIEXEC=${MI2_MPIEXEC:-mpiexec}
INJ=$cases/igloo-injection/injection.py
WANT=$here/rank-files.txt
LIST=$here/roundoff.txt
HANDED=' [IGLOO] block mode: parcels handed over'   # IGLOO: <h> (stages <a>, events <b>, sweeps <c>)
handed_ab() {  # the last hand-over line of a log: a + b (time-accurate hand-overs); none: -1
  awk -v h="$HANDED" 'index($0, h) == 1 {n = substr($0, length(h) + 1); gsub(/[(),]/, " ", n); split(n, w, " ");
    v = w[3] + w[5]} END {print (v == "" ? -1 : v)}' "$1"
}
command -v "$MPIEXEC" > /dev/null || { ko "no $MPIEXEC on PATH: load the MPI environment"; finish; }
# key <dir> <section> <key> <value>: one key of a section of input.ini, replaced or added (as igloo-injection's)
key() {
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  awk -v s="[$2]" -v k="$3" '/^\[/ {in_s = ($0 == s)} in_s && $1 == k {n++} END {exit n != 1}' "$1/input.ini" ||
    ko "$(basename "$1"): [$2] $3 could not be set"
}
# maps <dir>: INPUT/gas-ranks-2.map (1 0 1 0) and gas-ranks-4.map (3 2 1 0), MOSE's 13 integers per block of 5 x 20 x 1
maps() {
  local n r b
  for n in 2 4; do
    { echo "# mpi-injection: blocks 1 to 4 on ranks $([ $n = 2 ] && echo '1 0 1 0' || echo '3 2 1 0')"
      echo '# new parent i0 i1 j0 j1 k0 k1 ni nj nk cells rank'
      b=0
      for r in $([ $n = 2 ] && echo 1 0 1 0 || echo 3 2 1 0); do
        b=$((b + 1))
        printf '%6d%6d%6d%6d  %6d%6d  %6d%6d     %5d%5d%5d%13d%6d\n' $b $b 1 5 1 20 1 1 5 20 1 100 $r
      done; } > "$1/INPUT/gas-ranks-$n.map"
  done
}
# deck <name>: this folder's blocks with igloo-injection's input.ini, no population (the path only: called as $(deck))
deck() {
  local d; d=$(variant "$1" "$here"); rm -f "$d/INPUT/part-population.txt"
  cp -p "$cases/igloo-injection/input.ini" "$d/input.ini"
  echo "$d"
}
# build <dir> <kV> <steps> [ulps]: kV and the steps, the gas tables of constant cp, the channel (injection.py deck: after
# the keys; at kV /= 1 the gas mass flux of each inlet record varied by its row and block, FLUX), the maps; MOSE's cfl
# raised by ulps (called in this shell: its failures are counted)
FLUX=0.3,0.7   # g (1 + 0.3 sin(0.7 j + b)) on the record of block b, row j (from 0): the slip decks (README)
build() {
  key "$1" igloo-injection kV "$2"; key "$1" HYDRA-Parameters N-coupling "$3"
  python3 -B "$cases/shared-step/shared.py" perfect-gas "$1" 1044 400 > /dev/null || ko "$(basename "$1"): the gas could not be set"
  python3 -B "$INJ" deck "$1" $([ "$2" = 1.0 ] || echo "$FLUX") > "$1/deck.log" 2>&1 ||
    ko "$(basename "$1"): the deck could not be set: $(tail -1 "$1/deck.log")"
  maps "$1"
  if [ -n "${4:-}" ]; then
    python3 "$M2/make_blocks.py" bump "$1/input.ini" "$4" MOSE-Numerics:cfl > /dev/null ||
      ko "$(basename "$1"): [MOSE-Numerics] cfl could not be raised"
  fi
}
# go <dir> <ranks> [log]: a run of <dir> on <ranks> ranks (its map on 2 and 4), on its OUTPUT/ when log is given
go() {
  local d=$1 r=$2
  [ "$r" -gt 1 ] && [ -f "$d/INPUT/gas-ranks-$r.map" ] && key "$d" MOSE-IO decomposition-map "ranks-$r.map"
  if [ -z "${3:-}" ]; then
    MI2_LAUNCH="$MPIEXEC -n $r" OMP_NUM_THREADS=1 runin "$d"
    expect "run     $(basename "$d"): the run ends" ended "$d/run.log"
  else
    (cd "$d" && ulimit -s unlimited && OMP_NUM_THREADS=1 KMP_STACKSIZE=100M timeout "${RUN_TIMEOUT:-3600}" \
       $MPIEXEC -n "$r" "$exe" > "$3" 2>&1)
    expect "run     $(basename "$d") $3: the run ends" ended "$d/$3"
  fi
}
judge() {  # judge <label> <args of injection.py>: its PASS/FAIL lines counted, prefixed; its CROSSINGS count in nc
  local out; out=$(python3 -B "$INJ" "${@:2}" 2>&1)
  nc=$(echo "$out" | awk '$1 == "CROSSINGS" {print $2}'); nc=${nc:--1}
  echo "$out" | grep -E '^(PASS|FAIL)' | sed "s/^\(PASS\|FAIL\) */\1  $1: /"
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  echo "$out" | grep -q '^== ' || ko "$1: the check did not finish: $(echo "$out" | tail -1)"
}

# twin <leg> <kV> <steps> <ulps>: the one-rank deck's twin at MOSE's cfl + <ulps> ulps; the worst F of the pair (the
# records, the report and the population; the other files) in tf, its path in tp
twin() {
  local f1 f2
  tp=$(deck $1-r1p$4); build "$tp" "$2" "$3" $4; go "$tp" 1
  python3 -B "$INJ" twin "$one" "$tp" --measure --pop > "$run/floor-$1-$4-twin.txt" 2>&1
  python3 "$M2/rank_compare.py" "$one" "$tp" 0 --measure > "$run/floor-$1-$4.txt"
  grep -hE '^(\[measure\]|ROUNDOFF|worst|FAIL)' "$run/floor-$1-$4-twin.txt" "$run/floor-$1-$4.txt" | sed "s/^/      floor $4: /"
  f1=$(awk '/^\[measure\]/ {print $3}' "$run/floor-$1-$4-twin.txt")
  f2=$(awk '/^worst/ {print $2}' "$run/floor-$1-$4.txt")
  tf=$(awk -v a="$f1" -v b="$f2" 'BEGIN {print (a + 0 > b + 0 ? a + 0 : b + 0)}')
}
# layouts <leg> <kV> <steps> <mode> [closed form]: the deck on 1 rank, its crossings (= the closed form when given),
# its floor (six twins), on 2 and 4 ranks; sets one, flo (the twins' paths, comma-separated) and kk
layouts() {
  local L=$1 k d r ab F=0 f tf tp cr
  one=$(deck $L-r1); build "$one" "$2" "$3"; go "$one" 1
  judge "$4 $L r1" "$4" "$one"
  judge "cross   $L r1" crossings "$one" ${5:-}; cr=$nc
  for k in 1 16 256; do
    twin $L "$2" "$3" $k; F=$tf
    awk -v f="$F" 'BEGIN {exit !(f > 0)}' && break
  done
  flo=$tp
  for f in 2 3 4 5 6; do
    twin $L "$2" "$3" $((f * k)); F=$(awk -v a="$F" -v b="$tf" 'BEGIN {print (b + 0 > a + 0 ? b : a)}'); flo=$flo,$tp
  done
  expect "floor   $L: MOSE's cfl + $k to $((6 * k)) ulps in steps of $k reach a resolved output (F = $F, the largest)" \
    awk -v f="$F" 'BEGIN {exit !(f > 0)}'
  kk=$k
  for r in 2 4; do
    d=$(deck $L-r$r); build "$d" "$2" "$3"; go "$d" $r
    expect "rank    $L r$r: MOSE's partition over $r ranks, read from the map" eval \
      "grep -q 'MPI partition: 4 blocks over $r ranks' '$d/run.log' && grep -q 'MPI partition read from INPUT/gas-ranks-$r.map' '$d/run.log'"
    judge "$4 $L r$r" "$4" "$d"
    ab=$(handed_ab "$d/run.log")
    expect "handed  $L r$r: at least the $cr crossings of r1 handed over at stages and events (a + b = $ab)" \
      eval "[ '$cr' -gt 0 ] && [ '$ab' -ge '$cr' ]"
    judge "same    $L r$r" twin "$one" "$d" 10 --floor "$flo" --pop --roundoff "$LIST" --leg "$L"
    expect "near    $L r$r ~ r1: OUTPUT/, [MI2-report] and the balances under the floor of r1 and its six twins" \
      python3 "$M2/rank_compare.py" "$one" "$d" 10 --floor "$flo" --expect "$WANT" --roundoff "$LIST" --leg "$L"
  done
}
# the legs (the third argument: a comma-separated list, default all), each independent of the others: train (the
# train and its restart), slip, zero, across (the y cut and its restarts), curve, atrain (the train on the y cut)
LEGS=,${3:-train,slip,zero,across,curve,atrain},
on() { case "$LEGS" in *",$1,"*) return 0;; esac; return 1; }
if on train; then
layouts train 1.0 500 train 5860
# --- restart: 249 steps on 2 ranks, 251 more on 4; on one rank, and its six twins at the train's k to 6k ------------
for x in 2:4: 1:1: 1:1:$kk 1:1:$((2 * kk)) 1:1:$((3 * kk)) 1:1:$((4 * kk)) 1:1:$((5 * kk)) 1:1:$((6 * kk)); do
  IFS=: read -r ra rb u <<< "$x"
  d=$(deck restart-$ra-$rb${u:+p$u}); build "$d" 1.0 249 $u; go "$d" "$ra"
  key "$d" MOSE-Parameters newrun false
  key "$d" HYDRA-Parameters N-coupling 251
  go "$d" "$rb" run2.log
  expect "restart : IGLOO reads its population back ($ra then $rb ranks${u:+, cfl + $u ulp})" \
    grep -q 'IGLOO restarts with its population from' "$d/run2.log"
done
judge "same    restart" twin "$one" "$run/restart-2-4" 10 --floor "$flo" --log run2.log --pop --roundoff "$LIST" --leg restart
rflo=$(for f in 1 2 3 4 5 6; do printf '%s,' "$run/restart-1-1p$((f * kk))"; done); rflo=${rflo%,}
expect "near    restart ~ restart on 1 rank: OUTPUT/, the first run's [MI2-report] and balances under their floor" \
  python3 "$M2/rank_compare.py" "$run/restart-1-1" "$run/restart-2-4" 10 \
    --floor "$rflo" --expect "$WANT" --roundoff "$LIST" --leg restart
fi
# --- slip: kV = 2, the face state MOSE hands moves with the gas ------------------------------------------------------
on slip && layouts slip 2.0 250 slip
# --- zero: no parcel at all, on 1 and 2 ranks ---------------------------------------------------------------------
if on zero; then
for r in 1 2; do
  d=$(deck zero-r$r); build "$d" 1.0 20; key "$d" IGLOO-BC parcels-per-cell 0; go "$d" $r
  judge "zero    r$r" zero "$d"
done
judge "zero    r2 = r1" same-tree "$run/zero-r1" "$run/zero-r2"
zreport() { grep '^ \[MI2-report\]' "$1/run.log"; }
expect "zero    r2 = r1: the report's lines equal as text" \
  eval "[ -n \"\$(zreport '$run/zero-r1')\" ] && cmp -s <(zreport '$run/zero-r1') <(zreport '$run/zero-r2')"
fi
# --- across: the channel cut along y (ycut/: two blocks of 20 x 10 x 1 cells), its inlet face on both ranks ----------
ydeck() {  # ydeck <name>: ycut/ with igloo-injection's input.ini, no population; no decomposition map (MOSE's own)
  local d; d=$(variant "$1" "$here/ycut"); rm -f "$d/INPUT/part-population.txt"
  cp -p "$cases/igloo-injection/input.ini" "$d/input.ini"
  echo "$d"
}
# inlet <dir> <tag> [field]: a report line of every step (its field: 1 the mass flow, 2 the record count)
inlet() { grep "^ \[MI2-report\] $2 " "$1/run.log" | awk -v f="${3:-0}" '{print (f ? $(2 + f) : $0)}'; }
same_inlet() {  # same_inlet <label> <tag> [field]: that of r2 equal r1's as text, at every step (none: FAIL)
  expect "$1" eval "[ -n \"\$(inlet '$ya' $2 ${3:-})\" ] && cmp -s <(inlet '$ya' $2 ${3:-}) <(inlet '$yb' $2 ${3:-})"
}
if on across; then
ya=$(ydeck across-r1); build "$ya" 2.0 250; rm -f "$ya"/INPUT/gas-ranks-*.map; go "$ya" 1
yb=$(ydeck across-r2); build "$yb" 2.0 250; rm -f "$yb"/INPUT/gas-ranks-*.map; go "$yb" 2
expect "across  : IGLOO's inlet records, 10 on face 1 of each block" eval \
  "[ \"\$(awk 'NF == 6 && \$5 == 1 && \$6 == 401 {n[\$1]++} END {print n[1] + 0, n[2] + 0}' '$yb/INPUT/part-bc.txt')\" = '10 10' ]"
expect "rank    across r2: MOSE's partition over 2 ranks (its rule: block 1 on rank 0, block 2 on rank 1)" \
  grep -q 'MPI partition: 2 blocks over 2 ranks' "$yb/run.log"
judge "slip    across r1" slip "$ya"
judge "slip    across r2" slip "$yb"
expect "handed  across r2: IGLOO in block mode, no parcel handed over (no hand-over line: IGLOO prints one when its count \
leaves 0): each stays in the row of its site" eval "grep -qF ' [IGLOO] block mode: 2 blocks on 2 ranks' '$yb/run.log' && \
  ! grep -qF '$HANDED' '$yb/run.log'"
same_inlet "mdot    across r2 = r1: the inflow handed IGLOO (igloo-inlet-mdot, the mass flow) at every step" igloo-inlet-mdot 1
same_inlet "records across r2 = r1: the face records carrying it (igloo-inlet-mdot, the count) at every step" igloo-inlet-mdot 2
# the rest under the floor of r1 and its three twins: with the inflow varied by row, the parcels sharing a cell are
# summed in another order on ranks (README), so the runs part at round-off
ytwin() {  # ytwin <name> <steps> <ulps> [restart]: a one-rank twin of the across deck at MOSE's cfl + ulps, in tp
  tp=$(ydeck "$1"); build "$tp" 2.0 "$2" "$3"; rm -f "$tp"/INPUT/gas-ranks-*.map; go "$tp" 1
  if [ -n "${4:-}" ]; then key "$tp" MOSE-Parameters newrun false; go "$tp" 1 run2.log; fi
}
yfloor() {  # yfloor <one> <name> <steps> [restart]: the first k of 1, 16, 256 whose twin reaches the outputs; flo, kk
  local k f F tp
  for k in 1 16 256; do
    ytwin "${2}p$k" "$3" $k ${4:-}
    python3 -B "$INJ" twin "$1" "$tp" --measure --pop > "$run/floor-$2-$k-twin.txt" 2>&1
    python3 "$M2/rank_compare.py" "$1" "$tp" 0 --measure > "$run/floor-$2-$k.txt"
    F=$(awk '/^\[measure\]/ {a = $3} /^worst/ {b = $2} END {print (a + 0 > b + 0 ? a + 0 : b + 0)}' \
          "$run/floor-$2-$k-twin.txt" "$run/floor-$2-$k.txt")
    awk -v f="$F" 'BEGIN {exit !(f > 0)}' && break
  done
  flo=$tp; kk=$k
  for f in 2 3; do ytwin "${2}p$((f * k))" "$3" $((f * k)) ${4:-}; flo=$flo,$tp; done
  expect "floor   $2: MOSE's cfl + $k, $((2 * k)), $((3 * k)) ulps reach a resolved output (F = $F of the first)" \
    awk -v f="$F" 'BEGIN {exit !(f > 0)}'
}
yfloor "$ya" across-r1 250
judge "same    across r2" twin "$ya" "$yb" 10 --floor "$flo" --pop --roundoff "$LIST" --leg across
expect "near    across r2 ~ r1: OUTPUT/, [MI2-report] and the balances under the floor of r1 and its three twins" \
  python3 "$M2/rank_compare.py" "$ya" "$yb" 10 --floor "$flo" --expect "$WANT" --roundoff "$LIST" --leg across
# --- across restarts: 125 steps, then 125 from their files, on 1 then 1, 2 then 1, 1 then 2 ranks -----------------
# (1 then 1 is the run in one go byte for byte; the other two against it under its floor)
for x in 1:1 2:1 1:2; do
  IFS=: read -r ra rb <<< "$x"
  d=$(ydeck across-restart-$ra-$rb); build "$d" 2.0 125; rm -f "$d"/INPUT/gas-ranks-*.map; go "$d" "$ra"
  key "$d" MOSE-Parameters newrun false
  go "$d" "$rb" run2.log
  expect "restart : across, IGLOO reads its population back ($ra then $rb ranks)" \
    grep -q 'IGLOO restarts with its population from' "$d/run2.log"
done
z=$run/across-restart-1-1
allsame() {  # allsame <a> <b>: the same files in both OUTPUT/, at least one, each byte for byte
  local f; [ -n "$(ls "$1/OUTPUT")" ] && [ "$(ls "$1/OUTPUT")" = "$(ls "$2/OUTPUT")" ] || return 1
  for f in $(ls "$1/OUTPUT"); do cmp -s "$1/OUTPUT/$f" "$2/OUTPUT/$f" || return 1; done
}
expect "restart : across, 1 then 1 rank = the run in one go: every file of OUTPUT/ byte for byte" allsame "$z" "$ya"
yfloor "$z" across-restart-1-1 125 restart
for x in 2-1 1-2; do
  d=$run/across-restart-$x
  judge "same    across restart $x" twin "$z" "$d" 10 --floor "$flo" --log run2.log --pop --roundoff "$LIST" \
    --leg across-restart
  expect "near    across restart $x ~ 1-1: OUTPUT/, the first run's [MI2-report] and balances under their floor" \
    python3 "$M2/rank_compare.py" "$z" "$d" 10 --floor "$flo" --expect "$WANT" --roundoff "$LIST" --leg across-restart
done
fi
# --- curve: the across deck at gas order 2, the faces y = const of its blocks curved along x ------------------------
# (make_blocks.py wave ... j: every node's y moved by 0.3 dy sin(0.6 i); the face between the ranks meets the inlet
# and the outlet, where IGLOO places ghost nodes at its ends from the partner block); one rank, three twins, 2 ranks
if on curve; then
ycurve() {  # ycurve <dir>: the across deck made the curve leg (gas order 2, the faces curved)
  key "$1" IGLOO-Numerics gas-order 2
  python3 "$M2/make_blocks.py" wave "$1" 0.3 0.6 j > /dev/null || ko "$(basename "$1"): the faces could not be curved"
}
one=$(ydeck curve-r1); build "$one" 2.0 250; rm -f "$one"/INPUT/gas-ranks-*.map; ycurve "$one"; go "$one" 1
judge "slip    curve r1" slip "$one"
F=0
for k in 1 16 256; do
  tp=$(ydeck curve-r1p$k); build "$tp" 2.0 250 $k; rm -f "$tp"/INPUT/gas-ranks-*.map; ycurve "$tp"; go "$tp" 1
  python3 -B "$INJ" twin "$one" "$tp" --measure --pop > "$run/floor-curve-$k-twin.txt" 2>&1
  python3 "$M2/rank_compare.py" "$one" "$tp" 0 --measure > "$run/floor-curve-$k.txt"
  F=$(awk '/^\[measure\]/ {a = $3} /^worst/ {b = $2} END {print (a + 0 > b + 0 ? a + 0 : b + 0)}' \
        "$run/floor-curve-$k-twin.txt" "$run/floor-curve-$k.txt")
  awk -v f="$F" 'BEGIN {exit !(f > 0)}' && break
done
flo=$tp
for f in 2 3; do
  tp=$(ydeck curve-r1p$((f * k))); build "$tp" 2.0 250 $((f * k)); rm -f "$tp"/INPUT/gas-ranks-*.map; ycurve "$tp"
  go "$tp" 1; flo=$flo,$tp
done
expect "floor   curve: MOSE's cfl + $k, $((2 * k)), $((3 * k)) ulps reach a resolved output (F = $F of the first)" \
  awk -v f="$F" 'BEGIN {exit !(f > 0)}'
d=$(ydeck curve-r2); build "$d" 2.0 250; rm -f "$d"/INPUT/gas-ranks-*.map; ycurve "$d"; go "$d" 2
expect "rank    curve r2: MOSE's partition over 2 ranks" grep -q 'MPI partition: 2 blocks over 2 ranks' "$d/run.log"
judge "slip    curve r2" slip "$d"
expect "handed  curve r2: IGLOO in block mode, no parcel handed over (no hand-over line): each stays on its side of the \
curved face" eval "grep -qF ' [IGLOO] block mode: 2 blocks on 2 ranks' '$d/run.log' && ! grep -qF '$HANDED' '$d/run.log'"
judge "same    curve r2" twin "$one" "$d" 10 --floor "$flo" --pop --roundoff "$LIST" --leg curve
expect "near    curve r2 ~ r1: OUTPUT/, [MI2-report] and the balances under the floor of r1 and its three twins" \
  python3 "$M2/rank_compare.py" "$one" "$d" 10 --floor "$flo" --expect "$WANT" --roundoff "$LIST" --leg curve
fi
# the train on the two blocks (kV 1, 500 steps): igloo-injection's claims, the IDs in site order over both blocks' sites
if on atrain; then
for r in 1 2; do
  d=$(ydeck across-train-r$r); build "$d" 1.0 500; rm -f "$d"/INPUT/gas-ranks-*.map; go "$d" $r
  [ $r = 2 ] && expect "rank    atrain r2: MOSE's partition over 2 ranks, IGLOO's 2 blocks on 2 ranks" eval \
    "grep -q 'MPI partition: 2 blocks over 2 ranks' '$d/run.log' && grep -qF ' [IGLOO] block mode: 2 blocks on 2 ranks' '$d/run.log'"
  judge "train   across r$r" train "$d"
done
fi
finish
