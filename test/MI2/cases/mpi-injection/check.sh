#!/bin/bash
# check.sh <run-dir> <exe>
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
#  rank    : the runs on 2 and 4 ranks say so (MOSE's partition line and the map it read);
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
#            250 steps: the inlet face on both ranks (10 records each). injection.py slip on each; no parcel handed
#            over; at every step the inflow handed IGLOO, its record count and IGLOO's released and pending mass equal
#            one rank's as text, each on its own line (a sum over the ranks replaced by one rank's own value is red
#            there); the clock; the records and the population by ID (injection.py by-id); OUTPUT/ byte for byte but
#            the files in slot order; the report but igloo-parcels as text. Bit for bit by construction: each parcel
#            stays in its site's row, so no cell's deposits are summed across ranks. Then the train (kV 1, 500 steps)
#            on 1 and 2 ranks: injection.py train on each (the IDs in site order over the sites of both blocks).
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
# the keys), the maps; MOSE's cfl raised by ulps (called in this shell: its failures are counted)
build() {
  key "$1" igloo-injection kV "$2"; key "$1" HYDRA-Parameters N-coupling "$3"
  python3 -B "$cases/shared-step/shared.py" perfect-gas "$1" 1044 400 > /dev/null || ko "$(basename "$1"): the gas could not be set"
  python3 -B "$INJ" deck "$1" > "$1/deck.log" 2>&1 ||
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
# --- slip: kV = 2, the face state MOSE hands moves with the gas ------------------------------------------------------
layouts slip 2.0 250 slip
# --- zero: no parcel at all, on 1 and 2 ranks ---------------------------------------------------------------------
for r in 1 2; do
  d=$(deck zero-r$r); build "$d" 1.0 20; key "$d" IGLOO-BC parcels-per-cell 0; go "$d" $r
  judge "zero    r$r" zero "$d"
done
judge "zero    r2 = r1" same-tree "$run/zero-r1" "$run/zero-r2"
zreport() { grep '^ \[MI2-report\]' "$1/run.log"; }
expect "zero    r2 = r1: the report's lines equal as text" \
  eval "[ -n \"\$(zreport '$run/zero-r1')\" ] && cmp -s <(zreport '$run/zero-r1') <(zreport '$run/zero-r2')"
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
clock() { grep '^ \[MI2-report\] cycle ' "$1/run.log"; }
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
same_inlet "inject  across r2 = r1: the released and the pending mass (igloo-injected) at every step" igloo-injected
expect "clock   across r2 = r1: the report's step lines equal as text" cmp -s <(clock "$ya") <(clock "$yb")
judge "by-id   across r2" by-id "$ya" "$yb"
# the files in slot order (the population, the snapshot) aside, OUTPUT/ byte for byte; the report but IGLOO's parcel
# totals (summed on each rank, then over the ranks) as text
yfiles() { (cd "$1/OUTPUT" && ls | grep -vE '^part-(population\.bin|snapshot-.*)$'); }
ysame() {  # ysame <a> <b>: the same files (yfiles), each byte for byte, at least one
  local f; [ -n "$(yfiles "$1")" ] && [ "$(yfiles "$1")" = "$(yfiles "$2")" ] || return 1
  for f in $(yfiles "$1"); do cmp -s "$1/OUTPUT/$f" "$2/OUTPUT/$f" || return 1; done
}
expect "files   across r2 = r1: OUTPUT/ byte for byte ($(yfiles "$ya" | wc -l) files; the population and the snapshot by ID)" \
  ysame "$ya" "$yb"
yreport() { grep '^ \[MI2-report\] ' "$1/run.log" | grep -v '^ \[MI2-report\] igloo-parcels '; }
expect "report  across r2 = r1: every [MI2-report] line but igloo-parcels equal as text" \
  eval "[ -n \"\$(yreport '$ya')\" ] && cmp -s <(yreport '$ya') <(yreport '$yb')"
# the train on the two blocks (kV 1, 500 steps): igloo-injection's claims, the IDs in site order over both blocks' sites
for r in 1 2; do
  d=$(ydeck across-train-r$r); build "$d" 1.0 500; rm -f "$d"/INPUT/gas-ranks-*.map; go "$d" $r
  judge "train   across r$r" train "$d"
done
finish
