#!/bin/bash
# check.sh <run-dir> <exe>
# A time-accurate IGLOO releases parcels at its inlet faces (injection.py holds the claims): igloo-exchange's box made
# a channel by injection.py deck, the gas of constant cp, mu and k (shared.py perfect-gas) uniform at 150 m/s along x,
# a 403 inlet of that mass flux on face 1 and a 400 outlet on face 2; IGLOO's phase a 401 inlet on face 1 (kV = kT = 1:
# no exchange, the gas stays uniform) and a 400 outlet on face 2: 20 sites, one pinned point each; the population starts
# empty; MOSE's RK3 step binds. 1 thread (run.sh).
#   train   : 500 steps, parcels-per-cell 2: each site's release times are the rule's on the run's clock (cadence
#             tau/(N+1), tau the chord ahead of the point over the parcel's speed; the own-born count), each parcel the
#             site's inflow krho (g + G) A since its last release, the IDs in site order, each row's state; the exits
#             at the outlet; every step, released + pending = the inflow and in flight = released - exited (the
#             coupling report's igloo-injected and igloo-parcels lines against the records); the gas uniform; the
#             population, read by igloo-outputs' reader at its own layout, holds the snapshot's parcels
#   restart : 250 steps, then 250 more from their files (newrun = false), against train: the gas field, the population
#             (with the sites' state), the exit and release records byte for byte, the report lines of the same
#             steps; the first step after the restart releases nothing (a parcel released there would take the
#             face velocity of the restored gas, not of the step before)
#   slip    : kV = 2, 250 steps: the books of every step, the run ends
#   zero    : parcels-per-cell 0, 20 steps: no sites (igloo-injected zero at every step, no notice), nothing in
#             flight, no release record, nothing after the population's slots; OUTPUT/ the bytes of the same deck with IGLOO's
#             inlet records made walls (no output of a time-accurate IGLOO reads a boundary code without parcels)
#   refuse  : the key absent: the set-up stops with IGLOO's message, before any step
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
NOTICE=' IGLOO: time-accurate injection: 20 sites, 20 points, parcels-per-cell = 2'
NEEDS='IGLOO: [IGLOO-Numerics] time-accurate = true with inlet faces needs [IGLOO-BC] parcels-per-cell (0 = no injection)'

# key <dir> <section> <key> <value>: one key of a section of input.ini, replaced or added
key() {
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  awk -v s="[$2]" -v k="$3" '/^\[/ {in_s = ($0 == s)} in_s && $1 == k {n++} END {exit n != 1}' "$1/input.ini" ||
    ko "$(basename "$1"): [$2] $3 could not be set"
}
# judge <label> <mode> <args>...: injection.py's lines counted; a check that does not run is a failure
judge() {
  local out; out=$(python3 -B "$here/injection.py" "${@:2}" 2>&1)
  echo "$out" | grep -E '^(PASS|FAIL)' | sed "s/^\(PASS\|FAIL\) */\1  $1: /"; echo "$out" | grep '^      '
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  echo "$out" | grep -q '^== ' || ko "$1: the check did not finish: $(echo "$out" | tail -1)"
}
# outputs <label> <mode> <args>...: igloo-outputs' outputs.py, its lines counted as judge's
outputs() {
  local out; out=$(python3 -B "$cases/igloo-outputs/outputs.py" "${@:2}" 2>&1)
  echo "$out" | grep -E '^(PASS|FAIL)' | sed "s/^\(PASS\|FAIL\) */\1  $1: /"
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  echo "$out" | grep -q '^== ' || ko "$1: the check did not finish: $(echo "$out" | tail -1)"
}
go() { runin "$1"; expect "$(basename "$1"): the run ends" ended "$1/run.log"; }
# again <dir> <log>: the run of <dir> once more, on its OUTPUT/
again() {
  (cd "$1" && ulimit -s unlimited && KMP_STACKSIZE=100M timeout 300 "$exe" > "$2" 2>&1)
  expect "$(basename "$1"): the run of $2 ends" ended "$1/$2"
}
refused() {  # refused <dir> <message> <label>
  RUN_TIMEOUT=300 runin "$1"; local rc=$?
  expect "$3 (exit $rc)" eval "[ $rc != 0 ] && grep -qF -- '$2' '$1/run.log' && ! grep -q 'GAME OVER' '$1/run.log'"
}
# deck <name>: igloo-exchange's box with this case's input.ini, its population removed
deck() {
  local d; d=$(variant "$1" "$cases/igloo-exchange")
  cp -p "$here/input.ini" "$d/input.ini"; rm -f "$d/INPUT/part-population.txt"
  echo "$d"
}
# build <dir>: the gas tables of constant cp (1044 J/(kg K), mu and k of 400 K), then the channel (after the keys:
# injection.py reads [igloo-injection])
build() {
  python3 -B "$cases/shared-step/shared.py" perfect-gas "$1" 1044 400 || ko "$(basename "$1"): the gas could not be set"
  python3 -B "$here/injection.py" deck "$1" > "$1/deck.log" 2>&1 ||
    ko "$(basename "$1"): the deck could not be set: $(tail -1 "$1/deck.log")"
}

# --- train ----------------------------------------------------------------------------------------------------------
one=$(deck train); build "$one"; go "$one"
expect "train: IGLOO's notice of its sites, once" eval "[ \"\$(grep -cF -- '$NOTICE' '$one/run.log')\" = 1 ]"
judge train train "$one"
judge train version "$one/OUTPUT/part-population.bin" sites
outputs train snapshot "$one" OUTPUT/part-snapshot-A.bin OUTPUT/part-population.bin 500

# --- restart --------------------------------------------------------------------------------------------------------
two=$(deck restart); key "$two" HYDRA-Parameters N-coupling 250; build "$two"; go "$two"
cp -p "$two/OUTPUT/part-population.bin" "$two/population-250" 2>/dev/null
judge restart version "$two/population-250" sites
key "$two" MOSE-Parameters newrun false
again "$two" run2.log
expect "restart: IGLOO reads its population back" grep -q 'IGLOO restarts with its population from' "$two/run2.log"
judge restart same "$one" "$two" gas-field.tec part-population.bin part-outloc-A.bin part-injection-A.bin
judge restart continued "$one" "$two"

# --- slip -----------------------------------------------------------------------------------------------------------
d=$(deck slip); key "$d" HYDRA-Parameters N-coupling 250; key "$d" igloo-injection kV 2.0; build "$d"; go "$d"
judge slip slip "$d"

# --- zero -----------------------------------------------------------------------------------------------------------
d=$(deck zero); key "$d" HYDRA-Parameters N-coupling 20; key "$d" IGLOO-BC parcels-per-cell 0; build "$d"; go "$d"
expect "zero: no notice of sites" eval "! grep -qF -- ' IGLOO: time-accurate injection:' '$d/run.log'"
judge zero zero "$d"
judge zero version "$d/OUTPUT/part-population.bin" plain
w=$(deck zero-walls); key "$w" HYDRA-Parameters N-coupling 20; key "$w" IGLOO-BC parcels-per-cell 0; build "$w"
python3 -B "$here/injection.py" walls "$w" > "$w/walls.log" 2>&1 || ko "zero-walls: the walls could not be set"
go "$w"
judge zero same-tree "$d" "$w"

# --- refuse ---------------------------------------------------------------------------------------------------------
d=$(deck refuse); key "$d" HYDRA-Parameters N-coupling 5; build "$d"
awk '!/^parcels-per-cell *=/' "$d/input.ini" > "$d/ini" && mv "$d/ini" "$d/input.ini"
refused "$d" "$NEEDS" "refuse: a time-accurate IGLOO with inlet faces and no [IGLOO-BC] parcels-per-cell"
expect "refuse: before any step" eval "! grep -q 'MI2-report\] cycle' '$d/run.log'"

finish
