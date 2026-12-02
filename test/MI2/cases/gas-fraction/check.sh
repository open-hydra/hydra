#!/bin/bash
# check.sh <run-dir> <exe>
# What a material reads of the gas around its drops (MI2_Fractions): the mass fraction of its vapour (evaporation) and
# the effective oxidiser mole fraction of its burning (Beckstead), cell by cell, in ICE and in IGLOO; and the setup's
# refusals of a burning model the reaction cannot serve. Every run is a variant of a stock case whose initial gas
# fraction.py rewrites (each cell at its pressure). The books are the closed-domain mass balance of the run log, its
# species in the order of the coupling file.
#   ice-sat   ice-evap, the gas and the drops at 300 K, the gas 1.001 times saturated in H2O at 300 K over the drops'
#             liquid (the Psat column): no drop evaporates, the gas's H2O untouched. A coupler that hands ICE a dry
#             gas evaporates them.
#   ice-half  the same, the gas half saturated: the drops evaporate, less than into the dry gas of ice-dry
#   igloo-sat igloo-evap, the gas at the drops' 320 K, 1.001 times saturated: no drop evaporates (time-end 0.02 s ends
#             the parcels, which stay in the box)
#   igloo-stay igloo-sat without time-end: its parcels drift in the closed box without end, and IGLOO stops the run with
#             the reason once a parcel's records pass 1 GiB (no crash)
#   ice-noox  ice-al, the gas of N2 alone (the H2O of the stock case's half moved to N2): its aluminium burns on
#             0.6 X(H2O) and finds none, so it does not burn: H2 and H2O untouched, no alumina generated
#   igloo-noox the same of igloo-al in IGLOO, its parcels at the gas's 2791 K: an inert carrying parcel that the drag
#             stops short of a cell face ends its segment inside the cell (the solver does not fail)
#   no-ox     igloo-al with the oxidiser line taken out of its coupling file: a Beckstead material in a gas of several
#             species without oxidiser stops the setup
#   direct    ice-igloo-burn with IGLOO's direct reaction A => 2 Ar - N2: combustion = direct consumes nothing, the
#             setup stops
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
fr() { python3 -B "$here/fraction.py" "$@"; }

# row <log> <species index>: 'untouched' or the mass the books say the gas was handed of that species
row() {
  awk -v s="$2" '/closed-domain mass balance/{p=1; next} p && $1 == s {print ($2 == "(untouched;" ? "untouched" : $2); exit}' "$1"
}
short() { sed -i 's/^time-threshold = 5.0e-4$/time-threshold = 1.0e-4/' "$1/input.ini"; }

# --- evaporation in ICE -----------------------------------------------------------------------------------------
Y=$(fr ysat "$cases/ice-evap" 300 101325)
echo "      Y_sat(300 K) of water in N2 at one atmosphere: $Y"
for v in sat:1.001 half:0.5 dry:0; do
  n=${v%%:*}; f=${v#*:}
  d=$(variant ice-$n "$cases/ice-evap"); short "$d"
  fr gas "$d" 300 H2O=$(python3 -c "print($f*$Y)") N2=$(python3 -c "print(1 - $f*$Y)")
  fr part-T "$d" 300
  runin "$d"; eval rc_$n=$?; eval h2o_$n=$(row "$d/run.log" 1)
done
echo "      ICE drops' H2O handed to the gas: saturated $h2o_sat, half $h2o_half, dry $h2o_dry kg"
expect "ice-sat: the run ends" ended "$run/ice-sat/run.log"
expect "ice-sat: no drop evaporates into a saturated gas (H2O untouched)" [ "$h2o_sat" = untouched ]
expect "ice-sat: the setup says the drops see the local H2O" \
  grep -q "ICE material A evaporates into the gas's H2O: the drops see its local mass fraction" "$run/ice-sat/run.log"
expect "ice-half: the drops evaporate, less than into the dry gas" \
  python3 -c "import sys; h, d = float('$h2o_half'), float('$h2o_dry'); sys.exit(not (0 < h < d))"

# --- evaporation in IGLOO ---------------------------------------------------------------------------------------
Y=$(fr ysat "$cases/igloo-evap" 320 101325)
d=$(variant igloo-sat "$cases/igloo-evap")
# a parcel that does not evaporate never leaves the closed box: time-end ends it
sed -i 's/^\[IGLOO-Parameters\]$/[IGLOO-Parameters]\ntime-end = 0.02/' "$d/input.ini"
grep -q '^time-end = 0.02$' "$d/input.ini" || ko "igloo-sat: could not set time-end in $d"
fr gas "$d" 320 H2O=$(python3 -c "print(1.001*$Y)") N2=$(python3 -c "print(1 - 1.001*$Y)")
runin "$d"; h=$(row "$d/run.log" 1)
echo "      IGLOO parcels' H2O handed to the gas, saturated at 320 K: $h"
expect "igloo-sat: the run ends" ended "$d/run.log"
expect "igloo-sat: no parcel evaporates into a saturated gas (H2O untouched)" [ "$h" = untouched ]
d=$(variant igloo-stay "$run/igloo-sat")
sed -i '/^time-end = 0.02$/d' "$d/input.ini"
runin "$d"; rc=$?
expect "igloo-stay: a parcel that never leaves the closed box stops the run with the reason" eval \
  "[ $rc != 0 ] && grep -q 'records in one sweep: it does not leave the domain' '$d/run.log'"

# --- Beckstead without oxidiser ---------------------------------------------------------------------------------
for c in ice igloo; do
  d=$(variant $c-noox "$cases/$c-al")
  fr gas "$d" 2791 N2=1
  runin "$d"; h2=$(row "$d/run.log" 1); h2o=$(row "$d/run.log" 2)
  echo "      $c-noox: H2 $h2, H2O $h2o"
  expect "$c-noox: the run ends" ended "$d/run.log"
  expect "$c-noox: no solver failure" eval "! grep -q 'Run_ODESolver err=' '$d/run.log'"
  expect "$c-noox: without oxidiser the aluminium does not burn (H2 and H2O untouched)" \
    [ "$h2" = untouched -a "$h2o" = untouched ]
done

# --- refusals ---------------------------------------------------------------------------------------------------
d=$(variant no-ox "$cases/igloo-al")
sed -i '/^  oxidiser /d' "$d/INPUT/partL-coupling.txt"
runin "$d"; rc=$?
expect "no-ox: a Beckstead material without oxidiser in a gas of several species stops the setup" eval \
  "[ $rc != 0 ] && grep -q 'burns on Beckstead in a gas of several species and its reaction names no oxidiser' '$d/run.log'"

d=$(variant direct "$cases/ice-igloo-burn")
sed -i 's/^  gas Ar 1.0000000000e+00$/  gas Ar 2.0000000000e+00\n  gas N2 -1.0000000000e+00/' "$d/INPUT/partL-coupling.txt"
grep -q '^  gas N2 -1' "$d/INPUT/partL-coupling.txt" || ko "direct: could not write the reaction in $d"
runin "$d"; rc=$?
expect "direct: combustion = direct with a reaction that consumes a gas species stops the setup" eval \
  "[ $rc != 0 ] && grep -q 'must make one gas species and consume none' '$d/run.log'"
finish
