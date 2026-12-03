#!/bin/bash
# check.sh <run-dir> <exe>
# The reaction guard (MI2_Coupling): it compares rates [kg/s], never a rate with a mass, and where a consumed species
# runs short it scales the whole reaction down, and stops the run above [MI2-Coupling] shortage-limit.
#   consume: igloo-two-materials with its graphite burning into CO2 21, N2 -20 (20 kg of N2 consumed per kg burnt; the
#            reaction still sums to 1). The N2 sink empties no cell within a step: no scaling, and every species row of
#            the mass balance closes to 1e-11. A guard that compares kg/s with kg scales it and the N2 balance is off
#            by O(1).
#   control: CO2 -1, N2 2 in a gas without CO2 (at the floor): the cell lacks all the CO2 the reaction needs, and the
#            run stops (shortage-limit 0.01).
#   accept:  the control with shortage-limit = 1: the run ends, the reaction scaled to nothing (the gas gains no N2
#            made from CO2 it did not hold: in the books, species 3 of CO2 H2O N2 O2 asked for, not gained), the
#            warning once at the end.
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"

# burns <dir> <nu CO2> <nu N2>: the gas species of the graphite's reaction
burns() {
  sed -i -e "s/^  gas CO2 .*/  gas CO2 $2/" -e "s/^  gas O2 .*/  gas N2 $3/" "$1/INPUT/part-coupling.txt"
  grep -q "^  gas CO2 $2\$" "$1/INPUT/part-coupling.txt" && grep -q "^  gas N2 $3\$" "$1/INPUT/part-coupling.txt" ||
    ko "could not write the reaction of the graphite in $1"
}
worst() {  # the largest rel. error of the species rows of the run's mass balance (index name handed gained rel.err)
  awk '/^ Mass \[kg\]/{p=1; next} p && NF == 5 && $1 ~ /^[0-9]+$/ {if ($5 + 0 > m) m = $5 + 0}
       p && NF == 0 {p=0} END {printf "%.3e", m}' "$1"
}

d=$(variant consume "$cases/igloo-two-materials"); burns "$d" 2.1000000000e+01 -2.0000000000e+01
runin "$d"; rc=$?; n=$(grep -c 'reaction guard' "$d/run.log"); e=$(worst "$d/run.log")
echo "      consume: exit $rc, $n reaction-guard lines, worst species rel.err $e"
expect "consume: the run ends" ended "$d/run.log"
expect "consume: no scaling of a sink far below the cell-emptying rate" [ "$n" = 0 ]
expect "consume: every species row of the mass balance closes (<= 1e-11)" python3 -c "import sys; sys.exit(float('$e') > 1e-11)"

d=$(variant control "$cases/igloo-two-materials"); burns "$d" -1.0000000000e+00 2.0000000000e+00
runin "$d"; rc=$?
echo "      control: exit $rc: $(grep -m1 'lacked' "$d/run.log" | cut -c1-110)"
expect "control: the run stops on the shortage" [ "$rc" != 0 ]
expect "control: it says the cell lacked all of it" grep -q 'a cell lacked  1.000E+00 of a gas species' "$d/run.log"

d=$(variant accept "$cases/igloo-two-materials"); burns "$d" -1.0000000000e+00 2.0000000000e+00
sed -i 's/^\[MI2-Coupling\]$/[MI2-Coupling]\nshortage-limit = 1/' "$d/input.ini"
grep -q '^shortage-limit = 1$' "$d/input.ini" || ko "could not set shortage-limit in $d"
runin "$d"; rc=$?; n=$(grep -c 'reaction guard' "$d/run.log")
echo "      accept: exit $rc, $n reaction-guard lines"
expect "accept: the run ends" ended "$d/run.log"
expect "accept: the warning is printed once" [ "$n" = 1 ]
expect "accept: no N2 made from CO2 the gas did not hold (species 3: gained below 1e-9 of what the burning asked)" \
  awk '/^ Mass \[kg\]/{p=1; next} p && $1 == 3 {r = $4 + 0; a = $3 + 0; exit !(a > 0 && (r < 0 ? -r : r) < 1e-9*a)}' \
  "$d/run.log"
finish
