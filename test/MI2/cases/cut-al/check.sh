#!/bin/bash
# check.sh <run-dir> <exe>
# hydra-MI2 with IGLOO and ICE on a cut-overlap mesh: igloo-al's aluminium burns in IGLOO and its alumina is born in
# ICE (phase partE), on igloo-al's box (Block2, the same mesh), periodic in x, around an interior owner (Block1:
# cut-ice/momentum's mesh and boundary files, 45 cut cells, 30 of them merged in pairs, 55 retired). Two streams, each
# born at the open centroid of a cell that holds a merged pair: (5,10), whole, and (15,12), cut (the drops burn
# there; from the second sweep the residue of (15,12) drifts into the owner, an entry IGLOO's counters count). IGLOO
# runs at gas-order 1 and holds a pair's rates at its holder; the coupler hands ICE IGLOO's generated mass there per
# unit volume of the pair. One thread:
#   igloo-al/check.py on the run as it is (K0-K6, its tolerances: the generated mass in ICE's field, the gas's
#     species, momentum, energy, number and the hand-off, ICE's field counted once over the cut cells: mi2check);
#   check.py: the set-up counts 45 cut cells (30 in pairs), 55 retired over the box (1e-12); each stream is born in
#     the holder of a merged pair; 0.12 of ICE's alumina at least lies in merged pairs (IGLOO's mollifier spreads what
#     the drops generate over the cells around them); gas-order = 1; IGLOO's cut-overlap counters lose no parcel at a
#     106 facelet.
#   guard: one stream of 1e-3 kg/s in the cut cell (16,11), the other member of merged pair 12, whose holder (15,11) is
#     open by 0.9 % of the pair; two coupling steps of 5 MOSE iterations, the second under the first sweep's sources.
#     The reaction guard weighs the steam the burning consumes at the holder against what the pair holds (V_pair): the
#     run ends, the guard scales nothing (the burning takes 1.1 % of the pair's steam per stage: 1/(1 - 0.178)/113,
#     from the shortage below) and IGLOO hands the gas mass.
# On the parent of the commit that couples IGLOO here the run stops at the set-up (the refusal of IGLOO on a cut
# mesh). With the coupler's every-cell loops for IGLOO the generated mass is handed per unit volume of the holder
# alone (the open volume of a cut holder), not of the pair: each pair holds V_pair / V_holder times its alumina (1.0008
# to 113 here, most of the excess in the pair whose holder is open by 0.9 %), ICE's field 5.33 times the generated
# mass (K1, K6), and the momentum and energy books do not close (K3, K4); and the guard weighs what the holder's open
# volume holds, 1/113 of the pair's: the guard leg stops, the cell lacking 0.178 of its steam.
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export OMP_NUM_THREADS=1

# judge <script> <dirs...>: a check.py's lines counted; a check that does not run is a failure
judge() {
  local out rc; out=$(python3 -B "$@" 2>&1); rc=$?; echo "$out" | grep -v '^=='
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  if [ $rc != 0 ] && [ "$(echo "$out" | grep -c '^FAIL')" = 0 ]; then ko "$1 did not run (exit $rc)"; fi
}

c=$(variant cut-al "$here"); runin "$c"; expect "cut-al: the run ends (exit $?)" ended "$c/run.log"
judge "$cases/igloo-al/check.py" "$c"
judge "$here/check.py" "$c"

g=$(variant guard "$here")
sed -i -e 's/^x     = .*/x     = 0.07776/' -e 's/^y     = .*/y     = 0.05265/' -e 's/^mdot  = .*/mdot  = 1.0e-3/' \
  -e 's/^N-coupling    = .*/N-coupling    = 2 1/' -e 's/^MOSE-iter     = .*/MOSE-iter     = 5 0/' "$g/input.ini"
runin "$g"; rc=$?
expect "guard: the run ends (exit $rc), no cell short of steam" \
  eval "ended $g/run.log && ! grep -q 'a cell lacked' $g/run.log"
expect "guard: the reaction guard scales nothing" eval "! grep -q 'the reaction guard scaled' $g/run.log"
expect "guard: IGLOO hands the gas mass under the guard (an igloo-to-gas line with a mass rate)" \
  eval "awk '/MI2-report\] igloo-to-gas/ && \$NF+0 != 0 {n++} END {exit !(n > 0)}' $g/run.log"
finish
