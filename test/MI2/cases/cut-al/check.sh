#!/bin/bash
# check.sh <run-dir> <exe>
# hydra-MI2 with IGLOO and ICE on a cut-overlap mesh: igloo-al's aluminium burns in IGLOO and its alumina is born in
# ICE (phase partE), on igloo-al's box, periodic in x and y (Block2, the same mesh), around an interior owner (Block1,
# cut-ice/momentum's mesh: 45 cut cells, 30 of them merged in pairs, 55 retired). Two streams, each born in a whole
# cell of Block2 merged with a cut cell: (5,10) holds its pair, (16,12) is the other member of the pair (15,12)
# holds. IGLOO runs at gas-order 1 and holds a pair's rates at its holder; the coupler hands ICE IGLOO's generated
# mass there per unit volume of the pair. One thread:
#   igloo-al/check.py on the run as it is (K0-K6, its tolerances: the generated mass in ICE's field, the gas's
#     species, momentum, energy, number and the hand-off, ICE's field counted once over the cut cells: mi2check);
#   check.py: the set-up counts 45 cut cells (30 in pairs), 55 retired over the box (1e-12); each stream is born in a
#     member of a merged pair; 0.12 of ICE's alumina at least lies in merged pairs (IGLOO's mollifier spreads what the
#     drops generate over the cells around them: 0.238 measured); gas-order = 1; IGLOO's cut-overlap counters lose no
#     parcel at a 106 facelet.
# On the parent of the commit that couples IGLOO here the run stops at the set-up (the refusal of IGLOO on a cut
# mesh). With the coupler's every-cell loops for IGLOO the generated mass is handed per unit volume of the holder
# alone (the open volume of a cut holder), not of the pair: each pair holds V_pair / V_holder times its alumina (1.0008
# to 113 here, most of the excess in the pair whose holder is open by 0.9 %), ICE's field 5.33 times the generated
# mass (K1, K6), and the momentum and energy books do not close (K3, K4).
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
finish
