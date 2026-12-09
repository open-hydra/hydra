#!/bin/bash
# check.sh <run-dir> <exe>
# hydra-MI2 with IGLOO on a cut-overlap mesh: igloo-evap's water drops evaporate into the N2 of cut-gas's box (Block1
# owns the overlap; Block2's rows 1-3 retired, its row 4 cut at y = 0.06, open by 0.4, and merged with row 5), closed
# by symmetry planes. IGLOO tracks its parcels at gas-order 1 (its scheme on a cut mesh; gas-order 2 there is IGLOO's
# refusal) and holds a merged pair's rates at its holder; the coupler reads them over the cells it counts. Four
# streams: y = 0.03 (Block1), 0.05 (Block1, inside the overlap), 0.061 (Block2's cut row: the holder of a pair) and
# 0.08 (Block2). The first cycle is one coupling step without a MOSE iteration: IGLOO's first sweep on the initial
# gas; then igloo-evap's cycle (20 steps of 50 MOSE iterations, one sweep each). The twin: igloo-evap's one-block case
# with the run's input.ini. One thread:
#   igloo-evap/check.py on the run as it is (E0-E3, its tolerances: the drops give up what is injected, the gas gains
#     it as H2O, closed-domain balance 1e-6, the energy books);
#   check.py: the first sweep's sources and the gas energy at the start equal the twin's (1e-12); the set-up counts
#     20 cut cells (20 in pairs), 60 retired over the box (1e-12); gas-order = 1; IGLOO's cut-overlap counters lose no
#     parcel at a 106 facelet.
# On the parent of the commit that couples IGLOO here the run stops at the set-up (the refusal of IGLOO on a cut
# mesh). With the coupler's every-cell loops for IGLOO the run is the same: IGLOO holds a pair's rates at its holder
# and none at the other member or at a retired cell, so the every-cell sums are the cut sums (no RED here; cut-al
# carries it, IGLOO's generated mass handed to ICE).
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export OMP_NUM_THREADS=1

# judge <script> <dirs...>: a check.py's lines counted; a check that does not run is a failure
judge() {
  local out rc; out=$(python3 -B "$@" 2>&1); rc=$?; echo "$out" | grep -v '^=='
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  if [ $rc != 0 ] && [ "$(echo "$out" | grep -c '^FAIL')" = 0 ]; then ko "$1 did not run (exit $rc)"; fi
}

c=$(variant cut-evap "$here"); runin "$c"; expect "cut-evap: the run ends (exit $?)" ended "$c/run.log"
t=$(variant twin "$cases/igloo-evap"); cp -p "$here/input.ini" "$t/input.ini"
runin "$t"; expect "twin: the run ends (exit $?)" ended "$t/run.log"
judge "$cases/igloo-evap/check.py" "$c"
judge "$here/check.py" "$c" "$t"
finish
