#!/bin/bash
# check.sh <run-dir> <exe>
# hydra-MI2's law channel with an IGLOO end on a cut-overlap mesh: cut-al's deck with ch-gas-igloo's channel, the
# steam of the gas absorbed by IGLOO's parcels as alumina (cond = gas:H2O IGLOO:AL2O3(L) constant rate=1e-3). The
# streams are born in three whole cells of merged pairs: (5,10) and (16,7) hold their pairs, (16,12)'s pair is held
# by the cut cell (15,12). The coupler offers a pair's steam at its holder, IGLOO holds what its parcels absorb in
# either member there as the pair's, and the coupler books it per unit volume of the pair. Every parcel's path stays in
# the cell it is born in (the residue drifts with the gas by 3.4 mm at most, toward the owner in x, 1.8 mm in y; each
# stream starts at mid-height, 4 to 4.5 mm from the cell's face toward the owner), so each pair's offer is taken by
# the same parcels every sweep. One thread, two decks: this one without its channel (in igloo-al/, the base
# ch-gas-igloo/check.py compares with) and this one (in cut-ch/):
#   ch-gas-igloo/check.py on the run as it is (A0-A5: the lag, steady absorption, the gas's H2O against the books,
#     the closed-domain balances, IGLOO's own count against the books);
#   check.py: the set-up counts; the streams' cells and their pairs (one held by a cut cell); the books against
#     IGLOO's count, block by block (moved + short = channel-igloo, 1e-12); IGLOO absorbs R times the pairs' volume
#     (1e-3); the residues end every sweep in the cell their stream is born in, and IGLOO's counters count no entry
#     into the owner and no parcel lost at a 106 facelet.
# A path that leaves its pair takes the offers of the cells it crosses, each share a sweep late (IGLOO shares a
# cell's offer by what its parcels held there the sweep before): cut-al's stream at (15,12), whose residue drifts into
# the owner's cell (1,12,6) from the second sweep, absorbs 0.95 to 1.09 times the two cells' offers, unsteadily; the
# paths here stay in one cell, which ch-gas-igloo's A2 (steady, 1e-5) needs.
# channel-igloo is IGLOO's sweep summed as exchange_rate returns it, before any volume (Law_After_IGLOO); moved sums
# the books, which divide it by a cell's volume and multiply back by the volume the cell stands for (Report_Channels).
# On the parent of the commit that couples IGLOO here the run stops at the set-up (the refusal of IGLOO on a cut mesh).
# With the coupler's every-cell loops for IGLOO the books divide by the holder's own volume (the open volume of a cut
# holder), not the pair's: moved is the group factor V_pair / V_holder times IGLOO's count.
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export OMP_NUM_THREADS=1

# judge <script> <dirs...>: a check.py's lines counted; a check that does not run is a failure
judge() {
  local out rc; out=$(python3 -B "$@" 2>&1); rc=$?; echo "$out" | grep -v '^=='
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  if [ $rc != 0 ] && [ "$(echo "$out" | grep -c '^FAIL')" = 0 ]; then ko "$1 did not run (exit $rc)"; fi
}

b=$(variant igloo-al "$here"); sed -i '/^\[MI2-Channels\]/,$d' "$b/input.ini"
runin "$b"; expect "the base (no channel): the run ends (exit $?)" ended "$b/run.log"
c=$(variant cut-ch "$here"); runin "$c"; expect "cut-ch: the run ends (exit $?)" ended "$c/run.log"
judge "$cases/ch-gas-igloo/check.py" "$c"
judge "$here/check.py" "$c"
finish
