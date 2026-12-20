#!/bin/bash
# check.sh <run-dir> <exe>
# What the channels of [MI2-Channels] move is the same at both ends. Decks made from ch-gas-igloo, ch-steady and
# ch-gas-ice; books.py holds the claims:
#   absorb-1, absorb-2   gas -> IGLOO as one channel and as two halves: IGLOO reports one total per material and cell,
#                        which the halves share
#   remove-1, remove-2   the same of IGLOO -> ICE
#   frozen               cycles in which IGLOO makes no sweep (IGLOO-coupling = none): what its last sweep moved to and from
#                        ICE stays in force; ICE's mass is what the report says went in and out
#   limit-ice, no-channel  a species the gas does not hold: ICE takes in nothing
#   limit-born, limit-two  time-accurate, a species a reaction makes and the laws ask more of than there is: born in
#                        IGLOO; born and absorbed. The gas loses what the channels report, and serves the absorbed
#                        first; the part it gives of what a channel asks stays in [0, 1]
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# deck <name> <base case> <channel lines> [sed edits of input.ini]: the base with these channels
deck() {
  local d; d=$(variant "$1" "$cases/$2")
  sed -i '/^\[MI2-Channels\]/,$d' "$d/input.ini"
  [ -n "${4:-}" ] && sed -i "$4" "$d/input.ini"
  [ -n "$3" ] && printf '[MI2-Channels]\n%s\n' "$3" >> "$d/input.ini"
  RUN_TIMEOUT=600 runin "$d"
  expect "$1: the run ends" ended "$d/run.log"
}
# cycles <N-coupling> <MOSE-iter> <IGLOO-coupling> <ICE-iter>: the sed edits that set the schedule
cycles() {
  echo "s/^N-coupling *=.*/N-coupling = $1/; s/^MOSE-iter *=.*/MOSE-iter = $2/; s/^IGLOO-coupling *=.*/IGLOO-coupling = $3/; s/^ICE-iter *=.*/ICE-iter = $4/"
}

deck absorb-1 ch-gas-igloo 'a = gas:H2O IGLOO:AL2O3(L) constant rate=1e-3'
deck absorb-2 ch-gas-igloo 'a = gas:H2O IGLOO:AL2O3(L) constant rate=5e-4
b = gas:H2O IGLOO:AL2O3(L) constant rate=5e-4'
deck remove-1 ch-steady 'a = IGLOO:AL2O3(L) ICE:AL2O3(L) constant rate=1e-3 birth-d=3e-6'
deck remove-2 ch-steady 'a = IGLOO:AL2O3(L) ICE:AL2O3(L) constant rate=5e-4 birth-d=3e-6
b = IGLOO:AL2O3(L) ICE:AL2O3(L) constant rate=5e-4 birth-d=3e-6'
# ICE in physical time and a steady gas: they step in separate cycles
deck frozen ch-steady 'x1 = IGLOO:AL2O3(L) ICE:AL2O3(L) constant rate=1e-3 birth-d=3e-6
x2 = ICE:AL2O3(L) IGLOO:AL2O3(L) relaxation k=10' \
     "$(cycles '4 1 4 1' '20 0 20 0' 'sources none sources none' '0 20 0 5'); /^\[ICE-Numerics\]/,/^\[ICE-Physics\]/ s/^time-accurate *=.*/time-accurate = true/"
deck no-channel ch-gas-ice ''
deck limit-ice  ch-gas-ice 'a = gas:H2 ICE:AL2O3(L) constant rate=1 birth-d=3e-6'
deck limit-born ch-gas-igloo 'a = gas:H2 IGLOO:AL2O3(L) constant rate=1 birth-d=3e-6'
deck limit-two  ch-gas-igloo 'a = gas:H2 IGLOO:AL2O3(L) constant rate=1 birth-d=3e-6
b = gas:H2 IGLOO:AL2O3(L) constant rate=3'

python3 -B "$here/books.py" "$run" > "$run/books.out" 2>&1 || true
while IFS= read -r l; do
  case $l in
    PASS*) ok "${l#PASS  }";;
    FAIL*) ko "${l#FAIL  }";;
    Traceback*) ko "books.py: $(tail -1 "$run/books.out")";;
  esac
done < "$run/books.out"
grep -q '^== books:' "$run/books.out" || ko "books.py did not reach its end"
finish
