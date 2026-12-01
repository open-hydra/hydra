#!/bin/bash
# check.sh <run-dir> <exe>
# What hydra-MI2 refuses on a cut-overlap mesh (decks: variants of cut-gas). Each deck must stop at set-up with its
# message, a non-zero exit and no iteration:
#   igloo: IGLOO-coupling = sources. This hydra-MI2 couples the gas alone on such a mesh: it stops before IGLOO's set-up reads
#          the mesh (no gas field built for IGLOO).
#   ice:   ICE-iter = 1, ice-exchange's ICE sections (phase = part) and schedule: the same stop, before ICE's set-up
#          (no line of ICE's set-up).
#   both:  IGLOO on the part phase and ICE on eul, a copy of it (phase = eul in the ICE sections): both lines, one stop
#          (exit status 1), before either set-up.
#   Which phase IGLOO and ICE run is known only after their set-up, which these stops precede: no deck shows it.
#   mose-coarse, mose-cycle: [MOSE-Multigrid] levels = 2, a start on the coarse grid (level2-iter = 10) and the cycle
#          (cycle = v, in pseudo-time), the deck without a level-2 boundary file: MOSE's own refusal of grid levels,
#          before it opens that file (no "file not found for grid 2") and before the coupler's grid-level paths (no
#          "MOSE starts on its coarse grids", no "multigrid cycle" line).
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
base=$cases/cut-gas
export OMP_NUM_THREADS=1
E='[ERROR] MI2: a cut-overlap mesh (MOSE holds 105/106 records), and'
MOSE_L='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) need one grid level: [MOSE-Multigrid] levels (or [HYDRA-Multigrid] levels) is 2'

# stops <dir> <rc> <text>: the run stopped with the text, a non-zero exit, before any iteration and without GAME OVER
stops() { [ "$2" != 0 ] && grep -qF -- "$3" "$1/run.log" && ! grep -q -e 'Iter =' -e 'GAME OVER' "$1/run.log"; }

# --- igloo ----------------------------------------------------------------------------------------------------------
d=$(variant igloo "$base"); sed -i '/^MOSE-iter /a IGLOO-coupling = sources' "$d/input.ini"
RUN_TIMEOUT=300 runin "$d"; rc=$?
t="$E IGLOO runs: this hydra-MI2 couples the gas alone on such a mesh. Remove IGLOO-coupling from [HYDRA-Parameters]"
expect "igloo: refused at set-up (exit $rc): \"$t\"" stops "$d" $rc "$t"
expect "igloo: before IGLOO's set-up (no gas field built for IGLOO)" \
  eval "! grep -q 'built gas field for IGLOO' $d/run.log"

# --- ice ------------------------------------------------------------------------------------------------------------
d=$(variant ice "$base")
sed -i -e 's/^N-coupling *=.*/N-coupling    = 1 1/' -e 's/^MOSE-iter *=.*/MOSE-iter     = 0 1\nICE-iter      = 1 0/' \
  "$d/input.ini"
# the material's density and heat capacity come from this case's property table
sed -n '/^\[ICE-Parameters\]/,/^ic-format/p' "$cases/ice-exchange/input.ini" | sed '/^density\|^specific-heat/d' \
  >> "$d/input.ini"
RUN_TIMEOUT=300 runin "$d"; rc=$?
t="$E ICE runs: this hydra-MI2 couples the gas alone on such a mesh. Remove ICE-iter from [HYDRA-Parameters]"
expect "ice: refused at set-up (exit $rc): \"$t\"" stops "$d" $rc "$t"
expect "ice: before ICE's set-up (no line of ICE's set-up)" \
  eval "! grep -q -e '\[ICE\]' -e '\[ICE::' $d/run.log"

# --- both -----------------------------------------------------------------------------------------------------------
# IGLOO on the part phase, ICE on eul (the part phase's files; no phase name may lie inside another),
# ice-igloo-burn's schedule
d=$(variant both "$base")
for f in "$d"/INPUT/part-*; do cp -p "$f" "$d/INPUT/eul-${f##*/part-}"; done
sed -i -e 's/^N-coupling *=.*/N-coupling    = 1 1/' \
  -e 's/^MOSE-iter *=.*/MOSE-iter     = 0 1\nIGLOO-coupling = none sources\nICE-iter      = 1 0/' "$d/input.ini"
sed -n '/^\[ICE-Parameters\]/,/^ic-format/p' "$cases/ice-exchange/input.ini" | sed '/^density\|^specific-heat/d' \
  | sed 's/^phase *= *part$/phase         = eul/' >> "$d/input.ini"
RUN_TIMEOUT=300 runin "$d"; rc=$?
ti="$E IGLOO runs: this hydra-MI2 couples the gas alone on such a mesh. Remove IGLOO-coupling from [HYDRA-Parameters]"
te="$E ICE runs: this hydra-MI2 couples the gas alone on such a mesh. Remove ICE-iter from [HYDRA-Parameters]"
expect "both: refused at set-up (exit $rc), the IGLOO line" stops "$d" $rc "$ti"
expect "both: refused at set-up (exit $rc), the ICE line" stops "$d" $rc "$te"
expect "both: exit status 1" eval "[ $rc = 1 ]"
expect "both: before IGLOO's and ICE's set-up" \
  eval "! grep -q -e 'built gas field for IGLOO' -e '\[ICE\]' -e '\[ICE::' $d/run.log"

# --- mose-coarse, mose-cycle ----------------------------------------------------------------------------------------
for leg in coarse cycle; do
  d=$(variant mose-$leg "$base")
  case $leg in
    coarse) printf '\n[MOSE-Multigrid]\nlevels      = 2\nlevel2-iter = 10\nlevel1-iter = 1000000000\n' >> "$d/input.ini";;
    cycle)  printf '\n[MOSE-Multigrid]\nlevels      = 2\ncycle       = v\nlevel1-iter = 1000000000\n' >> "$d/input.ini"
            # MOSE's cycle runs in pseudo-time only
            sed -i 's/^time-accurate *= *true/time-accurate = false/' "$d/input.ini";;
  esac
  RUN_TIMEOUT=300 runin "$d"; rc=$?
  expect "mose-$leg: MOSE refuses the grid levels at set-up (exit $rc)" stops "$d" $rc "$MOSE_L"
  expect "mose-$leg: before MOSE opens a level-2 boundary file" \
    eval "! grep -q 'Boundary condition file not found for grid' $d/run.log"
  expect "mose-$leg: before the coupler's grid-level paths" \
    eval "! grep -q -e 'MOSE starts on its coarse grids' -e \"MOSE's multigrid cycle\" $d/run.log"
done
finish
