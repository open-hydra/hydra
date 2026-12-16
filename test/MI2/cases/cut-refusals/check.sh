#!/bin/bash
# check.sh <run-dir> <exe>
# What hydra-MI2 refuses on a cut-overlap mesh (decks: variants of cut-gas, cut-evap and cut-ice). Each deck but
# both must stop at set-up with its message, a non-zero exit and no iteration:
#   igloo-agreement: cut-evap with the open volume of Block2's cut cell (1,4,1) in INPUT/part-cut.txt 1e-9 smaller than
#          in INPUT/gas-cut.txt: the coupler stops after IGLOO's set-up, naming the cell, the pair's two volumes and
#          the files (MOSE and IGLOO must hold the same cut cells, pairs and volumes).
#   igloo-order2: cut-evap with [IGLOO-Numerics] gas-order = 2: IGLOO's own refusal at its set-up (its scheme on a cut
#          mesh is gas-order 1); the coupler adds no line.
#   both:  IGLOO on the part phase and ICE on eul, a copy of it (phase = eul in the ICE sections), one coupling step of
#          each: both read their cut files (their set-up lines), hold MOSE's cut cells (no stop) and step; the run ends.
#          IGLOO's cut-overlap counters lose no parcel at a 106 facelet (every counters line: 0 lost).
#   agreement: cut-ice with the open volume of Block2's cut cell (1,4,1) in INPUT/part-cut.txt 1e-9 smaller than in
#          INPUT/gas-cut.txt: the coupler stops after ICE's set-up, naming the cell, the pair's two volumes and the
#          files (MOSE and ICE must hold the same cut cells, pairs and volumes).
#   ice-levels: cut-ice with [ICE-Multigrid] levels = 2: ICE's own refusal of grid levels, at its set-up.
#   restart: cut-ice run to its end (fields and ICE's hand-off on disk), then restarted (newrun = false in MOSE and
#          ICE, time-threshold 6e-4): as it is, the hand-off is read and the run ends; with MI2_CUT_RETIRED of the
#          hand-off changed (60 -> 59), the restart stops: the hand-off does not match the ICE set-up of this run,
#          its cut-overlap cells (a time-accurate run cannot go on without it).
#   mose-coarse, mose-cycle: [MOSE-Multigrid] levels = 2, a start on the coarse grid (level2-iter = 10) and the cycle
#          (cycle = v, in pseudo-time), the deck without a level-2 boundary file: MOSE's own refusal of grid levels,
#          before it opens that file (no "file not found for grid 2") and before the coupler's grid-level paths (no
#          "MOSE starts on its coarse grids", no "multigrid cycle" line).
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
base=$cases/cut-gas
export OMP_NUM_THREADS=1
MOSE_L='[ERROR] MOSE: boundary codes 105/106 (cut-overlap) need one grid level: [MOSE-Multigrid] levels (or [HYDRA-Multigrid] levels) is 2'

# stops <dir> <rc> <text>: the run stopped with the text, a non-zero exit, before any iteration and without GAME OVER
stops() { [ "$2" != 0 ] && grep -qF -- "$3" "$1/run.log" && ! grep -q -e 'Iter =' -e 'GAME OVER' "$1/run.log"; }

# shrink <cut file>: the open volume of Block2's cut cell (1,4,1) 1e-9 smaller
shrink() {
  python3 - "$1" <<'PY'
import sys
L = open(sys.argv[1]).read().split('\n')
s = next(q for q, l in enumerate(L) if l.startswith('CELLS'))
q = next(q for q in range(s + 1, len(L)) if L[q].split()[:5] == ['2', '1', '4', '1', '1'])
f = L[q][:48], float(L[q][48:72]), L[q][72:]
L[q] = '%s%24.16E%s' % (f[0], f[1] * (1.0 - 1e-9), f[2])
open(sys.argv[1], 'w').write('\n'.join(L))
PY
}
# short <dir>: one coupling step, IGLOO's first sweep only
short() {
  sed -i -e 's/^N-coupling *=.*/N-coupling    = 1/' -e 's/^MOSE-iter *=.*/MOSE-iter     = 0/' \
    -e 's/^IGLOO-coupling *=.*/IGLOO-coupling = sources/' "$1/input.ini"
}
# counters <log>: '<entries> <exits> <located or handed> <lost>' of every IGLOO cut-overlap counters line
C1='\[IGLOO\] cut-overlap: \([0-9]*\) entries into an owner block, \([0-9]*\) exits from it, '
C2='\([0-9]*\) parcels located in a retired cell or handed to H at a 106 facelet, \([0-9]*\) lost at a 106 facelet'
counters() { sed -n "s/.*$C1$C2.*/\1 \2 \3 \4/p" "$1"; }

# --- igloo-agreement ------------------------------------------------------------------------------------------------
d=$(variant igloo-agreement "$cases/cut-evap"); short "$d"; shrink "$d/INPUT/part-cut.txt"
RUN_TIMEOUT=300 runin "$d"; rc=$?
t="[ERROR] MI2: MOSE and IGLOO hold different cut-overlap cells: block 2, cell 1 4 1, volume "
expect "igloo-agreement: refused at set-up (exit $rc): \"$t...\"" stops "$d" $rc "$t"
expect "igloo-agreement: the message names the two cut files" \
  eval "grep -qF '(INPUT/gas-cut.txt, INPUT/part-cut.txt): the phases of one mesh must be cut alike' $d/run.log"

# --- igloo-order2 ---------------------------------------------------------------------------------------------------
d=$(variant igloo-order2 "$cases/cut-evap"); short "$d"; sed -i 's/^gas-order *=.*/gas-order = 2/' "$d/input.ini"
RUN_TIMEOUT=300 runin "$d"; rc=$?
t='[ERROR] IGLOO: gas-order 2 on a cut-overlap mesh is not supported by this version'
expect "igloo-order2: IGLOO refuses gas-order 2 at its set-up (exit $rc)" stops "$d" $rc "$t"
expect "igloo-order2: no line of the coupler's" eval "! grep -q 'ERROR. MI2' $d/run.log"

# --- agreement ------------------------------------------------------------------------------------------------------
d=$(variant agreement "$cases/cut-ice"); shrink "$d/INPUT/part-cut.txt"
RUN_TIMEOUT=300 runin "$d"; rc=$?
t="[ERROR] MI2: MOSE and ICE hold different cut-overlap cells: block 2, cell 1 4 1, volume "
expect "agreement: refused at set-up (exit $rc): \"$t...\"" stops "$d" $rc "$t"
expect "agreement: the message names the two cut files" \
  eval "grep -qF '(INPUT/gas-cut.txt, INPUT/part-cut.txt): the phases of one mesh must be cut alike' $d/run.log"

# --- ice-levels -----------------------------------------------------------------------------------------------------
d=$(variant ice-levels "$cases/cut-ice"); printf '\n[ICE-Multigrid]\nlevels = 2\n' >> "$d/input.ini"
RUN_TIMEOUT=300 runin "$d"; rc=$?
t='[ERROR] ICE: [ICE-Multigrid] levels = 2 with cut-overlap boundaries (105/106): a cut-overlap mesh runs on one grid level (set levels = 1)'
expect "ice-levels: ICE refuses the grid levels at its set-up (exit $rc)" stops "$d" $rc "$t"

# --- restart --------------------------------------------------------------------------------------------------------
# part1: cut-ice to its end; read, cut: restarted from copies of it, as it is and with MI2_CUT_RETIRED changed
p=$(variant restart-part1 "$cases/cut-ice"); RUN_TIMEOUT=300 runin "$p"; rc=$?
expect "restart: part 1 ends (exit $rc) with ICE's hand-off on disk" \
  eval "ended $p/run.log && grep -q 'DATASETAUXDATA MI2_CUT_RETIRED = ' $p/OUTPUT/part-coupling.tec"
again() {  # again <name>: a copy of part 1 with its OUTPUT/, newrun = false in MOSE and ICE, run to 6e-4 s
  local d=$run/restart-$1; rm -rf "$d"; cp -rp "$p" "$d"
  sed -i -e '/^\[MOSE-Parameters\]/a newrun = false' -e '/^\[ICE-Parameters\]/a newrun = false' \
    -e 's/^time-threshold *=.*/time-threshold = 6.0e-4/' "$d/input.ini"
  echo "$d"
}
go() { (cd "$1" && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited && \
        KMP_STACKSIZE=100M timeout 300 "$exe" > run.log 2>&1); }
READ='ICE restarts with what its last coupling step handed the gas, from OUTPUT/part-coupling.tec'
d=$(again read); go "$d"; rc=$?
expect "restart read: the hand-off is read and the run ends (exit $rc)" \
  eval "[ $rc = 0 ] && ended $d/run.log && grep -qF '$READ' $d/run.log"
d=$(again cut)
sed -i 's/^DATASETAUXDATA MI2_CUT_RETIRED = .*/DATASETAUXDATA MI2_CUT_RETIRED = "0.59000000000000000E+002"/' \
  "$d/OUTPUT/part-coupling.tec"
go "$d"; rc=$?
t="ICE restarts ([ICE-Parameters] newrun = false) and its hand-off cannot be used: OUTPUT/part-coupling.tec does not match the ICE set-up of this run: its cut-overlap cells"
expect "restart cut: stopped (exit $rc): \"$t\"" \
  eval "[ $rc != 0 ] && grep -qF '$t' $d/run.log && ! grep -q 'GAME OVER' $d/run.log && ! grep -qF '$READ' $d/run.log"

# --- both -----------------------------------------------------------------------------------------------------------
# cut-evap's IGLOO on the part phase, ICE on eul (the part phase's files; no phase name may lie inside another),
# ice-igloo-burn's schedule
d=$(variant both "$cases/cut-evap")
for f in "$d"/INPUT/part-*; do cp -p "$f" "$d/INPUT/eul-${f##*/part-}"; done
sed -i -e '/^IGLOO-coupling *=/d' -e 's/^N-coupling *=.*/N-coupling    = 1 1/' \
  -e 's/^MOSE-iter *=.*/MOSE-iter     = 0 1\nIGLOO-coupling = none sources\nICE-iter      = 1 0/' "$d/input.ini"
sed -n '/^\[ICE-Parameters\]/,/^ic-format/p' "$cases/ice-exchange/input.ini" | sed '/^density\|^specific-heat/d' \
  | sed 's/^phase *= *part$/phase         = eul/' >> "$d/input.ini"
RUN_TIMEOUT=300 runin "$d"; rc=$?
expect "both: IGLOO and ICE set up on the cut mesh and the run ends (exit $rc)" ended "$d/run.log"
expect "both: no line of the coupler's refusals" eval "! grep -q 'ERROR. MI2' $d/run.log"
expect "both: ICE reads its cut file (20 cut cells, 20 groups, 60 retired)" \
  grep -qF 'Cut-overlap, INPUT/eul-cut.txt: 20 cut cells, 20 groups, 60 retired cells' "$d/run.log"
tg='[IGLOO] cut-overlap: 1 pair(s), 20 owner facelets (105), 20 cut-block facelets (106), '
tg+='20 cut cells (20 groups), 60 retired cells'
expect "both: IGLOO reads its cut file (20 cut cells, 20 groups, 60 retired)" grep -qF "$tg" "$d/run.log"
expect "both: an ICE step and IGLOO's sweep ran" \
  eval "grep -q 'ICE  | Iter =' $d/run.log && grep -q 'IGLOO. cut-overlap: 0 entries' $d/run.log"
cn=$(counters "$d/run.log" | wc -l); cz=$(counters "$d/run.log" | awk '$4 != 0' | wc -l)
cl=$(counters "$d/run.log" | awk '{print $4}' | sort -un | paste -sd, -)
read -r ce cx cr _ <<< "$(counters "$d/run.log" | tail -1)"
expect "both: IGLOO's cut-overlap counters: $cn line(s), lost at a 106 facelet [${cl}]; the last: ${ce:--} entries, ${cx:--} exits, ${cr:--} located in a retired cell or handed to H" \
  eval "[ $cn -gt 0 ] && [ $cz = 0 ]"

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
