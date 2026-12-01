#!/bin/bash
# check.sh <run-dir> <exe>
# hydra-MI2 with the gas alone on a cut-overlap mesh (this case: Block1 owns the overlap, Block2's rows 1-3 are retired,
# its row 4 is cut with an open fraction of 0.4 and merged with row 5; MESH/make_mesh.py). The coupler counts every
# point once.
# The energy is judged on two gases. The case's gas is calorically perfect: its energy is linear in the temperature,
# MOSE turns it back into a temperature exactly, and what is left of a drift is the round-off of the scheme: there the
# bound says whether the cut conserves energy. The gas users run is tabulated (igloo-evap's tables): MOSE turns its
# energy back into a temperature only to the tolerance of the thermodynamic library, and that alone moves the total by
# about 1e-11 over a run, with or without a cut. That gas is run across the same cut and on the one-block twin with the
# same pulse, and the cut's drift is judged against the twin's.
# Decks, each run to its end:
#   uniform: the case as it is (quiescent uniform N2 at 350 K, 4 blocks of 50 RK3 iterations).
#     notice   the set-up says what it counts: 20 cut cells (20 merged in pairs), 60 retired cells, over a volume V
#              equal to the box (the bounding box of MESH/mesh.tec) to 1e-12 relative;
#     energy   the gas energy at the start of the first block equals the twin's to 1e-12 relative (counted once);
#   twin: this deck and the case's gas on igloo-evap's INPUT/ and MESH/ (the box on one block, Block1's cells);
#   lone: the uniform deck on make_mesh.py's 13-row Block1 (its edge at y = 0.065 leaves Block2's row 5 open by 0.6: a
#     cut cell in no group, the coupler counts it with MOSE's open volume; rows 1-4 retired), with the gas files ATLAS
#     wrote for that mesh (lone-cut/INPUT/) and no condensed phase: the notice counts 20 cut cells (0 merged in pairs)
#     and 80 retired cells over the box's volume (1e-12); the gas energy at the first block's start equals the twin's
#     (1e-12). Counted with its full volume, the cut row would add 0.4 of 20 cells of Block2: 2.5e-2 of the box;
#   mesh: make_mesh.py with its default argument writes MESH/mesh.tec byte for byte;
#   bump: the uniform deck with a pressure pulse inside the overlap (make_case.py): the gas energy at the start and the
#     end of every block equals the first block's start to the bound below (the energy is conserved across the cut);
#     the pulse reaches Block2's rows 7-10, which it does not touch at the start: their pressure spread at the end
#     above the threshold below;
#   bump0: bump without a step (N-coupling 1, MOSE-iter 0), MOSE's state after its set-up: the same spread below the
#     threshold, i.e. the claim of arrival fails on a run that does not move (rows 4-5, the merged pair, share one
#     state from the set-up on: they would show a spread without any step).
#   tab-bump, tab-twin: bump with igloo-evap's tabulated gas, and the same on the twin with igloo-evap's own INPUT/:
#     the drift of tab-bump not above 10 times tab-twin's (both drifts and their ratio printed; 1e-14 stands for a
#     drift below it).
#   Every cut deck: no overset-mesh warning (that one is for chimera faces, 102).
# The bound of bump: 100 times the drift of the first run on the cut coupler (1.678e-15, round-off), rounded up;
# never above 1e-12, never below 1e-14 (the digits gas-energy prints). The threshold of the pulse's arrival: the
# geometric mean of the first run's spreads, 3.448e-5 after no step and 8.124e-3 at the end (5.3e-4), rounded down: a
# factor of about 16 on either side.
# What these decks cannot see: with the gas alone the coupler prints the gas energy and momentum, and computes the
# species mass and the mean temperature only for the balances of IGLOO and ICE, which do not run here. The energy's
# sum over the cut is judged. The momentum is not: in a box closed by symmetry walls no component is conserved (the
# walls' pressure acts), so no exact claim exists, and against the twin the x-momentum of a pulse off the centre
# differs by 0.2-3 % (the two meshes differ in the overlap). The species mass and the mean temperature on a cut mesh
# are left to the decks that couple a condensed phase. A merged pair counts the same whichever member holds it (one
# state, the pair's volume); the pairs here are held by their cut cell: a pair held by its uncut member is not
# exercised.
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export OMP_NUM_THREADS=1
DRIFT=1.7e-13
REACH=5e-4
WARN='\[WARNING\] MI2: an overset mesh'

le() { python3 -c "import sys; sys.exit(0 if float(sys.argv[1]) <= float(sys.argv[2]) else 1)" "$1" "$2"; }
# notice <log>: '<cut> <merged> <retired> <V>' of the set-up's cut-overlap line (empty without it)
N1='\[MI2\] cut-overlap mesh: \([0-9]*\) cut cells (\([0-9]*\) merged in pairs), \([0-9]*\) retired cells: '
N2='the coupler counts each point once, over *\([^ ]*\) m3'
notice() { sed -n "s/.*$N1$N2.*/\1 \2 \3 \4/p" "$1" | head -1; }
# e0 <log>: the gas energy at the start of the first block
e0() { awk '/\[MI2-report\] gas-energy/ { print $3; exit }' "$1"; }
# drift <log>: the largest |E - first t0| / |first t0| over the t0 and t1 of every block, and the number of blocks
drift() {
  awk '/\[MI2-report\] gas-energy/ { print $3; print $4 }' "$1" | python3 -c "
import sys
v = [float(x) for x in sys.stdin.read().split()]
print('%.3e %d' % (max(abs(x - v[0]) for x in v) / abs(v[0]), len(v) // 2) if v else '1 0')"
}
# bbox <mesh.tec>: the volume of the bounding box of every node
bbox() {
  python3 - "$1" <<'PY'
import re, sys
L = open(sys.argv[1]).read().split('\n')
lo, hi, i = [float('inf')] * 3, [-float('inf')] * 3, 1
while i < len(L) and L[i].startswith(' ZONE'):
    I, J, K = map(int, re.search(r'I=(\d+), J=(\d+), K=(\d+)', L[i]).groups())
    n = I * J * K
    for c in range(3):
        v = [float(x) for x in L[i + 1 + c * n:i + 1 + (c + 1) * n]]
        lo[c], hi[c] = min(lo[c], min(v)), max(hi[c], max(v))
    i += 1 + 3 * n
print('%.17e' % ((hi[0] - lo[0]) * (hi[1] - lo[1]) * (hi[2] - lo[2])))
PY
}
# reached <tec>: (max p - min p) / min p over Block2's cells of rows 7 and above (0 while they stay uniform)
reached() {
  python3 - "$1" <<'PY'
import re, sys
txt = open(sys.argv[1]).read().split('\n')
names = re.findall(r'"[^"]+"|\S+', txt[0].split('=', 1)[1])
zones, i = [], 1
while i < len(txt):
    if not txt[i].startswith(' ZONE'):
        i += 1
        continue
    I, J, K = map(int, re.search(r'I=(\d+), J=(\d+), K=(\d+)', txt[i]).groups())
    nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
    vals = []
    i += 1
    while len(vals) < 3 * nn + (len(names) - 3) * nc:
        vals += [float(x) for x in txt[i].split()]
        i += 1
    p = names.index('p') - 3
    zones.append((I, J, K, vals[3 * nn + p * nc:3 * nn + (p + 1) * nc]))
I, J, K, p = zones[1]
live = [p[c] for c in range(len(p)) if (c // (I - 1)) % (J - 1) + 1 >= 7]
print('%.3e' % ((max(live) - min(live)) / min(live)))
PY
}
# gas <deck> <from>: the gas tables of the case dir <from> in place of the deck's
gas() {
  rm -f "$1"/INPUT/gas-diffusion.dat
  cp -p "$2"/INPUT/gas-phase.txt "$2"/INPUT/gas-composition.txt "$2"/INPUT/gas-thermo.dat "$2"/INPUT/gas-transport.dat \
    "$1/INPUT/"
  if [ -f "$2/INPUT/gas-diffusion.dat" ]; then cp -p "$2/INPUT/gas-diffusion.dat" "$1/INPUT/"; fi
}
# pulse <deck>: make_case.py's pressure pulse in the deck's gas
pulse() {
  python3 -B "$here/make_case.py" "$1" > "$1/make_case.log" 2>&1 || ko "$(basename "$1"): make_case.py ($1/make_case.log)"
}

# --- uniform, twin --------------------------------------------------------------------------------------------------
u=$(variant uniform "$here"); runin "$u"; rcu=$?
t=$(variant twin "$cases/igloo-evap"); cp -p "$here/input.ini" "$t/input.ini"; gas "$t" "$here"; runin "$t"; rct=$?
expect "uniform: the run ends (exit $rcu)" ended "$u/run.log"
expect "twin: the run ends (exit $rct)" ended "$t/run.log"
read -r nc ng nr v <<< "$(notice "$u/run.log")"
vb=$(bbox "$here/MESH/mesh.tec")
r=$(python3 -c "import sys; print('%.2e' % (abs(float(sys.argv[1]) / float(sys.argv[2]) - 1)))" "${v:-0}" "$vb")
expect "notice: ${nc:-no} cut cells (${ng:-no} merged in pairs), ${nr:-no} retired cells; 20 (20), 60 expected" \
  eval "[ '${nc:-x}' = 20 ] && [ '${ng:-x}' = 20 ] && [ '${nr:-x}' = 60 ]"
expect "notice: the coupler's volume ${v:-none} m3 against the box $vb m3: rel ${r} (bound 1e-12)" \
  eval "[ -n '${v:-}' ] && le $r 1e-12"
ec=$(e0 "$u/run.log"); et=$(e0 "$t/run.log")
r=$(python3 -c "import sys; a, b = map(float, sys.argv[1:3]); print('%.6e %.2e' % (a / b, abs(a / b - 1)))" \
    "${ec:-0}" "${et:-1}" 2>/dev/null)
expect "energy: the gas energy at the first block's start ${ec:-none} J against the twin's ${et:-none} J: ratio and |ratio - 1| ${r:-unread} (bound 1e-12)" \
  eval "[ -n '${ec:-}' ] && [ -n '${et:-}' ] && le ${r#* } 1e-12"

# --- lone, mesh -----------------------------------------------------------------------------------------------------
l=$(variant lone "$here"); rm -f "$l"/INPUT/part-*; cp -p "$here"/lone-cut/INPUT/* "$l/INPUT/"
python3 -B "$here/MESH/make_mesh.py" "$l/MESH/mesh.tec" 13 > /dev/null; runin "$l"; rcl=$?
expect "lone: the run ends (exit $rcl)" ended "$l/run.log"
read -r nc ng nr v <<< "$(notice "$l/run.log")"
vb=$(bbox "$l/MESH/mesh.tec")
r=$(python3 -c "import sys; print('%.2e' % (abs(float(sys.argv[1]) / float(sys.argv[2]) - 1)))" "${v:-0}" "$vb")
expect "lone: ${nc:-no} cut cells (${ng:-no} merged in pairs), ${nr:-no} retired cells; 20 (0), 80 expected" \
  eval "[ '${nc:-x}' = 20 ] && [ '${ng:-x}' = 0 ] && [ '${nr:-x}' = 80 ]"
expect "lone: the coupler's volume ${v:-none} m3 against the box $vb m3: rel ${r} (bound 1e-12)" \
  eval "[ -n '${v:-}' ] && le $r 1e-12"
el=$(e0 "$l/run.log")
r=$(python3 -c "import sys; a, b = map(float, sys.argv[1:3]); print('%.6e %.2e' % (a / b, abs(a / b - 1)))" \
    "${el:-0}" "${et:-1}" 2>/dev/null)
expect "lone: the gas energy at the first block's start ${el:-none} J against the twin's ${et:-none} J: ratio and |ratio - 1| ${r:-unread} (bound 1e-12)" \
  eval "[ -n '${el:-}' ] && [ -n '${et:-}' ] && le ${r#* } 1e-12"
expect "mesh: make_mesh.py with its default argument writes MESH/mesh.tec byte for byte" \
  eval "python3 -B '$here/MESH/make_mesh.py' '$run/mesh-default.tec' > /dev/null && cmp -s '$run/mesh-default.tec' '$here/MESH/mesh.tec'"

# --- bump -----------------------------------------------------------------------------------------------------------
b=$(variant bump "$here"); pulse "$b"; runin "$b"; rcb=$?
expect "bump: the run ends (exit $rcb)" ended "$b/run.log"
read -r d nb <<< "$(drift "$b/run.log")"
expect "bump: the gas energy over $nb blocks, t0 and t1 of each against the first t0: largest drift $d (bound $DRIFT)" \
  eval "[ '$nb' = 4 ] && le $d $DRIFT"
z=$(variant bump0 "$here"); pulse "$z"
sed -i -e 's/^N-coupling *=.*/N-coupling    = 1/' -e 's/^MOSE-iter *=.*/MOSE-iter     = 0/' "$z/input.ini"
runin "$z"; rcz=$?
expect "bump0: the run ends (exit $rcz)" ended "$z/run.log"
f=$(ls "$b"/OUTPUT/gas-field*.tec 2>/dev/null | head -1); a=$( [ -n "$f" ] && reached "$f" 2>/dev/null)
f=$(ls "$z"/OUTPUT/gas-field*.tec 2>/dev/null | head -1); a0=$( [ -n "$f" ] && reached "$f" 2>/dev/null)
expect "bump: the pulse reaches Block2's rows 7-10: their pressure spread at the end ${a:-unread} above $REACH" \
  eval "[ -n '${a:-}' ] && ! le ${a:-0} $REACH"
expect "bump0: without a step the same spread ${a0:-unread} is below $REACH (the claim of arrival fails there)" \
  eval "[ -n '${a0:-}' ] && le ${a0:-1} $REACH"

# --- tab-bump, tab-twin: the tabulated gas ---------------------------------------------------------------------------
tb=$(variant tab-bump "$here"); gas "$tb" "$cases/igloo-evap"; pulse "$tb"; runin "$tb"; rctb=$?
tt=$(variant tab-twin "$cases/igloo-evap"); cp -p "$here/input.ini" "$tt/input.ini"; pulse "$tt"; runin "$tt"; rctt=$?
expect "tab-bump: the run ends (exit $rctb)" ended "$tb/run.log"
expect "tab-twin: the run ends (exit $rctt)" ended "$tt/run.log"
read -r dc nbc <<< "$(drift "$tb/run.log")"
read -r dt nbt <<< "$(drift "$tt/run.log")"
rt=$(python3 -c "import sys; print('%.2f' % (float(sys.argv[1]) / max(float(sys.argv[2]), 1e-14)))" \
    "${dc:-1}" "${dt:-1}" 2>/dev/null)
expect "tab-bump: the gas energy's largest drift over $nbc blocks $dc against tab-twin's $dt over $nbt: ratio ${rt:-unread} (bound 10)" \
  eval "[ '$nbc' = 4 ] && [ '$nbt' = 4 ] && [ -n '${rt:-}' ] && le $rt 10"

# --- every cut deck -------------------------------------------------------------------------------------------------
for d in "$u" "$l" "$b" "$tb"; do
  expect "$(basename "$d"): no overset-mesh warning on a cut-overlap mesh" eval "! grep -q '$WARN' $d/run.log"
done
finish
