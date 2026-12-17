#!/bin/bash
# check.sh <run-dir> <exe>
# A pyrolysing fuel wall (MOSE 504) loaded with a condensed phase injects it into IGLOO: the coupler (MOSExIGLOO) hands
# IGLOO the gas mass flow the wall blows, bc%g_gsi x the face-cell area, and its blowing velocity, bc%u_face =
# g_gsi/rho_wall along the normal into the gas, on the cells whose IGLOO record is a particle inlet 401 (ATLAS:
# <phase>-krho in the wall's section); IGLOO injects krho/(1 - krho_tot) x that flow at kV x that velocity. The deck
# (input.ini; INPUT/ by ATLAS GPB BCB ICB, MESH/mesh.tec by make_mesh.py): MOSE's blown column (its test
# 2D/viscous/ablating-wall, configuration htpb-loaded), 8 x 12 cells, an HTPB wall on face 3 with qrad 1e6 W/m2 and
# the binder volume fraction 0.9 in two patches of the same fuel, [fuel-part] (i 1-4, part-krho 0.2, part-kV 0.8) and
# [fuel-bare] (i 5-8, no key of part), the gas at rest at the wall temperature of the closed form. 1 thread, three legs:
#  first  : one IGLOO sweep before any gas iteration (N-coupling 1, MOSE-iter 0): the sweep takes the flux of
#           hydra-MI2's evaluation of the initial field, the closed form itself (Evaluate_Gas_Once: no sweep ever comes
#           before MOSE's first flux evaluation, so bc%g_gsi is never handed at its default 0);
#  steady : the deck as stored, two sweeps after 400 and 800 MOSE iterations, IGLOO's sources in the gas;
#  inert  : the deck with qrad 0 and the gas at 8 K (gas-ic.tec rewritten at the same pressure), two sweeps after 20
#           and 40 iterations: the HTPB law underflows to exactly 0 below about 9 K (Ea1/Runiv = 6718 K, exp(-x) is 0
#           in double precision beyond x of about 745), the one state in which MOSE takes an HTPB 504 as inert
#           (Surface_Is_Ablating: mdot not > 0; a negative qrad still blows, and a 504 under equations = euler stops
#           at setup: 'Viscous wall BCs assigned with Eulerian model').
# Claims, each leg (judge.py, which computes the closed form apart from ATLAS and both solvers): (a) the gas mass flow
# the coupler reports handed, '[MI2-report] igloo-inlet-mdot', is the wall's blown flux x area over the 401 cells,
# against MOSE's wall file and the closed form; (b) IGLOO's injected mass flow (its injection file) is krho/(1 - krho)
# x that; (c) each parcel's first velocity is kV x the blowing velocity along the wall normal; (d) the 504 cells of
# [fuel-bare] hand nothing and inject nothing; (e) the inert wall hands 0 and injects nothing. Every leg: GAME OVER, no
# [ERROR], exit 0, parcels injected in every sweep. RED: a coupler without the 504 hand-off stops at the first sweep,
# '[ERROR] block 1 face 3: particles injected in proportion to the gas mass flow (particle BC 401 or 411) on a gas
# boundary of kind 504, whose record holds no mass flow'.
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd)
PY=$here/judge.py

mk() {  # mk <name> <N-coupling> <MOSE-iter> -> a scratch copy of the deck with that schedule
  local d=$run/$1; rm -rf "$d"; mkdir -p "$d"; cp -rpL "$here/INPUT" "$here/MESH" "$here/input.ini" "$d/"
  sed -i -e "s/^N-coupling *=.*/N-coupling     = $2/" -e "s/^MOSE-iter *=.*/MOSE-iter      = $3/" "$d/input.ini"
  echo "$d"; }
hygiene() {  # hygiene <name> <log> <exit> <sweeps>
  if [ "$3" = 0 ] && grep -q 'GAME OVER' "$2" && ! grep -q '\[ERROR' "$2"; then ok "$1: clean run (GAME OVER, no [ERROR], exit 0)"
  else ko "$1: run not clean (exit=$3, GAME OVER $(grep -c 'GAME OVER' "$2"), [ERROR] lines $(grep -c '\[ERROR' "$2"))"
    grep -m 2 '\[ERROR' "$2" | sed 's/^/      /'; fi
  local np; np=$(grep 'number of particles' "$2" | awk '{print $NF}' | tr '\n' ' ')
  if [ "$(grep -c 'number of particles' "$2")" = "$4" ] && ! echo " $np" | grep -q ' 0 '; then ok "$1: parcels injected in every sweep ($np)"
  else ko "$1: parcels per sweep: $np (expected $4 sweeps, all > 0)"; fi; }
judge() {  # judge <name> <leg-dir> <mode>: the numeric checks; a crash of the script counts as a failure
  local out rc; out=$(python3 -B "$PY" "$2" "$3" 2>&1); rc=$?
  echo "$out" | sed "s/^\(PASS\|FAIL\)  /\1  $1: /"
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  if [ $rc != 0 ] && [ "$(echo "$out" | grep -c '^FAIL')" = 0 ]; then ko "$1: judge.py did not run (exit $rc)"; fi; }
leg() {  # leg <name> <dir> <sweeps>: run the leg's deck in <dir>/run, then judge it
  bash "$M2/run_case.sh" "$2" "$2/run" 1 "$2/run/run.log" "$exe" > /dev/null 2>&1; local rc=$?
  hygiene "$1" "$2/run/run.log" $rc "$3"; judge "$1" "$2" "$1"; }

# --- first: one sweep on the initial field ---
d=$(mk first 1 0); leg first "$d" 1

# --- steady: the deck as stored ---
d=$(mk steady 2 400); leg steady "$d" 2

# --- inert: qrad 0 on every 504 record, the gas at 8 K ---
d=$(mk inert 2 20)
sed -i 's/^\( *1, *\)1\.0000000000000000E+06,/\10.0000000000000000E+00,/' "$d/INPUT/gas-bc.txt"
python3 -B - "$d/INPUT" 8.0 << 'EOF'
import sys
inp, T = sys.argv[1], float(sys.argv[2])
R = 8314.46261815324 / float(open(inp + '/gas-phase.txt').read().split()[-1])
lines = open(inp + '/gas-ic.tec').read().split('\n')
I, J, K = (int(lines[1].split(c + '=')[1].split(',')[0]) for c in 'IJK')
nn, nc = I * J * K, (I - 1) * (J - 1) * (K - 1)
v = [l for l in lines[2:] if l.strip()]
names = lines[0].split('=', 1)[1].split()
assert names == ['x', 'y', 'z', 'rho1', 'u', 'v', 'w', 'p'] and len(v) == 3 * nn + 5 * nc, (names, len(v))
p = v[3 * nn + 4 * nc:]
rho = [' %.17E' % (float(x) / (R * T)) for x in p]
open(inp + '/gas-ic.tec', 'w').write('\n'.join(lines[:2] + v[:3 * nn] + rho + v[3 * nn + nc:]) + '\n')
EOF
leg inert "$d" 2

finish
