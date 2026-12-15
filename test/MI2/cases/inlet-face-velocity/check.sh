#!/bin/bash
# check.sh <run-dir> <exe>
# The gas velocity of the face that the coupler hands IGLOO (MOSExIGLOO: bc%u_face -> cell%uGasFace), the reference
# velocity of a 401/411 particle inlet: each parcel starts at kV times the velocity of the face state of MOSE's inflow
# flux, not at kV times the gas velocity of its injection cell. validation/JPL-Lagrangian-20micron (MOSE + IGLOO,
# dispersed 401 on face 1, kV = 1, direction normal) with its 40 gas inlet records rewritten, one IGLOO sweep before any
# gas iteration (N-coupling 1, MOSE-iter 0, IGLOO-coupling sources: the sweep sees the residual hydra-MI2 evaluates on the field
# it starts from, as in the first cycle of a production chain), 1 thread, three runs:
#  grain   : the records a grain 502 of mode 2 (mdot_ref = 150 kg/(s m2), n = 0.35, p_ref = 1.0342e6 Pa, T_af = 555.56 K),
#            MOSE's 404 srm_inflow: u_face = (g R T3/p) n, g = mdot_ref (p/p_ref)^n, T3 of cp T3 + u^2/2 = cp T_af,
#            p the pressure of the inlet cell in the initial field (newrun = true);
#  restart : the grain deck run first for 50 MOSE iterations without IGLOO (its field written), then restarted from that
#            field (newrun = false) with MOSE-iter 0 and one sweep: the same face state on the restart field;
#  angle   : the records a 404 (T = 555.56 K static, g = 150 kg/(s m2), alpha = 0.2 rad, beta = 0, rel_fac 1): the face
#            velocity carries a tangential part, u_face = g R T/p D/(n.D), D = (1, tan(alpha), 0); the parcels
#            (direction normal) start along it.
# n is the unit normal of each inlet face from the mesh nodes (the wedge's inlet nodes lie off x = 0 by up to 6e-11 m: n
# leaves the x axis by up to ~5e-8 rad, 1e-6 m/s of u_face). Each parcel's first row equals kV u_face to the F12.6 print
# (judge.py, which computes the face state apart from both solvers). Every run: GAME OVER, no [ERROR], exit 0, parcels
# injected. RED: a coupler or an IGLOO that takes the gas velocity of the injection cell (u = 28.99 m/s along the gas
# there, against 24.7 m/s along x on the face).
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd)
S=$M2/validation/JPL-Lagrangian-20micron
PY=$here/judge.py
MREF=150.0; NB=0.35; PREF=1.0342e6; TAF=555.56; ALPHA=0.2

mk() {  # mk <name> -> scratch copy of the case: one sweep before any gas iteration, inlet records rewritten by $2
  local d=$run/$1; rm -rf "$d"; mkdir -p "$d"; cp -rpL "$S/INPUT" "$S/MESH" "$S/input.ini" "$d/"
  sed -i -e "s/^N-coupling *=.*/N-coupling    = 1/" -e "s/^MOSE-iter *=.*/MOSE-iter     = 0/" \
         -e "s/^IGLOO-coupling *=.*/IGLOO-coupling = sources/" "$d/input.ini"
  awk -v code="$2" -v pay="$3" 'BEGIN{pl=0}
    { if (pl==1) { print pay; pl=0; next }
      if (NF==6 && $1 ~ /^[0-9]+$/ && $6 ~ /^[0-9]+$/ && $5==1 && $6==401) { pl=1
        printf "%8d%8d%8d%8d%8d%8d\n",$1,$2,$3,$4,$5,code; next }
      print }' "$S/INPUT/gas-bc.txt" > "$d/INPUT/gas-bc.txt"
  echo "$d"; }
hygiene() {  # hygiene <name> <log> <exit>
  if [ "$3" = 0 ] && grep -q 'GAME OVER' "$2" && ! grep -q '\[ERROR' "$2"; then ok "$1: clean run (GAME OVER, no [ERROR], exit 0)"
  else ko "$1: run not clean (exit=$3, GAME OVER $(grep -c 'GAME OVER' "$2"), [ERROR] lines $(grep -c '\[ERROR' "$2"))"; fi; }
judge() {  # judge <name> <run> <field> <mode> <params...>
  local name=$1 out rc; shift; out=$(python3 -B "$PY" "$@" 2>&1); rc=$?
  echo "$out" | sed "s/^\(PASS\|FAIL\)  /\1  $name: /"
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  if [ $rc != 0 ] && [ "$(echo "$out" | grep -c '^FAIL')" = 0 ]; then ko "$name: judge.py did not run (exit $rc)"; fi; }
GRAIN="  $(printf '%.16E' $MREF),  $(printf '%.16E' $NB),  $(printf '%.16E' $PREF),  $(printf '%.16E' $TAF),  2.0,  1.0,"
A404="  $(printf '%.16E' $TAF),  $(printf '%.16E' $MREF),  $(printf '%.16E' $ALPHA),  0.0,  1.0,  1.0,"

# --- grain: a grain of mode 2, first sweep on the initial field ---
d=$(mk grain 502 "$GRAIN")
n=$(grep -c '^ *[0-9]* *[0-9]* *[0-9]* *[0-9]* *1 *502$' "$d/INPUT/gas-bc.txt")
[ "$n" = 40 ] && ok "grain: 40 gas inlet records 401 -> 502 mode 2" || ko "grain: $n records 502 (expected 40)"
bash "$M2/run_case.sh" "$d" "$d/run" 1 "$d/run.log" "$exe" > /dev/null 2>&1; rc=$?
hygiene grain "$d/run.log" $rc
judge grain "$d/run" "$d/INPUT/gas-ic.tec" grain $MREF $NB $PREF $TAF

# --- restart: the grain deck from a field of 50 MOSE iterations (newrun = false) ---
d=$(mk restart 502 "$GRAIN")
mkdir -p "$d/run"; cp -rp "$d/INPUT" "$d/MESH" "$d/input.ini" "$d/run/"
sed -i -e "s/^MOSE-iter *=.*/MOSE-iter     = 50/" -e "s/^IGLOO-coupling *=.*/IGLOO-coupling = none/" \
       -e "s/^sol-diter *=.*/sol-diter     = 50/" "$d/run/input.ini"
(cd "$d/run" && mkdir -p OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited && \
   OMP_NUM_THREADS=1 KMP_STACKSIZE=100M timeout 3600 "$exe" > part1.log 2>&1); rc=$?
hygiene restart-part1 "$d/run/part1.log" $rc
cp -p "$d/run/OUTPUT/gas-field.tec" "$d/restart-field.tec"
sed -i -e "s/^MOSE-iter *=.*/MOSE-iter     = 0/" -e "s/^IGLOO-coupling *=.*/IGLOO-coupling = sources/" "$d/run/input.ini"
if grep -q '^newrun' "$d/run/input.ini"; then sed -i "s/^newrun *=.*/newrun = false/" "$d/run/input.ini"
else sed -i '/^\[MOSE-Parameters\]/a newrun = false' "$d/run/input.ini"; fi
(cd "$d/run" && ulimit -s unlimited && OMP_NUM_THREADS=1 KMP_STACKSIZE=100M timeout 3600 "$exe" > part2.log 2>&1); rc=$?
hygiene restart "$d/run/part2.log" $rc
r=$(python3 -B -c "
import sys; sys.path.insert(0, '$M2'); import numpy as np; from tec_cc import read_cc
a = read_cc('$d/INPUT/gas-ic.tec')['p'][0, :, 0]; b = read_cc('$d/restart-field.tec')['p'][0, :, 0]
print('%.3e' % float(np.abs(a - b).max() / np.abs(a).max()))" 2>/dev/null)
expect "restart: the restart field is not the initial one at the inlet (max |dp|/p = ${r:-unread})" \
  python3 -c "import sys; sys.exit(0 if float(sys.argv[1]) >= 1e-6 else 1)" "${r:-0}"
judge restart "$d/run" "$d/restart-field.tec" grain $MREF $NB $PREF $TAF

# --- angle: a 404 with alpha = 0.2 rad ---
d=$(mk angle 404 "$A404")
bash "$M2/run_case.sh" "$d" "$d/run" 1 "$d/run.log" "$exe" > /dev/null 2>&1; rc=$?
hygiene angle "$d/run.log" $rc
judge angle "$d/run" "$d/INPUT/gas-ic.tec" 404 $TAF $MREF $ALPHA

finish
