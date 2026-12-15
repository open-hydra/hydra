#!/bin/bash
# check.sh <run-dir> <exe>
# The ICE BC reader (validation/JPL-Eulerian-20micron, short schedule, 1 thread):
#  301 : face 4, the nozzle contour, is a wall ([noz] type = wall): its records are the dispersed-phase wall 301 and
#        the drops reaching it leave the domain -> the peak of rho_p is not in the outer row (j = nj)
#  300 : face-4 records 301 -> 300 (symmetry: ICE 3 reflects the drops) -> run OK and OUTPUT differs from the 301
#        run; the outer row's peak is printed
#  403 : face-1 records 401 -> 403 with gp = 91.811 kg/m2/s (= krho/(1-krho)*mean(rho_g u_g)|inlet of the CONVERGED
#        401 run) -> the inlet-column condensed flux must equal gp within 1 %. The 401 run is checked against ITS OWN
#        prescription, krho/(1-krho)*mean(rho_g u_g) from the same run's gas field (a short run is not converged to
#        91.8, so the two inlets are not compared with each other).
#  403z: same with gp = 0 -> the inlet column drains (mass flux < 50 % of the 401 run). Before, 402/403 mapped
#        to ICE type 0 = NO boundary condition, i.e. exactly this "open face" behaviour.
#  grp : INPUT/<prefix>phase.txt declaring 2 populations while [ICE-Family*] has 1 -> WARNING printed; shipped -> none
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd)
S=$M2/validation/JPL-Eulerian-20micron
GP=91.811
mk() { local d=$run/$1; rm -rf "$d"; mkdir -p "$d"; cp -rpL "$S/INPUT" "$S/MESH" "$S/input.ini" "$d/"
       sed -i -e 's/^N-coupling *=.*/N-coupling    = 2/' -e 's/^MOSE-iter *=.*/MOSE-iter     = 100/' \
              -e 's/^ICE-iter *=.*/ICE-iter      = 50/' -e 's/^sol-diter *=.*/sol-diter   = 50/' "$d/input.ini"; echo "$d"; }
flux() { python3 - "$1" "$M2" <<'EOF'
import sys; sys.path.insert(0, sys.argv[2])
from tec_cc import read_cc
p = read_cc(sys.argv[1]); print('%.6e' % (p['rho_p1'][0,:,0]*p['u_p1'][0,:,0]).mean())
EOF
}
gasflux() { python3 - "$1" "$M2" <<'EOF'
import sys; sys.path.insert(0, sys.argv[2])
from tec_cc import read_cc
g = read_cc(sys.argv[1]); print('%.6e' % (0.3/0.7*(g['rho(1)'][0,:,0]*g['u'][0,:,0]).mean()))
EOF
}
outer() { python3 - "$1" "$M2" <<'EOF'
import sys; sys.path.insert(0, sys.argv[2])
from tec_cc import read_cc
r = read_cc(sys.argv[1])['rho_p1']; print('%.6e %.6e' % (r[0,-1,:].max(), r.max()))
EOF
}

# --- reference (401, face-4 301) ---
d=$(mk ref401); bash "$M2/run_case.sh" "$d" "$d/run" 1 "$d/run.log" "$exe" > /dev/null 2>&1; rc=$?
[ $rc = 0 ] && ok "reference 401 run (exit 0)" || ko "reference run exit=$rc"
f401=$(flux "$d/run/OUTPUT/part-field.tec"); e401=$(gasflux "$d/run/OUTPUT/gas-field.tec")
echo "  401 inlet-column condensed flux: $f401   prescribed krho/(1-krho)*rho_g*u_g: $e401"
python3 -c "import sys; a,b=float('$f401'),float('$e401'); sys.exit(0 if abs(a-b)/b < 0.02 else 1)" && ok "401 inlet reproduces its krho prescription within 2 %" || ko "401 inlet flux off its prescription"
grep -q "WARNING.*phase.txt declares" "$d/run.log" && ko "spurious group-count warning on the shipped case" || ok "no group-count warning on the shipped case"

# --- 301: the reference's face 4 ---
n301=$(awk 'NF==6 && $5==4 && $6==301' "$S/INPUT/part-bc.txt" | wc -l); n4=$(awk 'NF==6 && $5==4' "$S/INPUT/part-bc.txt" | wc -l)
[ "$n301" -gt 0 ] && [ "$n301" = "$n4" ] && ok "face 4 is the dispersed-phase wall: $n301 of $n4 records 301" || ko "face 4: $n301 of $n4 records 301"
read o301 p301 <<< "$(outer "$run/ref401/run/OUTPUT/part-field.tec")"
echo "  301: outer-row peak of rho_p $o301, field peak $p301"
python3 -c "import sys; sys.exit(0 if float('$o301') < float('$p301') else 1)" && ok "301 lets the drops leave: the outer row does not hold the peak of rho_p" || ko "301: the drops gather in the outer row"

# --- 300 ---
d=$(mk sym300); awk '{ if ($5==4 && $6==301) $6=300; if (NF==6) printf "%8d%8d%8d%8d%8d%8d\n",$1,$2,$3,$4,$5,$6; else print }' "$S/INPUT/part-bc.txt" > "$d/INPUT/part-bc.txt"
echo "  300 records on face 4: $(awk 'NF==6 && $5==4 && $6==300' "$d/INPUT/part-bc.txt" | wc -l)"
bash "$M2/run_case.sh" "$d" "$d/run" 1 "$d/run.log" "$exe" > /dev/null 2>&1; rc=$?
[ $rc = 0 ] && ok "300 (symmetry) on face 4 accepted by ICE" || { ko "300 run exit=$rc"; grep -n "unsupported\|ERROR" "$d/run.log" | head -2; }
read o300 p300 <<< "$(outer "$d/run/OUTPUT/part-field.tec")"
echo "  300: outer-row peak of rho_p $o300, field peak $p300"
diff -rq "$run/ref401/run/OUTPUT" "$d/run/OUTPUT" > /dev/null && ko "300 run byte-identical to the 301 run" || ok "300 run differs from the 301 run (300 reflects, 301 lets the drops out)"

# --- 403 equivalent gp ---
d=$(mk inlet403); awk -v gp=$GP -v tp=555.56 'BEGIN{pl=0} { if (pl==1) { $1=sprintf("%.5E",gp); $5=sprintf("%.5E",tp); printf "  %13s  %13s %15s %15s  %13s  %13s  %13s %s  %13s\n",$1,$2,$3,$4,$5,$6,$7,$8,$9; pl=0; next }
  if ($5==1 && $6==401) { $6=403; pl=1 } if (NF==6) printf "%8d%8d%8d%8d%8d%8d\n",$1,$2,$3,$4,$5,$6; else print }' "$S/INPUT/part-bc.txt" > "$d/INPUT/part-bc.txt"
sed -n 1,2p "$d/INPUT/part-bc.txt"
bash "$M2/run_case.sh" "$d" "$d/run" 1 "$d/run.log" "$exe" > /dev/null 2>&1; rc=$?
[ $rc = 0 ] && ok "403 inlet accepted by ICE" || { ko "403 run exit=$rc"; grep -n "unsupported\|ERROR" "$d/run.log" | head -2; }
f403=$(flux "$d/run/OUTPUT/part-field.tec"); echo "  403 (gp=$GP) inlet-column condensed flux: $f403"
python3 -c "import sys; a,b=float('$f403'),$GP; sys.exit(0 if abs(a-b)/b < 0.01 else 1)" && ok "403 inlet reproduces gp within 1 %" || ko "403 inlet flux off gp"

# --- 403 with gp = 0 (open face) ---
d=$(mk inlet403zero); gpE=$(python3 -c "print('%.5E' % $GP)")
sed "s/^    $gpE /    0.00000E+00 /" "$run/inlet403/INPUT/part-bc.txt" > "$d/INPUT/part-bc.txt"
echo "  gp=0 payload lines: $(grep -c '^    0.00000E+00 ' "$d/INPUT/part-bc.txt")"
bash "$M2/run_case.sh" "$d" "$d/run" 1 "$d/run.log" "$exe" > /dev/null 2>&1; rc=$?
f403z=$(flux "$d/run/OUTPUT/part-field.tec"); echo "  403 (gp=0) inlet-column condensed flux: $f403z"
python3 -c "import sys; a,b=float('$f401'),float('$f403z'); sys.exit(0 if b < 0.5*a else 1)" && ok "gp = 0 drains the inlet column" || ko "gp = 0 did not drain the inlet column"

# --- group-count warning ---
d=$(mk groups); sed -i '2s/^A 1 /A 2 /' "$d/INPUT/part-phase.txt"; sed -n 1,2p "$d/INPUT/part-phase.txt"
bash "$M2/run_case.sh" "$d" "$d/run" 1 "$d/run.log" "$exe" > /dev/null 2>&1; rc=$?
grep -q "phase.txt declares 2 population(s) over 1 material(s), but \[ICE-Family\*\] defines" "$d/run.log" && ok "group-count mismatch warned" || ko "group-count mismatch not warned"

finish
