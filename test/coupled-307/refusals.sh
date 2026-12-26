#!/bin/bash
#===============================================================================
#  test/coupled-307/refusals.sh [scratch-root] [hydra_MF] [hydra_AF]
#
#  The coupled ablating wall's setup refusals, each on a deck built from this case
#  (generate.py): (1) hydra-MF refuses a non-finite h_r in [HYDRA-Ablation] wall-file
#  (one row NaN); (2) hydra-AF refuses a FUSS 307 face (this case's plate under the
#  fluid of test/AF/flatplate-Tw/ks_kf_4000: AF pairs 103 faces only); the per-face
#  edge gas of wall-file (y_1 .. y_nsc after q_rad): hydra-MF refuses
#  (3) mass fractions that do not sum to 1, (4) the columns on some rows only, (5) the
#  columns together with [HYDRA-Ablation] edge-gas, (6) a row of another length; the
#  interface energy check: (7) [HYDRA-Ablation] energy-mismatch-max below the
#  deck's mismatch (air blown for TACOT's gas: ~3.3e7 J/kg at the table's top), (8) a
#  negative bound; and its control, (9) a bound above the mismatch runs (exit 0, the check
#  line printed). [MOSE-Coupled-Wall] pyrolysis-gas-file, refused at MOSE's
#  setup: (10) given with pyrolysis-gas, (11) species that are not the mixture's, (12) a T
#  that does not increase, (13) mass fractions that do not sum to 1, (14) a row of another
#  length, (15) one row, (16) a folder in the value, (17) a file that is not there; and at
#  hydra's: (18) a file that does not cover the plate's gas table (200..3975 K); its control,
#  (19) a file of air at 200 and 5000 K runs (exit 0) with OUTPUT/ identical to (9)'s, the
#  fixed pyrolysis-gas = 1.0. [HYDRA-Ablation] coefficient-relaxation below 1 in a time-accurate run, refused by hydra-MF:
#  (20) stage by stage (this deck), (21) on the per-solver path (FUSS RK2 under MOSE RK3); the loose mode, where it is
#  accepted, is test/coupled-307-n2stag. On this deck in the loose mode ([HYDRA-Parameters] time-accurate = false, the
#  solid's vnn 2.5e-7, three coupling steps), hydra-MF runs to the end (exit 0) and prints one warning line, before the
#  first report line, with (32) 0.25 and MOSE steady between the exchanges ([MOSE-Numerics] time-accurate = false),
#  (33) 0.25 and MOSE on its own physical step (the deck's MOSE), and none with (34) the key at 1, (35) no key; (36)
#  with the solid's own time-accurate = false FUSS refuses its pyrolysis, so the factor acts only on a solid in
#  physical time. A key of the coupled ablating wall in a run without one, one key per run on
#  a copy of the plate of test/MF/flatplate-Tw/ks_kf_4000 (no 307 face), refused by hydra-MF: (22) env-dump,
#  (23) wall-pressure-file, (24) coefficient-relaxation, (25) handover-dump, (31) stage-iterations (5: a valid count,
#  not the default 30); its control, (26) the copy without them runs one coupling step (exit 0, no error line).
#  [HYDRA-Ablation] stage-iterations on this deck, one coupling step:
#  refused by hydra-MF (27) -1 and (28) 2.5 (one integer >= 0); its controls, (29) 0 runs with one exchange per stage
#  (no counts on the report line) and (30) the deck as it is iterates the exchange (the counts on the report line).
#  Each refused run must stop at setup, exit 1, with its text.
#  Prints PASS/FAIL lines; exits non-zero on a failure. Works on the checkout it is in.
#  Defaults: scratch /tmp/coupled-307-refusals-$USER, executables <checkout>/bin/hydra_MF,
#  hydra_AF.
#===============================================================================
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
SCRATCH=${1:-${COUPLED307_SCRATCH:-/tmp/coupled-307-refusals-$USER}}
MF=${2:-$ROOT/bin/hydra_MF}
AF=${3:-$ROOT/bin/hydra_AF}
FLUID=$ROOT/test/AF/flatplate-Tw/ks_kf_4000
rc=0

# run_deck <case-dir> <executable>: one thread, from the case directory; the exit code in <case-dir>/exit
run_deck () {
  ( cd "$1" || exit 9
    ls INPUT/*phase.txt > filelist.txt
    mkdir -p bin OUTPUT
    cp "$2" bin/hydra
    ulimit -s unlimited
    OMP_NUM_THREADS=1 KMP_STACKSIZE=100M ./bin/hydra > run.log 2>&1
    echo $? > exit )
}

# check <name> <case-dir> <text>: exit 1 and the text in the log
check () {
  local e; e=$(cat "$2/exit")
  if [ "$e" = 1 ] && grep -qF -- "$3" "$2/run.log"; then
    echo "PASS  $1 (exit 1)"
  else
    echo "FAIL  $1 (exit $e): $(grep -m1 '\[ERROR\]' "$2/run.log" | sed 's/^ *//')"; rc=1
  fi
}

for exe in "$MF" "$AF"; do [ -x "$exe" ] || { echo "FAIL  no executable $exe"; exit 1; }; done
rm -rf "$SCRATCH"; mkdir -p "$SCRATCH"

# (1) hydra-MF: a NaN h_r row
N=$SCRATCH/nan-hr
python3 "$HERE/generate.py" "$N" > /dev/null || { echo "FAIL  generate.py"; exit 1; }
sed -i 's/^N-coupling = 600$/N-coupling = 1/' "$N/input.ini"
awk 'BEGIN{d=0} !/^(\/\/|#)/ && NF>=7 && !d {$6="NaN"; d=1} {print}' "$N/INPUT/plate-ablation-wall.dat" > "$N/wall.tmp" \
  && mv "$N/wall.tmp" "$N/INPUT/plate-ablation-wall.dat"
run_deck "$N" "$MF"
check "hydra-MF refuses a non-finite h_r" "$N" "h_r must be finite"

# (3)-(6) hydra-MF: the y columns of wall-file (one MOSE species here), each on a copy of the deck
# y_deck <name> <awk program on the rows' first seven fields, $0 rebuilt>: the copy in $SCRATCH/<name>
y_deck () {
  local D=$SCRATCH/$1
  python3 "$HERE/generate.py" "$D" > /dev/null || { echo "FAIL  generate.py"; exit 1; }
  sed -i 's/^N-coupling = 600$/N-coupling = 1/' "$D/input.ini"
  awk "!/^(\/\/|#)/ && NF>=7 {r++; s=\$1; for(c=2;c<=7;c++) s=s\" \"\$c; $2; print s; next} {print}" \
    "$D/INPUT/plate-ablation-wall.dat" > "$D/wall.tmp" && mv "$D/wall.tmp" "$D/INPUT/plate-ablation-wall.dat"
}
y_deck y-sum 's=s" 0.5"'
run_deck "$SCRATCH/y-sum" "$MF"
check "hydra-MF refuses wall-file mass fractions that do not sum to 1" "$SCRATCH/y-sum" \
  "the mass fractions of a row must be >= 0 and sum to 1"
y_deck y-mixed 'if (r>1) s=s" 1.0"'
run_deck "$SCRATCH/y-mixed" "$MF"
check "hydra-MF refuses the y columns on some rows only" "$SCRATCH/y-mixed" \
  "the mass fractions y_1 .. y_nsc are on every row or on none"
y_deck y-edge 's=s" 1.0"'
sed -i 's/^wall-file \(.*\)$/wall-file \1\nedge-gas = 1.0/' "$SCRATCH/y-edge/input.ini"
run_deck "$SCRATCH/y-edge" "$MF"
check "hydra-MF refuses the y columns together with edge-gas" "$SCRATCH/y-edge" "must not be set as well"
y_deck y-len 'if (r==1) s=s" 1.0 0.0"; else s=s" 1.0"'
run_deck "$SCRATCH/y-len" "$MF"
check "hydra-MF refuses a wall-file row of another length" "$SCRATCH/y-len" 'a row is not "b i j k f h_r q_rad" or'

# (7)-(9) hydra-MF: [HYDRA-Ablation] energy-mismatch-max
e_deck () {
  local D=$SCRATCH/$1
  python3 "$HERE/generate.py" "$D" > /dev/null || { echo "FAIL  generate.py"; exit 1; }
  sed -i 's/^N-coupling = 600$/N-coupling = 1/' "$D/input.ini"
  sed -i "s/^wall-file \(.*\)$/wall-file \1\nenergy-mismatch-max = $2/" "$D/input.ini"
}
e_deck e-low 1.0e6
run_deck "$SCRATCH/e-low" "$MF"
check "hydra-MF refuses an interface energy mismatch above energy-mismatch-max" "$SCRATCH/e-low" \
  "exceeds [HYDRA-Ablation] energy-mismatch-max"
e_deck e-neg -1.0
run_deck "$SCRATCH/e-neg" "$MF"
check "hydra-MF refuses a negative energy-mismatch-max" "$SCRATCH/e-neg" "energy-mismatch-max: a value >= 0 in J/kg"
e_deck e-high 1.0e8
run_deck "$SCRATCH/e-high" "$MF"
e=$(cat "$SCRATCH/e-high/exit")
if [ "$e" = 0 ] && grep -q "interface energy, material TACOT" "$SCRATCH/e-high/run.log" \
   && grep -q "\[hydra 307\] step 1 " "$SCRATCH/e-high/run.log"; then
  echo "PASS  hydra-MF runs with energy-mismatch-max above the mismatch (exit 0, the check line printed)"
else
  echo "FAIL  hydra-MF with energy-mismatch-max = 1e8 (exit $e): $(grep -m1 '\[ERROR\]' "$SCRATCH/e-high/run.log")"; rc=1
fi

# (10)-(19) [MOSE-Coupled-Wall] pyrolysis-gas-file, on copies of (9)'s deck (one MOSE species, air)
# p_deck <name> <value of pyrolysis-gas-file> <lines of INPUT/gas-pg.dat, or -> [keep]: keep = also pyrolysis-gas = 1.0
p_deck () {
  local D=$SCRATCH/$1
  rm -rf "$D"; mkdir -p "$D"; cp -r "$SCRATCH/e-high/INPUT" "$SCRATCH/e-high/MESH" "$SCRATCH/e-high/input.ini" "$D/"
  if [ "${4:-}" = keep ]; then
    sed -i "s|^pyrolysis-gas = 1.0$|pyrolysis-gas = 1.0\npyrolysis-gas-file = $2|" "$D/input.ini"
  else
    sed -i "s|^pyrolysis-gas = 1.0$|pyrolysis-gas-file = $2|" "$D/input.ini"
  fi
  [ "$3" != - ] && printf "$3" > "$D/INPUT/gas-pg.dat"
}
AIR='// air, constant\nspecies air\n200 1.0\n5000 1.0\n'
p_deck pg-both pg.dat "$AIR" keep
run_deck "$SCRATCH/pg-both" "$MF"
check "MOSE refuses pyrolysis-gas and pyrolysis-gas-file together" "$SCRATCH/pg-both" \
  "pyrolysis-gas and pyrolysis-gas-file are both set"
p_deck pg-species pg.dat 'species N2\n200 1.0\n5000 1.0\n'
run_deck "$SCRATCH/pg-species" "$MF"
check "MOSE refuses a pyrolysis-gas-file whose species are not the mixture's" "$SCRATCH/pg-species" \
  'must be "species" and the species of the mixture in phase.txt order, air; it is: species N2'
p_deck pg-order pg.dat 'species air\n200 1.0\n5000 1.0\n4000 1.0\n'
run_deck "$SCRATCH/pg-order" "$MF"
check "MOSE refuses a pyrolysis-gas-file whose T does not increase" "$SCRATCH/pg-order" "T must increase strictly"
p_deck pg-sum pg.dat 'species air\n200 1.0\n5000 0.5\n'
run_deck "$SCRATCH/pg-sum" "$MF"
check "MOSE refuses pyrolysis-gas-file mass fractions that do not sum to 1" "$SCRATCH/pg-sum" \
  "the mass fractions of a row must be >= 0 and sum to 1"
p_deck pg-len pg.dat 'species air\n200 1.0 0.0\n5000 1.0\n'
run_deck "$SCRATCH/pg-len" "$MF"
check "MOSE refuses a pyrolysis-gas-file row of another length" "$SCRATCH/pg-len" 'a row is "T y_1 .. y_nsc"'
p_deck pg-one pg.dat 'species air\n300 1.0\n'
run_deck "$SCRATCH/pg-one" "$MF"
check "MOSE refuses a pyrolysis-gas-file of one row" "$SCRATCH/pg-one" "fewer than two rows"
p_deck pg-folder sub/pg.dat "$AIR"
run_deck "$SCRATCH/pg-folder" "$MF"
check "MOSE refuses a folder in pyrolysis-gas-file" "$SCRATCH/pg-folder" "the name of a file in INPUT/, without a folder"
p_deck pg-missing nofile.dat -
run_deck "$SCRATCH/pg-missing" "$MF"
check "MOSE refuses a pyrolysis-gas-file that is not there" "$SCRATCH/pg-missing" "cannot open INPUT/gas-nofile.dat"
p_deck pg-cover pg.dat 'species air\n300 1.0\n3000 1.0\n'
run_deck "$SCRATCH/pg-cover" "$MF"
check "hydra-MF refuses a pyrolysis-gas-file that does not cover the gas table" "$SCRATCH/pg-cover" \
  "pyrolysis-gas-file pg.dat covers T 300.000..3000.000 K; it must cover 200..3975 K"
p_deck pg-air pg.dat "$AIR"
run_deck "$SCRATCH/pg-air" "$MF"
e=$(cat "$SCRATCH/pg-air/exit")
same=yes
for f in "$SCRATCH"/e-high/OUTPUT/*; do cmp -s "$f" "$SCRATCH/pg-air/OUTPUT/$(basename "$f")" || same=no; done
[ "$(ls "$SCRATCH/e-high/OUTPUT" | wc -l)" = "$(ls "$SCRATCH/pg-air/OUTPUT" | wc -l)" ] || same=no
if [ "$e" = 0 ] && [ $same = yes ] && grep -q "Pyrolysis gas file.*OK (2 rows" "$SCRATCH/pg-air/run.log"; then
  echo "PASS  hydra-MF runs a constant pyrolysis-gas-file of air: exit 0, OUTPUT/ identical to pyrolysis-gas = 1.0"
else
  echo "FAIL  hydra-MF with a constant pyrolysis-gas-file of air (exit $e, OUTPUT identical: $same): $(grep -m1 \
'\[ERROR\]' "$SCRATCH/pg-air/run.log")"; rc=1
fi

# (2) hydra-AF: the plate's 307 faces under an ARES fluid
A=$SCRATCH/af-307
mkdir -p "$A/INPUT" "$A/MESH"
cp "$FLUID/MESH/mesh.tec" "$A/MESH/"
cp -L "$FLUID"/INPUT/fluid-* "$A/INPUT/"
cp "$N"/INPUT/plate-* "$N/INPUT/bprime_tacot_earth.dat" "$A/INPUT/"
python3 - "$FLUID/input.ini" "$N/input.ini" "$A/input.ini" <<'PY'
import re, sys
def sections(path):
    out, cur = {}, None
    for ln in open(path).read().replace('\r', '').split('\n'):
        m = re.match(r'^\[([^\]]+)\]', ln)
        if m:
            cur = m.group(1); out[cur] = []; continue
        if cur and ln.strip() and not ln.strip().startswith(';'):
            out[cur].append(ln)
    return out
fl, pl = sections(sys.argv[1]), sections(sys.argv[2])
o = ['[HYDRA-Parameters]', 'N-coupling = 1', 'FUSS-iter  = 1', 'ARES-iter  = 1', 'time-accurate = true', '',
     '[HYDRA-IO]', 'coupling-diter = 100', 'coupling-wall  = true', 'coupling-overwrite = false', '']
key = lambda l: l.split('=')[0].strip()
for s in [k for k in fl if k.startswith('ARES-')]:
    body = fl[s]
    if s == 'ARES-Numerics':
        body = [l for l in body if key(l) not in ('time-accurate', 'irs', 'irs-beta')] + ['time-accurate = true', 'irs = false']
    o += ['[' + s + ']'] + body + ['']
for s in [k for k in pl if k.startswith('FUSS-')]:
    o += ['[' + s + ']'] + pl[s] + ['']
open(sys.argv[3], 'w').write('\n'.join(o) + '\n')
PY
run_deck "$A" "$AF"
check "hydra-AF refuses a FUSS 307 face" "$A" "hydra-AF: FUSS BC 307 (coupled ablating wall) is coupled by hydra-MF only"

# (20)-(21) hydra-MF: [HYDRA-Ablation] coefficient-relaxation = 0.8 in a time-accurate run
# r_deck <name>: a copy of the deck, one coupling step, coefficient-relaxation = 0.8
r_deck () {
  local D=$SCRATCH/$1
  python3 "$HERE/generate.py" "$D" > /dev/null || { echo "FAIL  generate.py"; exit 1; }
  sed -i 's/^N-coupling = 600$/N-coupling = 1/' "$D/input.ini"
  sed -i "s/^wall-file \(.*\)$/wall-file \1\ncoefficient-relaxation = 0.8/" "$D/input.ini"
}
# at_setup <name> <case-dir>: the refusal is the setup's, not the same check's at the first exchange (whose text
# ends with a clause on a change during the run)
at_setup () {
  if grep -qF "time-accurate became true during the run" "$2/run.log"; then
    echo "FAIL  $1: refused at the first exchange, not at setup"; rc=1
  fi
}
r_deck relax-stages
run_deck "$SCRATCH/relax-stages" "$MF"
check "hydra-MF refuses coefficient-relaxation < 1 stage by stage" "$SCRATCH/relax-stages" \
  "coefficient-relaxation must be 1 when MOSE and FUSS advance stage by stage"
at_setup "coefficient-relaxation < 1 stage by stage" "$SCRATCH/relax-stages"
r_deck relax-per-solver
sed -i '/^\[FUSS-Numerics\]/,/^\[/ s/^time-scheme .*$/time-scheme           = RK2/' "$SCRATCH/relax-per-solver/input.ini"
run_deck "$SCRATCH/relax-per-solver" "$MF"
check "hydra-MF refuses coefficient-relaxation < 1 in a time-accurate run on the per-solver path" \
  "$SCRATCH/relax-per-solver" "coefficient-relaxation must be 1 in a time-accurate run"
at_setup "coefficient-relaxation < 1 on the per-solver path" "$SCRATCH/relax-per-solver"

# (32)-(36) hydra-MF: coefficient-relaxation in the loose mode, where it is accepted: the warning, once
WARN='while FUSS advances in physical time'
# l_deck <name> <relaxation|none> <MOSE time-accurate> <FUSS time-accurate>: a copy of the deck in the loose mode,
# three coupling steps, the solid's vnn 2.5e-7 (as in the switch scripts); 0 when every edit landed
l_deck () {
  local D=$SCRATCH/$1
  python3 "$HERE/generate.py" "$D" > /dev/null || { echo "FAIL  generate.py"; exit 1; }
  sed -i 's/^N-coupling = 600$/N-coupling = 3/' "$D/input.ini"
  sed -i '/^\[HYDRA-Parameters\]/,/^\[/ s/^time-accurate = true$/time-accurate = false/' "$D/input.ini"
  sed -i '/^\[FUSS-Numerics\]/,/^\[/ s/^vnn .*$/vnn                   = 2.5e-7/' "$D/input.ini"
  [ "$2" = none ] || sed -i "s/^wall-file \(.*\)$/wall-file \1\ncoefficient-relaxation = $2/" "$D/input.ini"
  sed -i "/^\[MOSE-Numerics\]/,/^\[/ s/^time-accurate         = true\$/time-accurate         = $3/" "$D/input.ini"
  sed -i "/^\[FUSS-Numerics\]/,/^\[/ s/^time-accurate         = true\$/time-accurate         = $4/" "$D/input.ini"
  if [ "$(grep -c '^N-coupling = 3$' "$D/input.ini")" = 1 ] && \
     [ "$(sed -n '/^\[HYDRA-Parameters\]/,/^\[/p' "$D/input.ini" | grep -c '^time-accurate = false$')" = 1 ] && \
     [ "$(sed -n '/^\[FUSS-Numerics\]/,/^\[/p' "$D/input.ini" | grep -c '^vnn                   = 2.5e-7$')" = 1 ] && \
     [ "$(sed -n '/^\[MOSE-Numerics\]/,/^\[/p' "$D/input.ini" | grep -c "^time-accurate         = $3\$")" = 1 ] && \
     [ "$(sed -n '/^\[FUSS-Numerics\]/,/^\[/p' "$D/input.ini" | grep -c "^time-accurate         = $4\$")" = 1 ] && \
     { [ "$2" = none ] && ! grep -q '^coefficient-relaxation' "$D/input.ini" || \
       [ "$(grep -c "^coefficient-relaxation = $2\$" "$D/input.ini")" = 1 ]; }; then
    return 0
  fi
  echo "FAIL  $1: the deck's edits did not land"; rc=1; return 1
}
# l_runs <name> <case-dir> <warning lines> [<text>]: exit 0, no error line, three report lines, that many warning lines
# (with the text, before the first report line, when there is one)
l_runs () {
  local e n w r ok=1
  e=$(cat "$2/exit"); n=$(grep -c '\[hydra 307\] step' "$2/run.log"); w=$(grep -cF -- "$WARN" "$2/run.log")
  [ "$e" = 0 ] && ! grep -q '\[ERROR\]' "$2/run.log" && [ "$n" = 3 ] && [ "$w" = "$3" ] || ok=0
  if [ $ok = 1 ] && [ "$3" = 1 ]; then
    r=$(grep -n -m1 '\[hydra 307\] step' "$2/run.log" | cut -d: -f1)
    grep -F -- "$WARN" "$2/run.log" | grep -qF -- "$4" && \
      [ "$(grep -nF -m1 -- "$WARN" "$2/run.log" | cut -d: -f1)" -lt "$r" ] || ok=0
  fi
  if [ $ok = 1 ]; then echo "PASS  $1 (exit 0)"; else
    echo "FAIL  $1 (exit $e, $n report lines, $w warning lines): $(grep -m1 '\[ERROR\]' "$2/run.log" | sed 's/^ *//')"; rc=1
  fi
}
if l_deck relax-loose-steady 0.25 false true; then
  run_deck "$SCRATCH/relax-loose-steady" "$MF"
  l_runs "hydra-MF warns once of coefficient-relaxation < 1 in the loose mode, MOSE steady" \
    "$SCRATCH/relax-loose-steady" 1 \
    "coefficient-relaxation = 0.25000 while FUSS advances in physical time (MOSE steady between the exchanges)"
fi
if l_deck relax-loose-own 0.25 true true; then
  run_deck "$SCRATCH/relax-loose-own" "$MF"
  l_runs "hydra-MF warns once of coefficient-relaxation < 1 in the loose mode, MOSE on its step" \
    "$SCRATCH/relax-loose-own" 1 \
    "coefficient-relaxation = 0.25000 while FUSS advances in physical time (MOSE in physical time on its own step)"
fi
if l_deck relax-loose-one 1 true true; then
  run_deck "$SCRATCH/relax-loose-one" "$MF"
  l_runs "hydra-MF does not warn with coefficient-relaxation = 1 in the loose mode" "$SCRATCH/relax-loose-one" 0
fi
if l_deck relax-loose-none none true true; then
  run_deck "$SCRATCH/relax-loose-none" "$MF"
  l_runs "hydra-MF does not warn without coefficient-relaxation in the loose mode" "$SCRATCH/relax-loose-none" 0
fi
if l_deck relax-loose-fuss-steady 0.25 false false; then
  run_deck "$SCRATCH/relax-loose-fuss-steady" "$MF"
  check "hydra-MF: FUSS refuses its pyrolysis on its local steps, so the factor never acts on a steady solid" \
    "$SCRATCH/relax-loose-fuss-steady" "pyrolysis requires a time-accurate run"
fi

# (22)-(26) hydra-MF: a key of the coupled ablating wall set in a run without one, on copies of the plate of
# test/MF/flatplate-Tw/ks_kf_4000 (FUSS 103 faces only), one coupling step, one key per run
PLATE=$ROOT/test/MF/flatplate-Tw/ks_kf_4000
# k_deck <name> [<line>]: the copy (links followed), one coupling step, and [HYDRA-Ablation] with that line if given
k_deck () {
  local D=$SCRATCH/$1
  mkdir -p "$D" && cp -rL "$PLATE/input.ini" "$PLATE/INPUT" "$PLATE/MESH" "$D/"
  sed -i 's/\r$//; s/^N-coupling = 200000$/N-coupling = 1/' "$D/input.ini"   # the plate's file has CRLF line ends
  if [ $# -gt 1 ]; then printf '\n[HYDRA-Ablation]\n%s\n' "$2" >> "$D/input.ini"; fi
  grep -q '^N-coupling = 1$' "$D/input.ini" || { echo "FAIL  $1: the deck's edit did not land"; rc=1; }
}
for l in "env-dump = e.txt|env-dump is set, but" \
         "wall-pressure-file = p.dat|wall-pressure-file is set, but" \
         "coefficient-relaxation = 0.8|coefficient-relaxation is not 1, but" \
         "handover-dump = h.txt|handover-dump is set, but" \
         "stage-iterations = 5|stage-iterations is not its default (30), but"; do
  kv=${l%%|*}; k=${kv%% *}
  k_deck "no307-$k" "$kv"
  run_deck "$SCRATCH/no307-$k" "$MF"
  check "hydra-MF refuses $k without a coupled ablating wall" "$SCRATCH/no307-$k" "${l#*|}"
done
k_deck no307-none
run_deck "$SCRATCH/no307-none" "$MF"
if [ "$(cat "$SCRATCH/no307-none/exit")" = 0 ] && ! grep -q '\[ERROR' "$SCRATCH/no307-none/run.log"; then
  echo "PASS  hydra-MF runs the plate without these keys (exit 0)"
else
  echo "FAIL  hydra-MF does not run the plate without these keys (exit $(cat "$SCRATCH/no307-none/exit"))"; rc=1
fi

# (27)-(30) hydra-MF: [HYDRA-Ablation] stage-iterations on this deck (MOSE and FUSS stage by stage), one coupling step
# i_deck <name> [<value>]: a copy of the deck, one coupling step, and stage-iterations = <value> if given
i_deck () {
  local D=$SCRATCH/$1
  python3 "$HERE/generate.py" "$D" > /dev/null || { echo "FAIL  generate.py"; exit 1; }
  sed -i 's/^N-coupling = 600$/N-coupling = 1/' "$D/input.ini"
  grep -q '^N-coupling = 1$' "$D/input.ini" || { echo "FAIL  $1: the deck's edit did not land"; rc=1; }
  if [ $# -gt 1 ]; then
    sed -i "s/^wall-file \(.*\)$/wall-file \1\nstage-iterations = $2/" "$D/input.ini"
    grep -qxF -- "stage-iterations = $2" "$D/input.ini" || { echo "FAIL  $1: the deck's key did not land"; rc=1; }
  elif grep -q '^stage-iterations' "$D/input.ini"; then
    echo "FAIL  $1: the deck sets stage-iterations itself"; rc=1
  fi
}
for v in -1 2.5; do
  i_deck "iterations$v" "$v"
  run_deck "$SCRATCH/iterations$v" "$MF"
  check "hydra-MF refuses stage-iterations = $v" "$SCRATCH/iterations$v" "stage-iterations must be one integer >= 0"
done
# i_runs <name> <case-dir> <yes|no>: the step runs, and its report line carries the iteration's counts or not
i_runs () {
  local e l c=no; e=$(cat "$2/exit"); l=$(grep -F '[hydra 307] step' "$2/run.log" | tail -1)
  case "$l" in *"iter max"*) c=yes;; esac
  if [ "$e" = 0 ] && ! grep -q '\[ERROR' "$2/run.log" && [ -n "$l" ] && [ $c = "$3" ]; then
    echo "PASS  $1 (exit 0)"
  else
    echo "FAIL  $1 (exit $e, report line: ${l:-none}): $(grep -m1 '\[ERROR\]' "$2/run.log" | sed 's/^ *//')"; rc=1
  fi
}
i_deck iterations0 0
run_deck "$SCRATCH/iterations0" "$MF"
i_runs "hydra-MF runs stage-iterations = 0 with one exchange per stage: no counts on the report line" "$SCRATCH/iterations0" no
i_deck iterations-default
run_deck "$SCRATCH/iterations-default" "$MF"
i_runs "hydra-MF iterates the exchange without the key: the counts on the report line" "$SCRATCH/iterations-default" yes

[ $rc = 0 ] && echo PASS || echo FAIL
exit $rc
