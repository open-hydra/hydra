#!/bin/bash
#===============================================================================
#  test/coupled-307-n2stag/regen_refs.sh [scratch-root] [MOSE executable] [threads] [--install] [--no-run]
#
#  Rebuilds the two references of the case (runs 1 and 2) and compares them with the committed
#  ones:
#   ref/gas-ic.steady.tec.gz             the steady run with the wall isothermal at 300 K (generate.py --mose 302:300):
#                                        its OUTPUT/field.tec, gzip -n;
#   ref/plate-ablation-wall.adiabatic.dat hydra's tools/hr_producer.py prepare on the deck (generate.py), the steady
#                                        adiabatic run, produce.
#   ref/plate-wall-pressure.adiabatic.dat the same produce's --pw-file: the adiabatic run's wall p_w per face, which
#                                        hydra hands FUSS as [HYDRA-Ablation] wall-pressure-file.
#  Each run has two phases with a rebuilt field between them. Phase 1 starts from the uniform inflow state (--start)
#  with first-order reconstruction for FO_ITER iterations: from that state the case's MUSCL does not converge (the wall
#  stops a gas moving at 100 m/s, a water hammer of rho a V ~ 10 kPa, and the residual grows from ~4000 iterations on;
#  first-order damps it). Phase 1 leaves two transients that pseudo-time clears only over 1e4-1e5 iterations (the local
#  time step is set by the speed of sound, a/dy >> nu/dy^2 at the wall): the boundary layer, still growing, and the gas
#  the wall stopped first, with excess entropy on the stagnation line (+15 K at the same pressure). similarity.py ic
#  rebuilds the field: the outer flow at the inflow's total enthalpy, the boundary layer below 3 mm the planar
#  similarity solution on the case's tables at the wall's temperature (300 K; the adiabatic wall at T_e), beta BETA_IC
#  (the edge's velocity gradient on this mesh, 3124-3160 1/s with the 404 inlet). Phase 2 runs the case's numerics
#  (generate.py's MOSE_NUM, MUSCL) from that field, twice: RELAX_ITER iterations (the pressure level drops by ~400 Pa
#  from first order's, and the gas that barely moves near the stagnation point cools with it, -3.6 K), then, from that
#  field rebuilt again, the reference runs, STEADY_ITER iterations on the 300-K wall and ADIA_ITER on the adiabatic
#  one, with two probes every PROBE_DITER iterations: the stagnation line's wall cell (its T sets q_w) and the edge
#  point x 3.125 mm, y 3.02 mm (u = beta x). MUSCL with minmod rings at the stagnation wall (period ~190
#  iterations at a 300-K wall, ~280 at 2000 K). With the inlet 404 (generate.py) the oscillation decays: wall p
#  +-0.63 -> +-0.05 kPa over 20000 iterations at 1000 K. With 408's inlet, it grew on every isothermal wall: +-0.6 -> +-2.6 kPa over 20000
#  at 1000 K, +-0.35 -> +-1.3 kPa at 300 K. The boundary layer relaxes
#  with an e-fold of ~7500 iterations (the near-wall pseudo-time is acoustic-limited), so both runs take ADIA_ITER =
#  STEADY_ITER iterations. Every gated number is a mean over the last WIN iterations (~10 periods), never one sample.
#  Gates:
#   steady     settled: (T_1 - T_w)'s mean moves by at most 1e-3 relative from the WIN iterations before; q_w at the
#              stagnation face, G (T_1 - T_w)_mean with G = q_w/(T_1 - T_w) of the last field, within 1e-2 of
#              similarity.py's at the measured beta and edge pressure (MOSE's mean matches it within 1 % on this mesh);
#              the snapshot q_w and beta reported;
#   adiabatic  settled: T_1's mean moves by at most 1e-3 relative from the WIN iterations before;
#   P3         h(T_1 mean) on the adiabatic wall is the inflow's total enthalpy h_0 within 1e-3 relative (the kinetic
#              part V^2/2 is 1.1e-3 h_0; at the first face u_e^2/2 is ~3 J/kg). The wall-file is the last field's, a
#              sample of the oscillation: its stagnation h_r is h(T_1) of that iteration, and its offset from h_0 is
#              reported, not gated (1.0e-3 at the top of the cycle in a 20000-iteration run with 408). h_0 is
#              h(N2, 4000 K) + V^2/2 with V = 100 m/s; with 404 the inflow speed is a result (~98.7 m/s at the
#              inlet's ~102.6 kPa), which moves h_0 by 2.8e-5.
#  Each run also reports its decay: half the peak-to-peak wall p per 5000-iteration window and the last/first ratio.
#  The MOSE runs go side by side, each on [threads] threads (default 2: ref/ was made at 2, and another count may
#  move it at round-off). Compared: every number of the field (the
#  header lines skipped) and every row of the wall-file (h_r, q_rad, y) to 1e-12 relative; another thread count may
#  move them at round-off. --install copies the new files over the committed ones when every check passed; --no-run
#  takes the runs already in [scratch-root] (steady/, deck/, adiabatic/).
#  The MOSE executable: a standalone build of the commit src/lib/MOSE is at, on this checkout's libraries
#  (test/coupled-307/regen_hr.sh says how). Defaults: scratch /tmp/coupled-307-n2stag-refs-$USER, MOSE
#  <checkout>/src/lib/MOSE/bin/MOSE. Prints PASS/FAIL lines; exits non-zero on a failure.
#===============================================================================
set -u
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
ROOT=$(cd "$HERE/../.." && pwd)
SCRATCH=${1:-/tmp/coupled-307-n2stag-refs-$USER}
MOSE=${2:-$ROOT/src/lib/MOSE/bin/MOSE}
NT=${3:-2}
shift $(( $# < 3 ? $# : 3 ))
INSTALL=0; RUN=1
for a in "$@"; do
  case $a in --install) INSTALL=1 ;; --no-run) RUN=0 ;; *) echo "FAIL  unknown option $a"; exit 1 ;; esac
done
TOOL=$ROOT/tools/hr_producer.py
REF_IC=$HERE/ref/gas-ic.steady.tec.gz
REF_HR=$HERE/ref/plate-ablation-wall.adiabatic.dat
REF_PW=$HERE/ref/plate-wall-pressure.adiabatic.dat

run_mose () {   # run_mose <dir>: MOSE standalone in <dir>, judged by its log (MOSE exits 0 on "NaN or p<0 detected")
  ( cd "$1" || exit 9
    mkdir -p OUTPUT
    ulimit -s unlimited
    OMP_NUM_THREADS=$NT KMP_STACKSIZE=100M OMP_STACKSIZE=100M "$MOSE" > run.log 2>&1 )
}
FO_ITER=10000
RELAX_ITER=3000
STEADY_ITER=20000
ADIA_ITER=20000
PROBE_DITER=10
WIN=2000
BETA_IC=3200
fo () {   # fo <dir>: phase 1, first-order reconstruction for FO_ITER iterations, the field written at the end
  sed -i -e "s/^space-reconstruction *= *MUSCL/space-reconstruction  = first-order/" \
         -e "s/^iter-threshold *= *[0-9]*/iter-threshold = $FO_ITER/" -e "s/^res-threshold *= *[0-9.eE+-]*/res-threshold = 1.0e-30/" \
         "$1/input.ini"
  grep -q '^sol-diter' "$1/input.ini" && sed -i "s/^sol-diter *= *[0-9]*/sol-diter     = $FO_ITER/" "$1/input.ini" \
    || sed -i "s/^res-diter     = 10$/res-diter     = 10\nsol-diter     = $FO_ITER/" "$1/input.ini"
}
mu () {   # mu <dir>: phase 2, the case's numerics for MU_ITER iterations; two probes every PROBE_DITER iterations
  sed -i -e "s/^iter-threshold *= *[0-9]*/iter-threshold = $MU_ITER/" -e "s/^res-threshold *= *[0-9.eE+-]*/res-threshold = 1.0e-30/" \
         "$1/input.ini"
  grep -q '^sol-diter' "$1/input.ini" && sed -i "s/^sol-diter *= *[0-9]*/sol-diter     = 5000/" "$1/input.ini" \
    || sed -i "s/^res-diter     = 10$/res-diter     = 10\nsol-diter     = 5000/" "$1/input.ini"
  # wall1: the wall cell of the stagnation line (its T sets q_w); edge: x 3.125 mm, y 3.02 mm (u = beta x)
  python3 - "$1/input.ini" "$PROBE_DITER" <<'PY'
import sys
p, n = sys.argv[1], sys.argv[2]; s = open(p).read()
probes = ("[MOSE-Probes]\nprobe1 = wall1\nprobe2 = edge\n\n"
          "[wall1]\nvariables      = T u v p\nindex-position = 1 1 1 1\nditer          = %s\n\n"
          "[edge]\nvariables      = u v p T\nindex-position = 1 3 52 1\nditer          = %s\n\n[MOSE-IO]" % (n, n))
assert s.count("[MOSE-IO]") == 1, p
open(p, "w").write(s.replace("[MOSE-IO]", probes))
PY
}
if [ $RUN = 1 ]; then
  [ -x "$MOSE" ] || { echo "FAIL  no MOSE executable $MOSE"; exit 1; }
  rm -rf "$SCRATCH"; mkdir -p "$SCRATCH"
  python3 "$HERE/generate.py" "$SCRATCH/steady-fo" --mose 302:300 --start > /dev/null || { echo "FAIL  generate.py --mose"; exit 1; }
  fo "$SCRATCH/steady-fo"
  python3 "$HERE/generate.py" "$SCRATCH/deck-fo" --start > /dev/null || { echo "FAIL  generate.py"; exit 1; }
  python3 "$TOOL" prepare "$SCRATCH/deck-fo" "$SCRATCH/adiabatic-fo" --iter $FO_ITER --res 1e-30 > /dev/null \
    || { echo "FAIL  prepare"; exit 1; }
  fo "$SCRATCH/adiabatic-fo"
  run_mose "$SCRATCH/steady-fo" & run_mose "$SCRATCH/adiabatic-fo" & wait
  for d in steady-fo adiabatic-fo; do
    [ -s "$SCRATCH/$d/OUTPUT/field.tec" ] && grep -q "Elapsed" "$SCRATCH/$d/run.log" \
      && ! grep -q "NaN\|ERROR" "$SCRATCH/$d/run.log" \
      || { echo "FAIL  phase 1, the $d run: $(grep -m1 "NaN\|ERROR" "$SCRATCH/$d/run.log")"; exit 1; }
  done
  # phase 2a: the rebuilt field relaxes its pressure for RELAX_ITER iterations; 2b: rebuilt again, MU_ITER iterations
  phase2 () {   # phase2 <tag> <steady-from> <adiabatic-from> <steady iterations> <adiabatic iterations>
    python3 "$HERE/similarity.py" ic "$2" "$SCRATCH/steady$1-ic.tec" $BETA_IC 300 > /dev/null \
      || { echo "FAIL  similarity.py ic, steady$1"; exit 1; }
    python3 "$HERE/similarity.py" ic "$3" "$SCRATCH/adiabatic$1-ic.tec" $BETA_IC 1e4 > /dev/null \
      || { echo "FAIL  similarity.py ic, adiabatic$1"; exit 1; }
    python3 "$HERE/generate.py" "$SCRATCH/steady$1" --mose 302:300 --gas-ic "$SCRATCH/steady$1-ic.tec" > /dev/null \
      || { echo "FAIL  generate.py --mose --gas-ic"; exit 1; }
    MU_ITER=$4 mu "$SCRATCH/steady$1"
    python3 "$HERE/generate.py" "$SCRATCH/deck$1" --gas-ic "$SCRATCH/adiabatic$1-ic.tec" > /dev/null \
      || { echo "FAIL  generate.py --gas-ic"; exit 1; }
    python3 "$TOOL" prepare "$SCRATCH/deck$1" "$SCRATCH/adiabatic$1" --iter $5 --res 1e-30 > /dev/null \
      || { echo "FAIL  prepare"; exit 1; }
    MU_ITER=$5 mu "$SCRATCH/adiabatic$1"
    run_mose "$SCRATCH/steady$1" & run_mose "$SCRATCH/adiabatic$1" & wait
  }
  phase2 -relax "$SCRATCH/steady-fo/OUTPUT/field.tec" "$SCRATCH/adiabatic-fo/OUTPUT/field.tec" $RELAX_ITER $RELAX_ITER
  for d in steady-relax adiabatic-relax; do
    [ -s "$SCRATCH/$d/OUTPUT/field.tec" ] && grep -q "Elapsed" "$SCRATCH/$d/run.log" \
      && ! grep -q "NaN\|ERROR" "$SCRATCH/$d/run.log" \
      || { echo "FAIL  phase 2a, the $d run: $(grep -m1 "NaN\|ERROR" "$SCRATCH/$d/run.log")"; exit 1; }
  done
  phase2 "" "$SCRATCH/steady-relax/OUTPUT/field.tec" "$SCRATCH/adiabatic-relax/OUTPUT/field.tec" $STEADY_ITER $ADIA_ITER
fi
rc=0
for d in steady adiabatic; do
  if grep -q "NaN\|ERROR" "$SCRATCH/$d/run.log" || ! grep -q "Elapsed" "$SCRATCH/$d/run.log" \
     || [ ! -s "$SCRATCH/$d/OUTPUT/field.tec" ]; then
    echo "FAIL  the $d run: $(grep -m1 "NaN\|ERROR" "$SCRATCH/$d/run.log")"; rc=1
  fi
  echo "      $d run, last residual row: $(tail -n1 "$SCRATCH/$d/OUTPUT/residual-history.dat" | tr -s ' ')"
done
[ $rc = 0 ] || exit 1
python3 - "$SCRATCH" "$WIN" "$HERE/similarity.py" <<'PY' || rc=1
import os, re, subprocess, sys
# Means over the last WIN iterations of the probes (~10 periods of the stagnation wall's oscillation); see the header.
S, WIN, SIM = sys.argv[1], int(sys.argv[2]), sys.argv[3]
X_EDGE, TW = 3.125e-3, 300.0
ok = True
mean = lambda a: sum(a) / len(a)
def probe(run, name):
    return [[float(x) for x in l.split()] for l in open(os.path.join(S, run, "OUTPUT", name + ".txt")) if l.strip()]
def windows(rows):
    n = int(rows[-1][0])
    return n, [r for r in rows if r[0] > n - WIN], [r for r in rows if n - 2 * WIN < r[0] <= n - WIN]
def stag_qw(path):                               # q_w of the first face of the wall zone of MOSE's wall.tec
    vals, names = [], None
    for l in open(path):
        t = l.strip()
        if t.upper().startswith("VARIABLES"):
            names = t.split("=", 1)[1].split()
            continue
        if not t or t[0].isalpha():
            continue
        vals.extend(float(v) for v in t.split())
    off = 3 * 82 + 40 * (names.index("qw") - 3)
    return abs(vals[off])
# steady: q_w against the similarity solution
w = probe("steady", "wall1"); e = probe("steady", "edge")
n, last, before = windows(w)
if len(before) < 2 or n != int(w[-1][0]):
    print("FAIL  steady run: %d wall1 samples in the last two windows of %d iterations" % (len(last) + len(before), WIN))
    ok = False
else:
    dT = mean([r[1] - TW for r in last]); dT0 = mean([r[1] - TW for r in before])
    good = abs(dT - dT0) / dT <= 1e-3
    ok &= good
    print("%s  steady run settled: (T_1 - T_w) mean %.4f K (iterations %d-%d), %.3e relative from the %d before (<= 1e-3)"
          % ("PASS" if good else "FAIL", dT, int(last[0][0]), n, abs(dT - dT0) / dT, WIN))
    G = stag_qw(os.path.join(S, "steady", "OUTPUT", "wall.tec")) / (w[-1][1] - TW)
    _, el, _ = windows(e)
    beta, pe = mean([r[1] for r in el]) / X_EDGE, mean([r[3] for r in el])
    out = subprocess.run([sys.executable, SIM, "qw", "%.6g" % beta, "%.6g" % pe, "%g" % TW], stdout=subprocess.PIPE, universal_newlines=True).stdout
    m = re.search(r"q_w ([0-9.eE+-]+) W/m2", out)
    if not m:
        print("FAIL  similarity.py qw printed no q_w"); ok = False
    else:
        qs = float(m.group(1)); q = G * dT
        good = abs(q / qs - 1.0) <= 1e-2
        ok &= good
        print("%s  steady run: stagnation q_w mean %.5e W/m2 (G %.1f W/(m2 K) x (T_1 - T_w) %.4f K, iterations %d-%d)"
              " vs the similarity solution's %.5e at beta %.1f 1/s, p_e %.1f Pa: %+.3e (<= 1e-2)"
              % ("PASS" if good else "FAIL", q, G, dT, int(last[0][0]), n, qs, beta, pe, q / qs - 1.0))
        print("      steady run: snapshot q_w %+.3e from the mean; samples within %.2e of the mean"
              % ((w[-1][1] - TW) / dT - 1.0, max(abs(r[1] - TW - dT) for r in last) / dT))
# adiabatic: settled
w = probe("adiabatic", "wall1"); e = probe("adiabatic", "edge")
n, last, before = windows(w)
if len(before) < 2:
    print("FAIL  adiabatic run: too few wall1 samples"); ok = False
else:
    a, b = mean([r[1] for r in before]), mean([r[1] for r in last])
    good = abs(b - a) / b <= 1e-3
    ok &= good
    _, el, _ = windows(e)
    print("%s  adiabatic run settled: T_1 mean %.4f K (iterations %d-%d), %.3e relative from the %d before (<= 1e-3);"
          " samples within %.2e; beta %.1f 1/s" % ("PASS" if good else "FAIL", b, int(last[0][0]), n, abs(b - a) / b,
          WIN, max(abs(r[1] - b) for r in last) / b, mean([r[1] for r in el]) / X_EDGE))
    open(os.path.join(S, "adiabatic-T1-mean.txt"), "w").write("%.10f\n" % b)
for run in ("steady", "adiabatic"):
    w = probe(run, "wall1")
    env = []
    for lo in range(0, int(w[-1][0]), 5000):
        p = [r[4] for r in w if lo < r[0] <= lo + 5000]
        if p:
            env.append(0.5 * (max(p) - min(p)))
    print("      %s run: wall p half peak-to-peak per 5000 iterations %s Pa; last/first %.3g"
          % (run, " ".join("%.0f" % v for v in env), env[-1] / env[0]))
sys.exit(0 if ok else 1)
PY
NEW_IC=$SCRATCH/gas-ic.steady.tec.gz
gzip -n -c "$SCRATCH/steady/OUTPUT/field.tec" > "$NEW_IC"
NEW_HR=$SCRATCH/plate-ablation-wall.adiabatic.dat
NEW_PW=$SCRATCH/plate-wall-pressure.adiabatic.dat
python3 "$TOOL" produce "$SCRATCH/deck" "$SCRATCH/adiabatic" -o "$NEW_HR" --pw-file "$NEW_PW" > /dev/null \
  || { echo "FAIL  produce"; exit 1; }
python3 - "$NEW_IC" "$REF_IC" "$NEW_HR" "$REF_HR" "$SCRATCH/deck/INPUT/gas-thermo.dat" "$SCRATCH/adiabatic-T1-mean.txt" \
  "$NEW_PW" "$REF_PW" <<'PY' || rc=1
import gzip, os, sys
new_ic, ref_ic, new_hr, ref_hr, thermo, t1file, new_pw, ref_pw = sys.argv[1:9]
ok = True
def nums(path):
    out = []
    for l in gzip.open(path, "rt"):
        t = l.split()
        if not t or t[0][0].isalpha():          # TITLE, VARIABLES, ZONE, DATASETAUXDATA and other header lines
            continue
        out.extend(float(v) for v in t)
    return out
def rel(a, b):
    return abs(a - b) / max(abs(b), 1e-300) if b != 0.0 else abs(a)
if os.path.exists(ref_ic):
    a, b = nums(new_ic), nums(ref_ic)
    w = max((rel(x, y) for x, y in zip(a, b)), default=0.0)
    good = len(a) == len(b) and w <= 1e-12
    print("%s  steady field: %d numbers (committed %d), worst %.3e relative (<= 1e-12)"
          % ("PASS" if good else "FAIL", len(a), len(b), w))
    ok &= good
else:
    print("      no committed %s: nothing to compare" % os.path.basename(ref_ic))
rows = lambda p: [l.split() for l in open(p) if l.strip() and not l.startswith("//") and not l.startswith("#")]
new = rows(new_hr)
if os.path.exists(ref_hr):
    ref = rows(ref_hr)
    bad = [n for n, (a, b) in enumerate(zip(new, ref)) if a[:5] != b[:5] or len(a) != len(b)
           or any(rel(float(x), float(y)) > 1e-12 for x, y in zip(a[5:], b[5:]))]
    w = max((rel(float(x), float(y)) for a, b in zip(new, ref) for x, y in zip(a[5:], b[5:])), default=0.0)
    good = len(new) == len(ref) and not bad
    print("%s  wall-file: %d rows (committed %d), %d differ beyond 1e-12 relative; worst %.3e"
          % ("PASS" if good else "FAIL", len(new), len(ref), len(bad), w))
    ok &= good
else:
    print("      no committed %s: nothing to compare" % os.path.basename(ref_hr))
newp = rows(new_pw)
good = len(newp) == len(new) and [r[:5] for r in newp] == [r[:5] for r in new] and all(float(r[5]) > 0 for r in newp)
ok &= good
print("%s  wall-pressure file: %d faces in the wall-file's order, p_w %.3f..%.3f Pa"
      % ("PASS" if good else "FAIL", len(newp), min(float(r[5]) for r in newp), max(float(r[5]) for r in newp)))
if os.path.exists(ref_pw):
    refp = rows(ref_pw)
    bad = [n for n, (a, b) in enumerate(zip(newp, refp)) if a[:5] != b[:5] or rel(float(a[5]), float(b[5])) > 1e-12]
    w = max((rel(float(a[5]), float(b[5])) for a, b in zip(newp, refp)), default=0.0)
    good = len(newp) == len(refp) and not bad
    print("%s  wall-pressure file: %d rows (committed %d), %d differ beyond 1e-12 relative; worst %.3e"
          % ("PASS" if good else "FAIL", len(newp), len(refp), len(bad), w))
    ok &= good
else:
    print("      no committed %s: nothing to compare" % os.path.basename(ref_pw))
h0 = 4.646581e6                                  # h(N2, 4000 K) + V^2/2 of the inflow, generate.py's design print
tab = []                                         # the deck's N2 table (its first zone): T, cp, h
for l in open(thermo):
    t = l.split()
    if not t:
        continue
    if t[0].upper().startswith("ZONE") and tab:
        break
    if t[0][0].isdigit():
        tab.append((float(t[0]), float(t[2])))
def h_of(T):
    k = next(i for i in range(1, len(tab)) if tab[i][0] >= T)
    (t0, h0_), (t1, h1) = tab[k - 1], tab[k]
    return h0_ + (h1 - h0_) * (T - t0) / (t1 - t0)
if os.path.exists(t1file):
    t1 = float(open(t1file).read())
    good = rel(h_of(t1), h0) <= 1e-3
    print("%s  P3: h(T_1 mean %.4f K) of the adiabatic wall %.6e J/kg vs h_0 %.6e: %.3e relative (<= 1e-3)"
          % ("PASS" if good else "FAIL", t1, h_of(t1), h0, rel(h_of(t1), h0)))
else:
    print("FAIL  P3: no adiabatic T_1 mean (the settle check did not run)")
    good = False
ok &= good
stag = min(new, key=lambda r: int(r[1]))
print("      the wall-file's stagnation face (%s): h_r %.6e J/kg, %+.3e from h_0 (one sample of the oscillation)"
      % (" ".join(stag[:5]), float(stag[5]), float(stag[5]) / h0 - 1.0))
sys.exit(0 if ok else 1)
PY
if [ $INSTALL = 1 ] && [ $rc = 0 ]; then
  mkdir -p "$HERE/ref"
  cp "$NEW_IC" "$REF_IC" && cp "$NEW_HR" "$REF_HR" && cp "$NEW_PW" "$REF_PW" \
    && echo "      installed $REF_IC, $REF_HR, $REF_PW"
elif [ $INSTALL = 1 ]; then
  echo "      not installed: a check failed"
fi
[ $rc = 0 ] && echo PASS || echo FAIL
exit $rc
