#!/bin/bash
# time-order.sh <hydra_AF> <run-dir> [scheme ...]: the order in time of the coupled ARES + FUSS step, as
# test/MF/flatplate-Tw/time-order/time-order.sh for MOSE + FUSS.
# ks_kf_40, run time-accurately from its initial field to t = 1e-4 s with each scheme in both solvers, at the step of
# CFL 0.4 (ARES) and VNN 0.2 (FUSS), then at its half, quarter and eighth. ARES's reconstruction is first order: a
# limiter (minmod) is not smooth, and caps the order of any Runge-Kutta scheme before round-off does. No IRS (ARES and
# FUSS refuse it in a time-accurate run), primitive variables (ARES refuses the preconditioning there). The differences
# of the wall temperature between successive runs shrink by 2^p for a scheme of order p (time-order.py).
# Default schemes: euler RK2 RK3. THREADS (default 8) per run.
exe=${1:?usage: time-order.sh <hydra_AF> <run-dir> [scheme ...]}; out=${2:?usage: time-order.sh <hydra_AF> <run-dir> [scheme ...]}
shift 2; schemes=${*:-euler RK2 RK3}
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); src=$here/../ks_kf_40
key() {  # key <ini> <section> <key> <value>: one key of a section, replaced or added
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1" > "$1.tmp" && mv "$1.tmp" "$1"
}
for scheme in $schemes; do
  for n in 1 2 4 8; do
    d=$out/$scheme-$n; rm -rf "$d"; mkdir -p "$d"; cp -rL "$src/INPUT" "$src/MESH" "$d/"
    tr -d '\r' < "$src/input.ini" > "$d/input.ini"; i=$d/input.ini
    key $i HYDRA-Parameters time-accurate true; key $i HYDRA-Parameters time-threshold 1e-4
    key $i HYDRA-Parameters N-coupling 100000000; key $i HYDRA-IO coupling-diter 100000000
    key $i HYDRA-IO coupling-overwrite true
    for s in ARES FUSS; do
      key $i $s-Numerics time-scheme $scheme; key $i $s-Numerics irs false; key $i $s-IO sol-diter 100000000
    done
    key $i ARES-Numerics irs-beta 0                 # ARES: IRS is on whenever irs-beta > 0 (no irs switch)
    key $i ARES-Numerics space-reconstruction first-order
    key $i ARES-Numerics cfl "$(python3 -c "print(0.4/$n)")"; key $i ARES-Numerics vnn "$(python3 -c "print(0.4/$n)")"
    key $i FUSS-Numerics vnn "$(python3 -c "print(0.2/$n)")"
    (cd "$d" && mkdir -p OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited &&
     OMP_NUM_THREADS=${THREADS:-8} "$exe" > run.log 2>&1) || echo "$scheme-$n: the run failed, see $d/run.log"
  done
  python3 "$here/time-order.py" "$out" "$scheme"
done
