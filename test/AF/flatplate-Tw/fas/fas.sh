#!/bin/bash
# fas.sh <hydra_AF> <run-dir> [k ...]: the coupled FAS cycle of hydra-AF ([HYDRA-Multigrid] cycle) on the steady plates.
# Each ks_kf_<k> (default 40 400 4000) on 2 grid levels with the W cycle (pre 2, post 0, coarse 1) and FUSS on
# conservative variables (FUSS's FAS needs them), every other key as in its deck; the level-2 boundary files are
# ATLAS's (MG-levels = 2) in ../common. Each run goes to the deck's res-threshold from the deck's initial fields;
# fas.py then compares its wall temperature with the frozen single-level reference and prints the steps it took
# (docs/vv/conjugate-flat-plate.md: about 60 000 against 170 000-200 000 on one level).
# THREADS (default 3) per run; NCOUPLE (optional) caps the coupling steps, for a short check.
exe=${1:?usage: fas.sh <hydra_AF> <run-dir> [k ...]}; out=${2:?usage: fas.sh <hydra_AF> <run-dir> [k ...]}
shift 2; cases=${*:-40 400 4000}
exe=$(cd "$(dirname "$exe")" && pwd)/$(basename "$exe")
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
key() {  # key <ini> <section> <key> <value>: one key of a section, replaced or added
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1" > "$1.tmp" && mv "$1.tmp" "$1"
}
for k in $cases; do
  src=$here/../ks_kf_$k; d=$out/ks_kf_$k
  rm -rf "$d"; mkdir -p "$d/OUTPUT"; cp -rL "$src/INPUT" "$src/MESH" "$d/"
  cp -p "$here/../common/fluid-bc2.txt" "$here/../common/plate-bc2.txt" "$d/INPUT/"
  tr -d '\r' < "$src/input.ini" | awk '/^\[HYDRA-IO\]/ {print "[HYDRA-Multigrid]\nlevels      = 2\nlevel1-iter = 1000000\n" \
      "level2-iter = 1\ncycle       = w\npre-iter    = 2\npost-iter   = 0\ncoarse-iter = 1\n"} {print}' > "$d/input.ini"
  i=$d/input.ini
  key $i FUSS-Numerics integration-variables cons
  [ -n "$NCOUPLE" ] && key $i HYDRA-Parameters N-coupling "$NCOUPLE"
  (cd "$d" && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited &&
   OMP_NUM_THREADS=${THREADS:-3} "$exe" > run.log 2>&1) || echo "ks_kf_$k: the run failed, see $d/run.log"
done
python3 "$here/fas.py" "$out" $cases
