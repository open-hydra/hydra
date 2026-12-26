#!/bin/bash
# check.sh <run-dir> <exe>
# MOSE and ICE sharing each time step on 1, 2, 4 and 5 MPI ranks (an MPI build of hydra-MI2): ice-burnout's cloud burns
# and burns out, its removals handed to the gas, on mpi-ice's four blocks at 400 K and 450 K (mpi-ice's mesh, boundary
# and initial files; ice-burnout's input.ini and its phase, coupling and property files; the gas files of the two are
# the same), MOSE and ICE advancing together as in shared-step's burnout leg (one cycle, one iteration of each per
# coupling step, to 6 ms, ICE's step at most 10 us). Claims (rank_legs of checklib.sh): run, rank, same, as mpi-ice,
# the balances of the run included (rank-files.txt).
# MI2_MPIEXEC names the launcher (default mpiexec); one thread per rank unless OMP_NUM_THREADS is set.
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
# key <dir> <section> <key> <value>: the key of input.ini set (added at the end of the section when absent)
key() {
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  awk -v s="[$2]" -v k="$3" '/^\[/ {in_s = ($0 == s)} in_s && $1 == k {n++} END {exit n != 1}' "$1/input.ini" ||
    ko "$(basename "$1"): [$2] $3 could not be set"
}
d=$run/deck; rm -rf "$d"; mkdir -p "$d/INPUT"
cp -rpL "$cases/mpi-ice/MESH" "$d/"
for f in gas-bc.txt part-bc.txt gas-ic.tec part-ic.tec; do cp -pL "$cases/mpi-ice/INPUT/$f" "$d/INPUT/"; done
for f in gas-composition.txt gas-phase.txt gas-thermo.dat gas-transport.dat; do
  cmp -s "$cases/mpi-ice/INPUT/$f" "$cases/ice-burnout/INPUT/$f" || ko "deck: $f of mpi-ice and ice-burnout differ"
  cp -pL "$cases/mpi-ice/INPUT/$f" "$d/INPUT/"
done
for f in part-coupling.txt part-phase.txt part-properties.dat; do cp -pL "$cases/ice-burnout/INPUT/$f" "$d/INPUT/"; done
cp -pL "$cases/ice-burnout/input.ini" "$d/"
key "$d" HYDRA-Parameters N-coupling 100000
key "$d" HYDRA-Parameters MOSE-iter 1
key "$d" HYDRA-Parameters ICE-iter 1
key "$d" HYDRA-Parameters time-threshold 6.0e-3
key "$d" ICE-Numerics dt-max 1.0e-5
for s in MOSE ICE; do key "$d" $s-IO sol-diter 1000000000; key "$d" $s-IO shell-diter 100; done
rank_legs '' "$d" 4 "$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)/rank-files.txt" 2 4 5
finish
