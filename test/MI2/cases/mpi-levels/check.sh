#!/bin/bash
# check.sh <run-dir> <exe> [legs]
# MOSE's grid levels on MPI ranks (an MPI build of hydra-MI2). The deck of this folder is ice-exchange cut into two
# blocks along x, of 8 and 12 cells (test/MI2/make_blocks.py), block 1 at 1.2 atm and 400 K, block 2 at 1 atm and 450 K,
# steady, [MOSE-Multigrid] levels = 3: 100 iterations on level 3, 100 on level 2, then the finest grid under a W cycle.
# Every run on 2 ranks, each rank one block, must be that of one rank byte for byte (ice, igloo, euler, gen: block 1 on
# rank 0 and block 2 on rank 1 by a map, so that rank 0 takes the last block's totals and the sums over the blocks from
# rank 1); with IGLOO, the report from the third coupling step on (rank_compare.py --steps-from 3): a parcel of another
# rank's block is handed over once (IGLOO's hand-over line: the most of one parcel 1), so the first sweep is not one
# rank's, and a step's report, printed before the step's sweep, carries the sources of the sweep before (step 2's
# igloo-to-gas line alone differs). Claims:
#  run, rank, same : MOSE alone, as mpi-ice (rank_legs of checklib.sh), with the coupling report (rep-, the files and
#                    parts of rank-files.txt) and with [MI2-Coupling] report = false (norep-, rank-files-norep.txt);
#  ice             : ICE (N-coupling = 1 4, MOSE-iter = 0 100, ICE-iter = 1 1, ICE in pseudo-time as MOSE: one ICE step
#                    per coupling step, those of the second cycle after MOSE's blocks on levels 3 and 2 and on the
#                    finest grid, ICE reading the finest grid filled from the level MOSE stepped): each run ends, the
#                    run on 2 ranks is one rank's byte for byte (OUTPUT/ and the report), its report restricted ICE's
#                    sources to levels 3 and 2 and probed their rows, and the totals are printed by rank 0 only (rank
#                    1's log holds none);
#  igloo           : a steady IGLOO in place of ICE (the [ICE-*] sections removed; [IGLOO-BC] two streams of the phase
#                    part at +10 and -10 m/s, one in each block; N-coupling = 3 4, IGLOO-coupling = sources none: three
#                    sweeps on the initial gas, then MOSE alone on the levels with IGLOO's rates): as ice (OUTPUT/ but
#                    IGLOO's particle files), and the last sweep's particle files one rank's bit for bit (IGLOO's
#                    tests/tools/rank_compare.py);
#  euler           : igloo with IGLOO-coupling = euler none: IGLOO's Eulerian fields restricted;
#  gen             : the deck of gen/ (ch-steady cut as this one, three levels, without its law channels, two streams
#                    of aluminium in each block; N-coupling = 3 4, MOSE-iter = 0 100, IGLOO-coupling = sources none,
#                    ICE-iter = 0 1): IGLOO's generated mass withheld from the gas on the coarse levels and taken by a
#                    stepping ICE in the second cycle, as igloo (ICE not stepped while the first sweeps lag: what ICE
#                    integrates of them stays in its field, README.md); on 1 and 2 ranks the mass withheld in the second
#                    cycle's first step (MOSE on level 3) is above 0;
#  after           : the igloo deck with N-coupling = 4 4, MOSE-iter = 100 0, IGLOO-coupling = none sources: MOSE alone
#                    on levels 3 and 2 and then on the finest grid, then four IGLOO sweeps on that gas held (MOSE not
#                    stepped): each run ends, MOSE moved the gas in the first cycle and IGLOO's sources reach the report
#                    in the second only; OUTPUT/ (IGLOO's particle files apart) and the report from step 6 + K byte for
#                    byte (K from IGLOO's hand-over line: the first sweep, at step 5, is one rank's from its (K + 1)-th,
#                    whose sources the next step reports), and the last sweep's particle files bit for bit.
# legs: a comma-separated subset of rep,norep,ice,igloo,euler,gen,after (default: all). MI2_MPIEXEC names the launcher
# (default mpiexec); one thread per rank unless OMP_NUM_THREADS is set; IGLOO_TOOLS names IGLOO's tests/tools
# (default: hydra's src/lib/IGLOO).
export LC_ALL=C
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); M2=$(cd "$here/../.." && pwd)
mpx=${MI2_MPIEXEC:-mpiexec}
IGLOO_RC=${IGLOO_TOOLS:-$(cd "$M2/../.." && pwd)/src/lib/IGLOO/tests/tools}/rank_compare.py
PFILES='(trajectories|outloc|scatter|snapshot|planes|injection)-[^/]*\.dat$'
pfiles() { echo "-(trajectories|outloc|scatter|snapshot)-[A-Za-z0-9()]+$([ "$1" = - ] || echo "$1")\\.dat\$"; }
LEGS=,${3:-rep,norep,ice,igloo,euler,gen,after},
on() { case "$LEGS" in *",$1,"*) return 0;; esac; return 1; }
on rep && rank_legs rep- "$here" 2 "$here/rank-files.txt" 2
if on norep; then
  d=$(variant norep "$here"); sed -i 's/^report *=.*/report = false/' "$d/input.ini"
  grep -q '^report = false$' "$d/input.ini" || ko "norep: no report line to edit"
  rank_legs norep- "$d" 2 "$here/rank-files-norep.txt" 2
fi

ice_deck() {
  sed -i -e 's/^N-coupling *=.*/N-coupling    = 1 4/' \
    -e 's/^MOSE-iter *=.*/MOSE-iter     = 0 100\nICE-iter      = 1 1/' \
    -e 's/^time-accurate        = true$/time-accurate        = false/' "$1/input.ini"
  grep -q '^ICE-iter      = 1 1$' "$1/input.ini" && ! grep -q '^time-accurate *= *true' "$1/input.ini" ||
    ko "$(basename "$1"): no schedule or clock to edit"
}
igloo_deck() {  # igloo_deck <dir> [IGLOO-coupling of the first cycle]
  awk '/^\[/ {skip = ($0 ~ /^\[ICE-/)} !skip' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  sed -i -e 's/^N-coupling *=.*/N-coupling    = 3 4/' \
    -e "s/^MOSE-iter *=.*/MOSE-iter     = 0 200\nIGLOO-coupling = ${2:-sources} none/" "$1/input.ini"
  printf '%s\n' '' '[IGLOO-Parameters]' 'phase    = part' 'time-end = 1e-3' '' '[IGLOO-Physics]' \
    'drag          = Stokes' 'heat-transfer = Stokes' '' '[IGLOO-BC]' 'x     = 0.0137 0.0712' \
    'y     = 0.0263 0.0611' 'z     = 0.0025' \
    'up    = 10.0 -10.0' 'diam  = 20e-6' 'mdot  = 1e-6' 'temp0 = 300.0' >> "$1/input.ini"
  { grep -q "^IGLOO-coupling = ${2:-sources} none\$" "$1/input.ini" && ! grep -q '^\[ICE-' "$1/input.ini"; } ||
    ko "$(basename "$1"): no schedule to edit"
}
euler_deck() { igloo_deck "$1" euler; }
after_deck() {  # the igloo deck with MOSE alone on its levels first, then IGLOO's sweeps on the gas held
  igloo_deck "$1"
  sed -i -e 's/^N-coupling *=.*/N-coupling    = 4 4/' -e 's/^MOSE-iter *=.*/MOSE-iter     = 100 0/' \
    -e 's/^IGLOO-coupling = sources none$/IGLOO-coupling = none sources/' "$1/input.ini"
  grep -q '^IGLOO-coupling = none sources$' "$1/input.ini" && grep -q '^MOSE-iter     = 100 0$' "$1/input.ini" ||
    ko "$(basename "$1"): no schedule to edit"
}
# pair <name> <deck edit> <source>: the edited deck on 1 rank and on 2 (block 1 on rank 0, block 2 on rank 1 by a map,
# whatever MOSE's own rule), each run ending, the map read
pair() {
  local n=$1 r d
  for r in 1 2; do
    d=$(variant "$n-r$r" "$3"); [ "$2" = - ] || $2 "$d"
    if [ $r = 2 ]; then
      { echo '# mpi-levels: blocks 1 and 2 on ranks 0 and 1'; echo '# new parent i0 i1 j0 j1 k0 k1 ni nj nk cells rank'
        printf '%6d%6d%6d%6d  %6d%6d  %6d%6d     %5d%5d%5d%13d%6d\n' 1 1 1 8 1 20 1 1 8 20 1 160 0 \
          2 2 1 12 1 20 1 1 12 20 1 240 1; } > "$d/INPUT/gas-ranks-2.map"
      sed -i 's/^\[MOSE-IO\]$/[MOSE-IO]\ndecomposition-map = ranks-2.map/' "$d/input.ini"
      grep -q '^decomposition-map = ranks-2.map$' "$d/input.ini" || ko "$n-r2: no [MOSE-IO] section for the map"
    fi
    OMP_NUM_THREADS=${OMP_NUM_THREADS:-1} RUN_TIMEOUT=${RUN_TIMEOUT:-600} MI2_LAUNCH="$mpx -n $r" runin "$d"
    expect "$n-r$r: the run ends" ended "$d/run.log"
  done
  expect "$n-r2: MOSE's partition, 2 blocks over 2 ranks, read from the map" eval \
    "grep -q 'MPI partition: 2 blocks over 2 ranks' '$run/$n-r2/run.log' &&
     grep -q 'MPI partition read from INPUT/gas-ranks-2.map' '$run/$n-r2/run.log'"
  { (cd "$run/$n-r1/OUTPUT" && ls) | grep -Ev "$PFILES|\\.bin\$"; echo '[MI2-report]'
    grep -q '^ Balances of the run' "$run/$n-r1/run.log" && echo '[balances]'; } > "$run/$n.expect"
}
# lastsweep <name>: IGLOO's particle files of the last sweep one rank's bit for bit
lastsweep() {
  local t
  t=$(python3 "$M2/sweeps.py" tags "$run/$1-r1" | tail -1 | awk '{print $2}')
  expect "$1-r2: IGLOO's particle files of the last sweep (${t:-none}) one rank's bit for bit" eval \
    "[ -n '$t' ] && python3 '$IGLOO_RC' '$run/$1-r1/OUTPUT' '$run/$1-r2/OUTPUT' --files '$(pfiles "${t:--}")'"
}
# twin <name> <deck edit> <source> <solver in the report> <probe label> [igloo]: the edited deck on 1 and 2 ranks
twin() {
  local n=$1 l s
  on "$n" || return 0
  pair "$n" "$2" "$3"
  s=1; [ -n "${6:-}" ] && s=3
  expect "$n-r2 = $n-r1: OUTPUT/ (IGLOO's particle files apart) and [MI2-report] from step $s byte for byte" \
    python3 "$M2/rank_compare.py" "$run/$n-r1" "$run/$n-r2" 0 --skip "$PFILES|\\.bin\$" --expect "$run/$n.expect" \
      --steps-from $s
  for l in 3 2; do
    expect "$n-r2: $4's sources restricted to level $l, their rows probed there" eval \
      "grep -q '^ \\[MI2-report\\] restricted $4 to level $l\$' '$run/$n-r2/run.log' &&
       grep -q '^ \\[MI2-report\\] residual level $l $5 row 1 ' '$run/$n-r2/run.log'"
  done
  expect "$n-r2: the totals printed by rank 0 only" eval "[ -f '$run/$n-r2/MI2-rank1.log' ] &&
    ! grep -q 'restricted block' '$run/$n-r2/MI2-rank1.log' &&
    grep -q '^ \\[MI2-report\\] restricted block ' '$run/$n-r2/run.log'"
  [ -n "${6:-}" ] || return 0
  lastsweep "$n"
}
twin ice   ice_deck   "$here"     ICE   ice
twin igloo igloo_deck "$here"     IGLOO igloo-source igloo
twin euler euler_deck "$here"     IGLOO igloo-euler  igloo
twin gen   -          "$here/gen" IGLOO igloo-source igloo
# the generated mass withheld from the gas in the second cycle's first step, MOSE on level 3 (no closed form: the
# alumina IGLOO's burning makes): the first value of its igloo-gen-withheld line, kg
withheld() {
  awk '$2 == "cycle" {c = $3; s = $5} c == 2 && s == 1 && $2 == "igloo-gen-withheld" {print $3; exit}' "$1"
}
if on gen; then
  for r in 1 2; do
    expect "gen-r$r: the mass IGLOO's aluminium generates, withheld from the gas at cycle 2 step 1 (MOSE on level 3), \
above 0 ($(withheld "$run/gen-r$r/run.log") kg)" eval \
      "awk -v v='$(withheld "$run/gen-r$r/run.log")' 'BEGIN {exit !(v != \"\" && v + 0 > 0)}'"
  done
fi
if on after; then
  pair after after_deck "$here"
  for r in 1 2; do
    expect "after-r$r: MOSE starts on its coarse grids and moves the gas in the first cycle (gas-energy of cycle 1 \
step 1)" eval \
      "grep -q 'MI2: MOSE starts on its coarse grids' '$run/after-r$r/run.log' &&
       awk '\$2 == \"cycle\" {c = \$3; s = \$5} c == 1 && s == 1 && \$2 == \"gas-energy\" {m = (\$3 != \$4)}
            END {exit !m}' '$run/after-r$r/run.log'"
    expect "after-r$r: IGLOO's sources reach the report in the second cycle only" eval \
      "awk '\$2 == \"cycle\" {c = \$3}
            \$2 == \"igloo-to-gas\" {for (i = 3; i <= NF; i++) if (\$i + 0 != 0) {n[c]++; break}}
       END {exit !(n[1] == 0 && n[2] > 0)}' '$run/after-r$r/run.log'"
  done
  k=$(grep 'block mode: parcels handed over' "$run/after-r2/run.log" | tail -1 | sed 's/.*the most of one parcel //')
  expect "after-r2: IGLOO's hand-over line gives the most hand-overs of one parcel (K = ${k:-none})" eval "[ -n '$k' ]"
  s=$((6 + ${k:-0}))
  expect "after-r2 = after-r1: OUTPUT/ (IGLOO's particle files apart) and [MI2-report] from step $s byte for byte" \
    python3 "$M2/rank_compare.py" "$run/after-r1" "$run/after-r2" 0 --skip "$PFILES|\\.bin\$" \
      --expect "$run/after.expect" --steps-from $s
  lastsweep after
fi
finish
