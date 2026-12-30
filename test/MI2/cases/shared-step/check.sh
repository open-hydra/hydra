#!/bin/bash
# check.sh <run-dir> <exe>
# MOSE and ICE advanced together in physical time (hydraMI2_Shared_Step): one time step for both, ICE first. The books
# are those of the two solvers' own states (shared.py), not the coupler's. ice-evap covers the evaporation.
#   order   : ice-exchange's box (drag, then drag and heat), at a step, its half and its quarter: first order in time;
#             the momentum and the energy of gas and drops are conserved
#   load    : drops of 1 um with 0.5 to 20 times the mass of the gas, the step as long as tau-factor lets it: the slip
#             decays to the equilibrium without a change of sign, and the temperature difference with at most 1 % of one
#   half    : the cloud in half of the box: waves in the gas, empty cells, the same books
#   burnout : ice-burnout's cloud burns out, its removals included: the gas ends with all the cloud held
#   al      : ice-al's aluminium burns with the gas's steam into alumina drops: the books over the two families
#   restart : a run stopped and restarted gives the fields of the run in one go, every value
#   start   : drops that start in a gas that already runs, or restarts, take its time; ICE ahead of MOSE is refused
#   stop    : the end time, and either solver's own condition, end both, each output written once
#   ramp    : cfl-rise-threshold in both solvers: the first step is a part of the full one, not 0
#   refuse  : one clock only, several iterations per step, IGLOO iterating beside them (frozen beside them it runs)
#   reread  : ICE reading its own input.ini again during the run, no longer time-accurate: refused at the next step,
#             not a cycle that goes on with ICE in pseudo-time beside MOSE's time steps
#   stages  : the same RK2 or RK3 in both: the step taken stage by stage is of that order (slip, drop temperature), and
#             the books of half, burnout and al, and the restart, hold as with euler
# MOSE and a time-accurate IGLOO (igloo-exchange), stage by stage at MOSE's stages:
#   igloo order   : euler, RK2, RK3, drag (Stokes) and drag and heat (Stokes, Nu 2, on a gas of constant cp, mu and k),
#                   IGLOO's step at three tolerances: the gas's speed and temperature converge at the scheme's order;
#                   the books of the step's stages
#   igloo load    : parcels of 1 um, 0.5 to 20 times the gas mass: the first step is IGLOO's offer, 1 - R(r1) of the
#                   way to the equilibrium, never past it
#   igloo cross   : a gas of non-uniform temperature, IGLOO's gas order 2, parcels in a band: crossing two cells, the
#                   books; staying in their dual cell, RK2's order on the gas's u and T fields, and over one step each
#                   cell's gas gains its share of IGLOO's source there
#   igloo restart : a run stopped and restarted gives the gas field and IGLOO's population of the run in one go
#   igloo mid     : a restart from a field MOSE writes during the run, its own (sol-diter) or hydra's ([HYDRA-IO]
#                   sol-diter), the copy taken while the run is held after that write: in a cycle MOSE shares with
#                   IGLOO, the run in one go's field and population; in a cycle where the time-accurate IGLOO is
#                   frozen (MOSE alone, or MOSE and ICE together), the population on disk is at IGLOO's clock with
#                   its last parcels, and a restart in which IGLOO shares again (after steps it sat out) is refused;
#                   a new run removes an earlier run's population and its temporary file
#   igloo clock   : a first IGLOO cycle after MOSE alone or MOSE and ICE: the parcels start at MOSE's time, the exit
#                   records and the population carry it
#   igloo refuse  : one clock, one MOSE iteration per step, the source mode, no under-relaxation, no channel with an
#                   IGLOO end; IGLOO sharing steps again after a cycle it sat out (MOSE alone, or MOSE and ICE); a
#                   restart without the population, with one of another time, or from a field written before IGLOO's
#                   first shared step
# MOSE, ICE and a time-accurate IGLOO (three-exchange: the same particles in ICE and IGLOO), stage by stage:
#   three order  : euler, RK2, RK3 in MOSE and ICE, drag and heat on a gas of constant cp, mu and k, MOSE's cfl halved
#                  twice: the gas's speed and temperature converge at the scheme's order
#   three euler  : one stage, IGLOO exchanging nothing (NoDrag, NoHeat) against IGLOO-coupling = none (MOSE and ICE
#                  through their own euler step): MOSE's and ICE's files the same bytes
#   three mid    : a restart from hydra's common output in the middle of a cycle: the fields, ICE's hand-off and
#                  IGLOO's population of the run in one go
#   three refuse : ICE's time-scheme other than MOSE's; tau-factor = 0
#   three reread : ICE reading its own input.ini again during the run: a time-scheme other than MOSE's, or ICE no
#                  longer time-accurate, is refused at the next step; hydra's re-read does not check a finished cycle
#   three bound  : drops and parcels of 1 um, 5 and 2 times the gas mass: the first step is 1/(1/relax + 1/offer)
#                  from the two loads, shorter than either offer, and 1 - R(z) of the way to the equilibrium; again
#                  with 3 and 5 times, tau-factor 0.5 and ICE's dt-max between the two (relax at ICE's tau-factor, not
#                  ICE's own offer); with ICE's dt-max below the step of the three, every step is ICE's own, the
#                  last too, where time-threshold cuts it; with one stage (euler), IGLOO's offer for one stage
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)

# key <dir> <section> <key> <value>: one key of a section of input.ini, replaced or added
key() {
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  awk -v s="[$2]" -v k="$3" '/^\[/ {in_s = ($0 == s)} in_s && $1 == k {n++} END {exit n != 1}' "$1/input.ini" ||
    ko "$(basename "$1"): [$2] $3 could not be set"
}
# together <name> <case> [steps]: a case in one cycle of steps that MOSE and ICE take together, its output at the end
together() {
  local d s; d=$(variant "$1" "$cases/$2")
  key "$d" HYDRA-Parameters N-coupling "${3:-100000}"
  key "$d" HYDRA-Parameters MOSE-iter 1
  key "$d" HYDRA-Parameters ICE-iter 1
  for s in MOSE ICE; do key "$d" $s-IO sol-diter 1000000000; key "$d" $s-IO shell-diter 100; done
  echo "$d"
}
# judge <label> <mode> <args>...: shared.py's lines counted; a check that does not run is a failure
judge() {
  local out; out=$(python3 -B "$here/shared.py" "${@:2}" 2>&1)
  echo "$out" | grep -E '^(PASS|FAIL)' | sed "s/^\(PASS\|FAIL\) */\1  $1: /"; echo "$out" | grep '^      '
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  echo "$out" | grep -q '^== ' || ko "$1: the check did not finish: $(echo "$out" | tail -1)"
}
go() { runin "$1"; expect "$(basename "$1"): the run ends" ended "$1/run.log"; }
# alongside <name> [steps]: igloo-exchange in one cycle of steps that MOSE and IGLOO take together
alongside() {
  local d; d=$(variant "$1" "$cases/igloo-exchange")
  key "$d" HYDRA-Parameters N-coupling "${2:-100000}"
  key "$d" HYDRA-Parameters MOSE-iter 1
  key "$d" HYDRA-Parameters IGLOO-coupling sources
  key "$d" MOSE-IO sol-diter 1000000000; key "$d" MOSE-IO shell-diter 100
  echo "$d"
}
# again <dir> <log> [message label]: the run of <dir> once more, on its OUTPUT/; with a message, refused with it
again() {
  (cd "$1" && ulimit -s unlimited && KMP_STACKSIZE=100M timeout 300 "$exe" > "$2" 2>&1); local rc=$?
  if [ $# -gt 2 ]; then
    expect "$4 (exit $rc)" eval "[ $rc != 0 ] && grep -qF -- '$3' '$1/$2' && ! grep -q 'GAME OVER' '$1/$2'"
  else
    expect "$(basename "$1"): the run of $2 ends" ended "$1/$2"
  fi
}
refused() {  # refused <dir> <message> <label>
  RUN_TIMEOUT=300 runin "$1"; local rc=$?
  expect "$3 (exit $rc)" eval "[ $rc != 0 ] && grep -qF -- '$2' '$1/run.log' && ! grep -q 'GAME OVER' '$1/run.log'"
}
# steer <dir> <message> <section> <key> <value>: the run of <dir>, held at the first line that holds <message> while
# [<section>] <key> of its input.ini takes <value>; the solver's exit code in <dir>/rc. Held, the awk reads no more and
# the solver is stopped, or blocks on the full pipe (64 KiB, 56 steps of three-exchange's 1158 bytes of report): a
# re-read more than 60 steps after <message> reads the edited file
steer() {
  local pid s
  rm -f "$1/held" "$1/go" "$1/solver.pid" "$1/rc"
  (cd "$1" && rm -rf OUTPUT && mkdir OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited \
     && { KMP_STACKSIZE=100M "$exe" 2>&1 & echo $! > solver.pid; wait $!; echo $? > rc; } \
     | awk -v m="$2" '{print; fflush()} !h && index($0, m) {h = 1; system("touch held; n=0; until [ -f go ] || [ $n -ge 6000 ]; do sleep 0.05; n=$((n+1)); done")}' \
     > run.log) &
  pid=$!
  until [ -f "$1/held" ]; do kill -0 $pid 2>/dev/null || break; sleep 0.05; done
  s=$(cat "$1/solver.pid" 2>/dev/null); [ -n "$s" ] && kill -STOP "$s" 2>/dev/null
  key "$1" "$3" "$4" "$5"
  [ -n "$s" ] && kill -CONT "$s" 2>/dev/null; touch "$1/go"
  wait $pid
}

# --- order ----------------------------------------------------------------------------------------------------------
for what in drag both; do
  for n in 1 2 4; do
    d=$(together order-$what-$n ice-exchange)
    key "$d" HYDRA-Parameters time-threshold 3.2e-4
    key "$d" ICE-Numerics dt-max "$(python3 -c "print(3.2e-6/$n)")"
    [ $what = drag ] && key "$d" ICE-Physics heat-transfer NoHeat
    go "$d"
  done
  judge "order, $what" order $what "$run/order-$what-1" "$run/order-$what-2" "$run/order-$what-4"
done

# --- load -----------------------------------------------------------------------------------------------------------
for scheme in euler RK3; do
  for phi in 0.5 1.5 5 20; do
    d=$(together load-$scheme-$phi ice-exchange 60)
    key "$d" ICE-Numerics time-scheme $scheme
    python3 -B "$here/shared.py" cloud "$d" $phi 1e-6 || ko "$(basename "$d"): the cloud could not be set"
    go "$d"
    judge "load, $scheme, $phi times the gas" load "$d"
  done
done
d=$(together load-heat-5 ice-exchange 60)
key "$d" ICE-Physics drag NoDrag
python3 -B "$here/shared.py" cloud "$d" 5 1e-7 || ko "$(basename "$d"): the cloud could not be set"
go "$d"
judge "load, heat alone, 5 times the gas" heat "$d"

# --- half -----------------------------------------------------------------------------------------------------------
d=$(together half ice-exchange 300)
key "$d" ICE-Numerics time-scheme RK3
python3 -B "$here/shared.py" half "$d" || ko "half: the cloud could not be set"
go "$d"
judge half books "$d" 1e-12 1e-8 A

# --- burnout, al ----------------------------------------------------------------------------------------------------
d=$(together burnout ice-burnout)
key "$d" HYDRA-Parameters time-threshold 6.0e-3
key "$d" ICE-Numerics dt-max 1.0e-5
go "$d"
judge burnout burnout "$d"
d=$(together al ice-al 200)
go "$d"
judge al al "$d"

# --- restart --------------------------------------------------------------------------------------------------------
for c in ice-evap ice-burnout; do
  one=$(together one-go-$c $c 60); two=$(together restart-$c $c 30)
  for d in "$one" "$two"; do
    key "$d" HYDRA-Parameters time-threshold 1.0
    for s in MOSE ICE; do key "$d" $s-IO sol-diter 30; key "$d" $s-IO sol-overwrite true; done
  done
  go "$one"; go "$two"
  key "$two" MOSE-Parameters newrun false; key "$two" ICE-Parameters newrun false
  (cd "$two" && ulimit -s unlimited && KMP_STACKSIZE=100M "$exe" > run2.log 2>&1)
  expect "restart, $c: the restarted run ends" ended "$two/run2.log"
  judge "restart, $c" same "$one" "$two" gas-field.tec part-field.tec part-coupling.tec
done

# --- start ----------------------------------------------------------------------------------------------------------
d=$(together start ice-exchange '20 10')
key "$d" HYDRA-Parameters MOSE-iter '1 1'; key "$d" HYDRA-Parameters ICE-iter '0 1'
go "$d"
expect "start: ICE takes the time of the gas" grep -q "\[MI2\] ICE starts at MOSE's time" "$d/run.log"
judge start clocks "$d"
d=$(together start-restart ice-exchange 20); key "$d" HYDRA-Parameters ICE-iter 0
go "$d"
key "$d" HYDRA-Parameters N-coupling 10; key "$d" HYDRA-Parameters ICE-iter 1; key "$d" MOSE-Parameters newrun false
(cd "$d" && rm -f OUTPUT/part-* && ulimit -s unlimited && KMP_STACKSIZE=100M "$exe" > run.log 2>&1)
expect "start-restart: new drops in a restarted gas: the run ends" ended "$d/run.log"
expect "start-restart: ICE takes the time of the gas" grep -q "\[MI2\] ICE starts at MOSE's time" "$d/run.log"
judge start-restart clocks "$d"
d=$(together ahead ice-exchange '3 10')
key "$d" HYDRA-Parameters MOSE-iter '0 1'; key "$d" HYDRA-Parameters ICE-iter '1 1'
refused "$d" 'Start both from the same time' "ahead: ICE ahead of MOSE is refused"

# --- stop -----------------------------------------------------------------------------------------------------------
d=$(together stop-time ice-exchange); key "$d" HYDRA-Parameters time-threshold 5.0e-5
go "$d"; judge stop-time end "$d" 5.0e-5
d=$(together stop-steps ice-exchange 25); go "$d"; judge stop-steps end "$d" - 25
for s in MOSE ICE; do
  d=$(together stop-$s-time ice-exchange); key "$d" $s-Parameters time-threshold 5.0e-5
  go "$d"; judge "stop-$s-time" end "$d"
  expect "stop-$s-time: its own end time ends the run" grep -q "\[MI2\] $s has met its own stop condition" "$d/run.log"
  d=$(together stop-$s-iter ice-exchange); key "$d" $s-Parameters iter-threshold 12
  go "$d"; judge "stop-$s-iter" end "$d" - 12
done

# --- ramp -----------------------------------------------------------------------------------------------------------
d=$(together ramp ice-exchange 20)
for s in MOSE ICE; do key "$d" $s-Numerics cfl-rise-threshold 10; done
go "$d"; judge ramp ramp "$d" 10

# --- stages ---------------------------------------------------------------------------------------------------------
# both() <dir> <scheme>: the scheme in both solvers
both() { key "$1" MOSE-Numerics time-scheme "$2"; key "$1" ICE-Numerics time-scheme "$2"; }
for scheme in RK2 RK3; do
  for what in drag both; do
    for n in 1 2 4; do
      d=$(together stages-$scheme-$what-$n ice-exchange); both "$d" $scheme
      key "$d" HYDRA-Parameters time-threshold 3.2e-4
      key "$d" ICE-Numerics dt-max "$(python3 -c "print(3.2e-6/$n)")"
      [ $what = drag ] && key "$d" ICE-Physics heat-transfer NoHeat
      # The gas's h(T) is the thermo table's broken line, a kink at every kelvin, and its temperature is the exact
      # inverse of it: a gas that crosses a node loses an order in time. 0.01 of the gas's mass, not 0.3, cools it
      # from 400 K by less than 0.5 K, inside one bin; the drops' table has one cp, no kink, and they take no mass.
      # RK3's error in the drop temperature is about lambda t (lambda dt)^3/24 (Tg - Tp) exp(-lambda t), lambda =
      # 12 k/(rho_p cp_p d^2): drops of 20 um (lambda dt = 8e-4) at 300 K leave differences of 1.2e-10 and 1.7e-11 K,
      # which fall to round-off one halving finer; drops of 4 um (2e-2) at 390 K leave 7.2e-7 and 8.9e-8 K, and
      # 1.1e-8 K one halving finer, 1.8e3 times the most that moving the step by 1e-12 to 6e-12 changes it.
      if [ $what = both ]; then
        cl="0.01 2e-5"; [ $scheme = RK3 ] && cl="0.01 4e-6 390"
        python3 -B "$here/shared.py" cloud "$d" $cl || ko "$(basename "$d"): the cloud could not be set"
      fi
      go "$d"
    done
    expect "stages, $scheme, $what: stage by stage" eval "! grep -q 'different time-schemes' '$d/run.log'"
    judge "stages, order, $scheme, $what" order $what-$scheme \
      "$run/stages-$scheme-$what-1" "$run/stages-$scheme-$what-2" "$run/stages-$scheme-$what-4"
  done
done
d=$(together stages-half ice-exchange 300); both "$d" RK3
python3 -B "$here/shared.py" half "$d" || ko "stages-half: the cloud could not be set"
go "$d"
judge "stages, half" books "$d" 1e-12 1e-8 A
for scheme in RK2 RK3; do
  d=$(together stages-burnout-$scheme ice-burnout); both "$d" $scheme
  key "$d" HYDRA-Parameters time-threshold 6.0e-3
  key "$d" ICE-Numerics dt-max 1.0e-5
  go "$d"
  judge "stages, burnout, $scheme" burnout "$d"
done
d=$(together stages-al ice-al 200); both "$d" RK3
go "$d"
judge "stages, al" al "$d"
one=$(together stages-one-go ice-burnout 60); two=$(together stages-restart ice-burnout 30)
for d in "$one" "$two"; do
  both "$d" RK3
  key "$d" HYDRA-Parameters time-threshold 1.0
  for s in MOSE ICE; do key "$d" $s-IO sol-diter 30; key "$d" $s-IO sol-overwrite true; done
done
go "$one"; go "$two"
key "$two" MOSE-Parameters newrun false; key "$two" ICE-Parameters newrun false
(cd "$two" && ulimit -s unlimited && KMP_STACKSIZE=100M "$exe" > run2.log 2>&1)
expect "stages, restart: the restarted run ends" ended "$two/run2.log"
judge "stages, restart" same "$one" "$two" gas-field.tec part-field.tec part-coupling.tec

# --- refuse ---------------------------------------------------------------------------------------------------------
d=$(together one-clock-MOSE ice-exchange 5); key "$d" ICE-Numerics time-accurate false
refused "$d" 'only MOSE is time-accurate' "refuse: MOSE alone time-accurate"
d=$(together one-clock-ICE ice-exchange 5); key "$d" MOSE-Numerics time-accurate false
refused "$d" 'only ICE is time-accurate' "refuse: ICE alone time-accurate"
d=$(together iterations ice-exchange 5); key "$d" HYDRA-Parameters MOSE-iter 2
refused "$d" 'Set MOSE-iter = 1 and ICE-iter = 1 there' "refuse: two MOSE iterations per step"
d=$(variant igloo "$cases/ice-igloo-burn")
key "$d" HYDRA-Parameters MOSE-iter '1 50'; key "$d" HYDRA-Parameters IGLOO-coupling 'sources sources'
refused "$d" 'and IGLOO iterates in it too: a step the three share is not available' \
  "refuse: IGLOO iterating beside them"
d=$(variant igloo-frozen "$cases/ice-igloo-burn")
key "$d" HYDRA-Parameters N-coupling '1 1'; key "$d" HYDRA-Parameters MOSE-iter '1 50'
go "$d"

# --- reread ---------------------------------------------------------------------------------------------------------
# ICE reads its input.ini again at its iteration 200 ([ICE-IO] ini-diter; 655 bytes of report per step, the held pipe
# lets at most 100 steps through); its time-accurate, set to false while the run is held at step 5, is refused before
# the step after
d=$(together pair-reread-clock ice-exchange 300); key "$d" ICE-IO ini-diter 200
steer "$d" ' [MI2-report] cycle 1 step 5 ' ICE-Numerics time-accurate false
n=$(grep -c ' \[MI2-report\] cycle 1 step ' "$d/run.log"); rc=$(cat "$d/rc" 2>/dev/null)
expect "reread, ICE's time-accurate: the 200 steps up to ICE's re-read, none after (found $n)" [ "$n" = 200 ]
expect "reread, ICE's time-accurate: refused (exit $rc)" eval "[ '$rc' != 0 ] && ! grep -q 'GAME OVER' '$d/run.log'"
expect "reread, ICE's time-accurate: one clock for MOSE and ICE" \
  grep -qF 'cycle 1 advances MOSE and ICE together, and only MOSE is time-accurate: the two need the same clock' \
  "$d/run.log"

# --- igloo order ----------------------------------------------------------------------------------------------------
# IGLOO's step binds (MOSE's is 3.75e-6 s): the step-tolerance that makes IGLOO offer 3.2e-6/n s on the initial state,
# then 2^(p+1) times smaller per halving
for scheme in euler RK2 RK3; do
  for what in drag both; do
    for n in 1 2 4; do
      d=$(alongside igloo-order-$what-$scheme-$n)
      key "$d" HYDRA-Parameters time-threshold 3.2e-4
      key "$d" MOSE-Numerics time-scheme $scheme
      key "$d" IGLOO-Numerics step-tolerance "$(python3 -c "import math; p = {'euler': 1, 'RK2': 2, 'RK3': 3}['$scheme']
print({1: 8.672551e-06, 2: 1.203966e-08, 3: 1.253552e-11}[p] / 2 ** ((p + 1) * round(math.log2($n))))")"
      if [ $what = drag ]; then
        key "$d" IGLOO-Physics heat-transfer NoHeat
      else
        # constant cp, mu and k: no kink of the tables as the gas cools 11 K
        python3 -B "$here/shared.py" perfect-gas "$d" 1044 400 || ko "$(basename "$d"): the gas could not be set"
      fi
      go "$d"
    done
    judge "igloo order, $scheme, $what" igloo-order $what-$scheme \
      "$run/igloo-order-$what-$scheme-1" "$run/igloo-order-$what-$scheme-2" "$run/igloo-order-$what-$scheme-4"
  done
  judge "igloo books, $scheme" igloo-books "$run/igloo-order-both-$scheme-1" 1e-13 1e-11
done

# --- igloo load -----------------------------------------------------------------------------------------------------
for scheme in euler RK3; do
  for phi in 0.5 1.5 5 20; do
    d=$(alongside igloo-load-$scheme-$phi "$([ $scheme = euler ] && echo 300 || echo 60)")
    key "$d" MOSE-Numerics time-scheme $scheme; key "$d" IGLOO-Physics heat-transfer NoHeat
    python3 -B "$cases/igloo-exchange/make_population.py" "$d" $phi 1e-6 || ko "$(basename "$d"): the cloud could not be set"
    go "$d"
    judge "igloo load, $scheme, $phi times the gas" igloo-load "$d"
  done
done

# --- igloo cross ----------------------------------------------------------------------------------------------------
# cross <name> <u> <s> [steps]: the gas at T(x) = 400 K (1 + 0.1 sin(2 pi x/L)) at a uniform pressure (constant cp, mu,
# k), IGLOO's gas order 2, its parcels in the band 0.2 L < x < 0.4 L at u m/s, moved s cells off the cell centres, RK2
cross() {
  local d; d=$(alongside "$1" "${4:-100000}")
  key "$d" MOSE-Numerics time-scheme RK2; key "$d" IGLOO-Numerics gas-order 2
  python3 -B "$here/shared.py" perfect-gas "$d" 1044 400 || ko "$1: the gas could not be set"
  python3 -B "$here/shared.py" cross "$d" "$2" "$3" || ko "$1: the deck could not be set"
  echo "$d"
}
# parcels at 40 m/s cross two cells, primary and dual faces: the books. They start 0.137 of a cell off the centres in
# x and y, off the dual faces, and no step ends on one: on a dual face the dual cell is the one the last bit of the
# node coordinates gives, two legal runs for two compilers. A population on the nodes is deliberately not tested
# until IGLOO's tie-break is decided
d=$(cross igloo-cross 40 0.137); key "$d" HYDRA-Parameters time-threshold 3.2e-4
go "$d"
judge "igloo cross, books" igloo-books "$d" 1e-13 1e-11
judge "igloo cross" igloo-travel "$d" 1.5
# parcels at 3 m/s a quarter cell off the centres stay in their dual cell (a cell centre is its edge under gas order
# 2, and a parcel's source moves by a jump there): RK2's order on the gas fields
for n in 1 2 4; do
  d=$(cross igloo-smooth-$n 3 0.25); key "$d" HYDRA-Parameters time-threshold 3.2e-4
  key "$d" IGLOO-Numerics step-tolerance "$(python3 -c "print(1.203966e-08 / 8 ** round(__import__('math').log2($n)))")"
  go "$d"
done
judge "igloo smooth" igloo-travel "$run/igloo-smooth-1" -0.25
judge "igloo smooth" igloo-fields RK2 "$run/igloo-smooth-1" "$run/igloo-smooth-2" "$run/igloo-smooth-4"
# one step of the same, drag alone (no pressure from heat in the step): each cell's gas gains its share of the source
d=$(cross igloo-lands 3 0.25 1); key "$d" IGLOO-Physics heat-transfer NoHeat
go "$d"
judge "igloo lands" igloo-lands "$d"

# --- igloo restart --------------------------------------------------------------------------------------------------
one=$(alongside igloo-one-go 60); two=$(alongside igloo-restart 30)
for d in "$one" "$two"; do
  key "$d" HYDRA-Parameters time-threshold 1.0
  key "$d" MOSE-IO sol-diter 30; key "$d" MOSE-IO sol-overwrite true
done
go "$one"; go "$two"
key "$two" MOSE-Parameters newrun false
again "$two" run2.log
expect "igloo restart: IGLOO reads its population back" grep -q 'IGLOO restarts with its population from' "$two/run2.log"
judge "igloo restart" same "$one" "$two" gas-field.tec part-population.bin

# --- igloo mid ------------------------------------------------------------------------------------------------------
# held <dir> <copy> <marker>: run <dir>, its log through a pipe; at the line holding <marker> (a step after a write of
# MOSE's field) the reader stops reading, so the run blocks within a pipe's worth of log (64 KiB: MOSE stood 3 to 81
# steps past the write, measured, of the 300 to the next write, whatever the host's speed); the run is then stopped
# (SIGSTOP), <dir> copied to <copy> with that write's restart files, and let go to its end. The claims read the copy's
# iteration. A fourth argument keep: the run starts in the OUTPUT/ there is.
held() {
  local pid s
  rm -f "$1/held" "$1/go" "$1/solver.pid"
  (cd "$1" && { [ "$4" = keep ] || { rm -rf OUTPUT && mkdir OUTPUT; }; } && ls INPUT/*phase.txt > filelist.txt \
     && ulimit -s unlimited \
     && { KMP_STACKSIZE=100M "$exe" 2>&1 & echo $! > solver.pid; wait $!; } \
     | awk -v m="$3" '{print; fflush()} !h && index($0, m) {h = 1; system("touch held; n=0; until [ -f go ] || [ $n -ge 6000 ]; do sleep 0.05; n=$((n+1)); done")}' \
     > run.log) &
  pid=$!
  until [ -f "$1/held" ]; do kill -0 $pid 2>/dev/null || break; sleep 0.05; done
  s=$(cat "$1/solver.pid" 2>/dev/null); [ -n "$s" ] && kill -STOP "$s" 2>/dev/null
  rm -rf "$2"; cp -rp "$1" "$2"
  [ -n "$s" ] && kill -CONT "$s" 2>/dev/null; touch "$1/go"
  wait $pid
  expect "$(basename "$1"): the run ends" ended "$1/run.log"
}
iteration() { python3 -c "import re, sys
m = re.search(r'MOSE_ITERATION = \"([^\"]+)\"', open(sys.argv[1], errors='replace').read())
print(int(float(m.group(1))) if m else -1)" "$1" 2>/dev/null || echo -1; }
# one cycle of 600 steps, MOSE's field written at step 300 by MOSE (own) or by hydra (common); restart for the last 300
for how in own common; do
  d=$(alongside igloo-mid-$how 600); key "$d" HYDRA-Parameters time-threshold 1.0; key "$d" MOSE-IO sol-overwrite true
  [ $how = own ] && key "$d" MOSE-IO sol-diter 300 || key "$d" HYDRA-IO sol-diter 300
  held "$d" "$d-restart" ' [MI2-report] cycle 1 step 301 '
  i=$(iteration "$d-restart/OUTPUT/gas-field.tec")
  expect "igloo mid, $how: the copy holds MOSE's field of iteration 300 (found $i)" [ "$i" = 300 ]
  key "$d-restart" HYDRA-Parameters N-coupling 300; key "$d-restart" MOSE-Parameters newrun false
  again "$d-restart" run2.log
  expect "igloo mid, $how: IGLOO reads its population back" grep -q 'IGLOO restarts with its population from' \
    "$d-restart/run2.log"
  judge "igloo mid, $how" same "$d" "$d-restart" gas-field.tec part-population.bin
done
# drops <dir>: ICE beside IGLOO in <dir>, ice-exchange's drops as the phase drop
drops() {
  local f
  for f in bc.txt coupling.txt ic.tec phase.txt properties.dat; do
    cp -pL "$cases/ice-exchange/INPUT/part-$f" "$1/INPUT/drop-$f"
  done
  printf '%s\n' '' '[ICE-Parameters]' 'phase = drop' 'res-threshold = 0' '' '[ICE-Numerics]' 'time-scheme = euler' \
    'cfl = 0.4' 'time-accurate = true' 'space-reconstruction = first-order' '' '[ICE-Physics]' 'drag = Stokes' \
    'heat-transfer = Stokes' '' '[ICE-Phase]' 'density = 1000' 'specific-heat = 4184' 'emissivity = 0' '' \
    '[ICE-Family1]' 'closure = MK' '' '[ICE-IO]' 'shell-diter = 100' 'sol-diter = 1000000000' \
    'sol-format = tecplot ascii' 'ic-format = tecplot ascii' >> "$1/input.ini"
}
# clock <population file>: the time in its header [s]; t1 <log> <cycle> <step>: the end time of that step
clock() { python3 -c "import struct, sys; print(repr(struct.unpack('<d', open(sys.argv[1], 'rb').read()[12:20])[0]))" \
            "$1" 2>/dev/null || echo none; }
t1() { awk -v c="$2" -v s="$3" '$1 == "[MI2-report]" && $3 == c && $5 == s && $8 == "t1" {print $9; exit}' "$1"; }
same_t() { python3 -c "import sys; a, b = float(sys.argv[1]), float(sys.argv[2])
sys.exit(abs(a - b) > 1e-12 * max(abs(a), abs(b)))" "$1" "$2" 2>/dev/null; }
# IGLOO shares cycle 1 (250 steps) and is frozen in cycle 2 (450 steps): MOSE alone (alone), or MOSE and ICE together
# (ice); MOSE's field at 300 and 600, written by MOSE (own) or by hydra (common: [HYDRA-IO] sol-diter in a shared step,
# sol-dcoupling in MOSE's own cycle). The population written with the field of 300 is at IGLOO's clock, the end of
# cycle 1, with the parcels of the run's end; the copy restarted with the same deck, IGLOO sharing cycle 1 again from
# 300 after sitting out 250 to 300, is refused at set-up
frozen() {  # frozen <ice|alone> <own|common>
  local d i c e l="igloo mid, frozen, $1, $2"
  d=$(alongside igloo-mid-frozen-$1-$2 '250 450')
  if [ $1 = ice ]; then drops "$d"; key "$d" HYDRA-Parameters ICE-iter '0 1'; fi
  key "$d" HYDRA-Parameters MOSE-iter '1 1'; key "$d" HYDRA-Parameters IGLOO-coupling 'sources none'
  key "$d" HYDRA-Parameters time-threshold 1.0; key "$d" MOSE-IO sol-overwrite true
  if [ $2 = own ]; then key "$d" MOSE-IO sol-diter 300
  else key "$d" HYDRA-IO "$([ $1 = ice ] && echo sol-diter || echo sol-dcoupling)" 300; fi
  held "$d" "$d-restart" ' [MI2-report] cycle 2 step 51 '
  i=$(iteration "$d-restart/OUTPUT/gas-field.tec")
  expect "$l: the copy holds MOSE's field of iteration 300, written in cycle 2 (found $i)" [ "$i" = 300 ]
  cp -p "$d-restart/OUTPUT/part-population.bin" "$d-restart/population-at-copy" 2>/dev/null
  c=$(clock "$d-restart/population-at-copy"); e=$(t1 "$d/run.log" 1 250)
  expect "$l: the population written with it is at IGLOO's clock $c s, the end of cycle 1 ($e s)" same_t "$c" "$e"
  c=$(clock "$d/OUTPUT/part-population.bin")
  expect "$l: and so is the run's last ($c s)" same_t "$c" "$e"
  # frozen since the end of cycle 1: the parcels of the population of the copy are those of the run's end
  expect "$l: the population of the copy holds the parcels of the run's end" \
    cmp -s <(tail -c +21 "$d-restart/population-at-copy") <(tail -c +21 "$d/OUTPUT/part-population.bin")
  key "$d-restart" MOSE-Parameters newrun false
  again "$d-restart" run2.log 'IGLOO sat out the steps since' "$l: the restart with IGLOO sharing again is refused"
}
frozen ice own; frozen ice common; frozen alone own; frozen alone common
# a new run in an OUTPUT/ of an earlier run removes its population and the temporary file of a write it did not finish,
# before its first step (the copy, at step 2, holds no population of the new run: no field written yet)
d=$(alongside igloo-stale 20); go "$d"
printf x > "$d/OUTPUT/part-population.part.bin"
held "$d" "$d-start" ' [MI2-report] cycle 1 step 2 ' keep
expect "igloo stale: a new run removes the population of an earlier run" \
  grep -q 'part-population.bin of an earlier run removed' "$d/run.log"
expect "igloo stale: and the temporary file of a write it did not finish" [ ! -e "$d-start/OUTPUT/part-population.part.bin" ]

# --- igloo clock ----------------------------------------------------------------------------------------------------
# IGLOO's first shared cycle (60 steps) follows 30 steps of MOSE alone (alone) or of MOSE and ICE together (ice): its
# parcels start at MOSE's time then; parcels at 40 m/s in the last four columns leave through face 2 (an outlet of
# IGLOO's phase): the exit records and the population carry MOSE's time
for how in alone ice; do
  d=$(alongside igloo-clock-$how '30 60')
  if [ $how = ice ]; then drops "$d"; key "$d" HYDRA-Parameters ICE-iter '1 0'; fi
  key "$d" HYDRA-Parameters MOSE-iter '1 1'; key "$d" HYDRA-Parameters IGLOO-coupling 'none sources'
  python3 -B "$here/shared.py" exits "$d" 40 0.8 1.0 || ko "$(basename "$d"): the deck could not be set"
  go "$d"
  judge "igloo clock, $how" igloo-clock "$d" 1 30
done

# --- igloo refuse ---------------------------------------------------------------------------------------------------
d=$(alongside igloo-one-clock 5); key "$d" MOSE-Numerics time-accurate false
refused "$d" 'and MOSE steps in pseudo-time: the two need the same clock' "igloo refuse: MOSE in pseudo-time"
d=$(alongside igloo-iterations 5); key "$d" HYDRA-Parameters MOSE-iter 2
refused "$d" 'Set MOSE-iter = 1 there, and the number of steps' "igloo refuse: two MOSE iterations per step"
d=$(alongside igloo-alone 5)
key "$d" HYDRA-Parameters N-coupling '1 5'; key "$d" HYDRA-Parameters MOSE-iter '0 1'; key "$d" HYDRA-Parameters IGLOO-coupling 'sources sources'
refused "$d" 'Set MOSE-iter = 1 there, and the number of steps' "igloo refuse: IGLOO without MOSE in a cycle"
d=$(alongside igloo-eulerian 5); key "$d" HYDRA-Parameters IGLOO-coupling euler
refused "$d" 'Set IGLOO-coupling = sources there' "igloo refuse: the Eulerian mode"
d=$(alongside igloo-relaxation 5); key "$d" HYDRA-Parameters relaxation true
refused "$d" 'Set relaxation = false' "igloo refuse: under-relaxation"
d=$(alongside igloo-channel 5); printf '\n[MI2-Channels]\ncond = gas:N2 IGLOO:A constant rate=1e-3\n' >> "$d/input.ini"
refused "$d" 'and takes no mass a channel moves' "igloo refuse: a channel with an IGLOO end"
# a time-accurate IGLOO sharing steps again after a cycle it sat out: MOSE alone (alone) or MOSE and ICE (ice) between
for how in alone ice; do
  d=$(alongside igloo-gap-$how '5 5 5'); key "$d" HYDRA-Parameters MOSE-iter '1 1 1'
  key "$d" HYDRA-Parameters IGLOO-coupling 'sources none sources'
  if [ $how = ice ]; then drops "$d"; key "$d" HYDRA-Parameters ICE-iter '0 1 0'; fi
  refused "$d" 'cycle 3 advances MOSE and a time-accurate IGLOO together in physical time' \
    "igloo refuse: IGLOO sharing steps again after a cycle it sat out, $how"
  expect "igloo refuse, $how: at the first step of cycle 3, as a resume that is not available" \
    eval "! grep -q 'cycle 3 step 1 ' '$d/run.log' && \
          grep -q 'IGLOO sat out the steps between.*is not available' '$d/run.log'"
done
# a restart from MOSE's field of 500, written in cycle 1 (MOSE alone) before IGLOO's first shared step: no population;
# its next field, at 1000, far past where the hold stops the run (a MOSE-alone step prints little: the pipe holds many)
d=$(alongside igloo-before-first '1000 60')
key "$d" HYDRA-Parameters MOSE-iter '1 1'; key "$d" HYDRA-Parameters IGLOO-coupling 'none sources'
key "$d" MOSE-IO sol-overwrite true; key "$d" MOSE-IO sol-diter 500
held "$d" "$d-restart" ' [MI2-report] cycle 1 step 511 '
i=$(iteration "$d-restart/OUTPUT/gas-field.tec")
expect "igloo refuse, before IGLOO's first shared step: the copy holds MOSE's field of 500 and no population (found $i)" \
  eval "[ '$i' = 500 ] && [ ! -e '$d-restart/OUTPUT/part-population.bin' ]"
key "$d-restart" MOSE-Parameters newrun false
again "$d-restart" run2.log 'first shared step has none' \
  "igloo refuse: a restart from a field written before IGLOO's first shared step"
d=$(alongside igloo-restart-refused 20); key "$d" MOSE-IO sol-diter 10; key "$d" MOSE-IO sol-overwrite true
go "$d"
cp -p "$d/OUTPUT/part-population.bin" "$d/population-20"
key "$d" MOSE-Parameters newrun false
again "$d" run2.log
cp -p "$d/population-20" "$d/OUTPUT/part-population.bin"
again "$d" run3.log 'is not of the gas field restored' "igloo refuse: a restart with the population of another time"
rm -f "$d/OUTPUT/part-population.bin"
again "$d" run4.log 'part-population.bin is missing' "igloo refuse: a restart without the population"

# --- three order ----------------------------------------------------------------------------------------------------
# three <name> [steps]: three-exchange in one cycle of steps that MOSE, ICE and IGLOO take together
three() {
  local d s; d=$(variant "$1" "$cases/three-exchange")
  key "$d" HYDRA-Parameters N-coupling "${2:-100000}"
  for s in MOSE ICE; do key "$d" $s-IO sol-diter 1000000000; key "$d" $s-IO shell-diter 100; done
  echo "$d"
}
# MOSE's step binds (both offers and the step of the three are above 3e-5 s): its cfl halved twice
for scheme in euler RK2 RK3; do
  for n in 1 2 4; do
    d=$(three three-order-$scheme-$n); both "$d" $scheme
    key "$d" HYDRA-Parameters time-threshold 3.2e-4
    key "$d" MOSE-Numerics cfl "$(python3 -c "print(0.6 / $n)")"
    python3 -B "$here/shared.py" perfect-gas "$d" 1044 400 || ko "$(basename "$d"): the gas could not be set"
    go "$d"
  done
  judge "three order, $scheme" three-order $scheme \
    "$run/three-order-$scheme-1" "$run/three-order-$scheme-2" "$run/three-order-$scheme-4"
done

# --- three euler ----------------------------------------------------------------------------------------------------
# one stage: ICE through the stage routines beside an IGLOO that exchanges nothing, against ICE's own euler step
for how in three none; do
  d=$(three three-euler-$how 50); both "$d" euler
  key "$d" IGLOO-Physics drag NoDrag; key "$d" IGLOO-Physics heat-transfer NoHeat
  if [ $how = none ]; then key "$d" HYDRA-Parameters IGLOO-coupling none; fi
  go "$d"
done
judge "three euler" same-as "$run/three-euler-three" "$run/three-euler-none" gas-field.tec drop-field.tec \
  drop-coupling.tec gas-residual-history.dat drop-residual-history.dat

# --- three mid ------------------------------------------------------------------------------------------------------
# one cycle of 600 steps, hydra's common output at step 300 (MOSE's and ICE's fields, ICE's hand-off, IGLOO's
# population); restart for the last 300
d=$(three three-mid 600); key "$d" HYDRA-Parameters time-threshold 1.0; key "$d" HYDRA-IO sol-diter 300
for s in MOSE ICE; do key "$d" $s-IO sol-overwrite true; done
held "$d" "$d-restart" ' [MI2-report] cycle 1 step 301 '
i=$(iteration "$d-restart/OUTPUT/gas-field.tec")
expect "three mid: the copy holds MOSE's field of iteration 300 (found $i)" [ "$i" = 300 ]
key "$d-restart" HYDRA-Parameters N-coupling 300
key "$d-restart" MOSE-Parameters newrun false; key "$d-restart" ICE-Parameters newrun false
again "$d-restart" run2.log
expect "three mid: IGLOO reads its population back" grep -q 'IGLOO restarts with its population from' \
  "$d-restart/run2.log"
judge "three mid" same "$d" "$d-restart" gas-field.tec drop-field.tec drop-coupling.tec part-population.bin

# --- three refuse ---------------------------------------------------------------------------------------------------
d=$(three three-stages 5); key "$d" ICE-Numerics time-scheme euler
refused "$d" 'a step the three share with different time-schemes is not available' \
  "three refuse: ICE's time-scheme other than MOSE's"
expect "three refuse: ICE's time-scheme, at set-up (no cycle begins)" eval "! grep -q 'Cycle 1 of' '$d/run.log'"
d=$(three three-tau 5); key "$d" ICE-Numerics tau-factor 0
refused "$d" 'which adds the two loads, is not available without it' "three refuse: tau-factor = 0"
expect "three refuse: tau-factor = 0, at set-up (no cycle begins)" eval "! grep -q 'Cycle 1 of' '$d/run.log'"

# --- three reread ---------------------------------------------------------------------------------------------------
# ICE reads its input.ini again at its iteration 100 ([ICE-IO] ini-diter); its time-scheme, set to euler while the
# run is held at step 5, is refused before the step after, which ICE would take with one stage of MOSE's three
d=$(three three-reread-scheme 200); key "$d" ICE-IO ini-diter 100
steer "$d" ' [MI2-report] cycle 1 step 5 ' ICE-Numerics time-scheme euler
n=$(grep -c ' \[MI2-report\] cycle 1 step ' "$d/run.log"); rc=$(cat "$d/rc" 2>/dev/null)
expect "three reread, ICE's time-scheme: the 100 steps up to ICE's re-read, none after (found $n)" [ "$n" = 100 ]
expect "three reread, ICE's time-scheme: refused (exit $rc)" eval "[ '$rc' != 0 ] && ! grep -q 'GAME OVER' '$d/run.log'"
expect "three reread, ICE's time-scheme: the stage counts named" \
  grep -qF "at MOSE's 3 stages, and ICE's time-scheme has 1: a step the three share" "$d/run.log"
# the same with ICE's time-accurate set to false: refused at the step after, as at set-up, not a cycle that goes on
# with ICE's last sources in force and ICE's clock behind
d=$(three three-reread-clock 200); key "$d" ICE-IO ini-diter 100
steer "$d" ' [MI2-report] cycle 1 step 5 ' ICE-Numerics time-accurate false
n=$(grep -c ' \[MI2-report\] cycle 1 step ' "$d/run.log"); rc=$(cat "$d/rc" 2>/dev/null)
expect "three reread, ICE's time-accurate: the 100 steps up to ICE's re-read, none after (found $n)" [ "$n" = 100 ]
expect "three reread, ICE's time-accurate: refused (exit $rc)" eval "[ '$rc' != 0 ] && ! grep -q 'GAME OVER' '$d/run.log'"
expect "three reread, ICE's time-accurate: one clock for MOSE and ICE" \
  grep -qF 'cycle 1 advances MOSE and ICE together, and only MOSE is time-accurate: the two need the same clock' \
  "$d/run.log"
# a finished cycle is not checked again: cycle 1 shares MOSE's steps with ICE and IGLOO (20 steps), cycle 2 with ICE
# alone (250). ICE's time-scheme, set to euler while the run is held at step 1, reaches ICE at its iteration 200 (cycle
# 2, step 180); hydra's re-read at cycle 2's step 190 finds cycle 2 coupled at first order, and lets cycle 1 be
d=$(three three-reread-done '20 250'); key "$d" HYDRA-Parameters MOSE-iter '1 1'; key "$d" HYDRA-Parameters ICE-iter '1 1'
key "$d" HYDRA-Parameters IGLOO-coupling 'sources none'; key "$d" HYDRA-IO ini-diter 190; key "$d" ICE-IO ini-diter 200
steer "$d" ' [MI2-report] cycle 1 step 1 ' ICE-Numerics time-scheme euler
n=$(grep -c ' \[MI2-report\] cycle 2 step ' "$d/run.log")
expect "three reread, a finished cycle: the run ends after cycle 2's 250 steps (found $n)" \
  eval "ended '$d/run.log' && [ '$n' = 250 ]"
expect "three reread, a finished cycle: hydra's re-read finds cycle 2 at first order" \
  grep -qF 'cycle 2 advances MOSE and ICE together in physical time with different time-schemes' "$d/run.log"

# --- three bound ----------------------------------------------------------------------------------------------------
d=$(three three-bound 60); both "$d" RK3
for s in ICE IGLOO; do key "$d" $s-Physics heat-transfer NoHeat; done
python3 -B "$here/shared.py" three-cloud "$d" 5 1e-6 || ko "three-bound: the drops could not be set"
python3 -B "$cases/igloo-exchange/make_population.py" "$d" 2 1e-6 || ko "three-bound: the parcels could not be set"
go "$d"
judge "three bound" three-bound "$d"
# ICE's dt-max (2e-7 s) below its relaxation step at tau-factor 0.5 and above the step of the three
d=$(three three-bound-half 60); both "$d" RK3
for s in ICE IGLOO; do key "$d" $s-Physics heat-transfer NoHeat; done
key "$d" ICE-Numerics tau-factor 0.5; key "$d" ICE-Numerics dt-max 2e-7
python3 -B "$here/shared.py" three-cloud "$d" 3 1e-6 || ko "three-bound-half: the drops could not be set"
python3 -B "$cases/igloo-exchange/make_population.py" "$d" 5 1e-6 || ko "three-bound-half: the parcels could not be set"
go "$d"
judge "three bound, tau-factor 0.5" three-bound "$d"
# ICE's dt-max (5e-8 s) below the step of the three (1.8e-7 s): every step is ICE's own; time-threshold sits within
# 1e-12 of the 100th step's end, so that step ends the run and is cut at the least offer, ICE's (a step cut at the
# step of the three would pass ICE's own and be refused). clip-end sums the steps as MOSE does (t0 + dt) and puts
# time-threshold half the window (about 3000 ulp) past the 100th step's end; a sum rounded otherwise moves by 50 ulp
d=$(three three-bound-cap 1000); both "$d" RK3
for s in ICE IGLOO; do key "$d" $s-Physics heat-transfer NoHeat; done
key "$d" ICE-Numerics dt-max 5e-8
key "$d" HYDRA-Parameters time-threshold "$(python3 -B "$here/shared.py" clip-end 5e-8 100)"
python3 -B "$here/shared.py" three-cloud "$d" 5 1e-6 || ko "three-bound-cap: the drops could not be set"
python3 -B "$cases/igloo-exchange/make_population.py" "$d" 2 1e-6 || ko "three-bound-cap: the parcels could not be set"
go "$d"
judge "three bound, ICE's dt-max" three-bound "$d"
judge "three bound, ICE's dt-max to the end" three-cap "$d" 100
# one stage: IGLOO's offer for euler in the step of the three
d=$(three three-bound-euler 120); both "$d" euler
for s in ICE IGLOO; do key "$d" $s-Physics heat-transfer NoHeat; done
python3 -B "$here/shared.py" three-cloud "$d" 5 1e-6 || ko "three-bound-euler: the drops could not be set"
python3 -B "$cases/igloo-exchange/make_population.py" "$d" 2 1e-6 || ko "three-bound-euler: the parcels could not be set"
go "$d"
judge "three bound, euler" three-bound "$d"
finish
