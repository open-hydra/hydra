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
#   refuse  : one clock only, several iterations per step, IGLOO
#   stages  : the same RK2 or RK3 in both: the step taken stage by stage is of that order (slip, drop temperature), and
#             the books of half, burnout and al, and the restart, hold as with euler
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
refused() {  # refused <dir> <message> <label>
  RUN_TIMEOUT=300 runin "$1"; local rc=$?
  expect "$3 (exit $rc)" eval "[ $rc != 0 ] && grep -qF -- '$2' '$1/run.log' && ! grep -q 'GAME OVER' '$1/run.log'"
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
refused "$d" 'and IGLOO iterates in it too' "refuse: IGLOO iterating beside them"
d=$(variant igloo-frozen "$cases/ice-igloo-burn")
key "$d" HYDRA-Parameters N-coupling '1 1'; key "$d" HYDRA-Parameters MOSE-iter '1 50'
go "$d"
finish
