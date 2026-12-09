#!/bin/bash
# check.sh <run-dir> <exe>
# hydra-MI2 with ICE on a cut-overlap mesh: cut-gas's box (Block1 owns the overlap; Block2's rows 1-3 retired, its row 4
# cut, open by 0.4, and merged with row 5, in both phases), closed by symmetry planes, and in momentum/ ice-exchange's
# box, periodic in x, around an interior owner. The coupler reads and writes what
# ICE and the gas hand each other at the cell that holds a merged pair, per unit volume of the pair, and never at a
# retired cell. ICE runs first order in space on a cut mesh (space-reconstruction = first-order in every deck). Each
# deck has a twin: the same deck on the one-block box (igloo-evap's mesh and boundary files, the initial files of
# ice-exchange or ice-evap; for momentum, ice-exchange's own files); check.py counts a cell's volume once (module doc)
# and V is the bounding box of the nodes.
# Decks, each run to its end, one thread:
#   exchange (exchange/): ice-exchange's frozen source (cycle 1 one forward-Euler ICE step, cycle 2 200 MOSE steps on
#     it). The set-up counts 20 cut cells (20 merged in pairs), 60 retired, over V (1e-12; the cut file's volumes too);
#     the drops' radius is dp/2; tau, the force and the energy ICE hands the gas match ice-exchange's closed forms
#     over V with ice-exchange's tolerances; the gas gains the energy handed (1e-8, every step 1e-7); the force, the
#     energy rate and the gas energy at the start equal the twin's (1e-12). The momentum the gas gains is judged on
#     momentum/ (here the walls' pressure acts on a closed box: no component is conserved).
#   momentum (momentum/): exchange on ice-exchange's box, periodic in x (Block2, ice-exchange's mesh), with an
#     interior owner (Block1, 12 x 10 cells of 4 mm rotated by 20 degrees about z, 17 mm or more from every face: the
#     cut region never reaches the periodic faces). The set-up counts 45 cut cells (30 merged in pairs: 10 of the 20
#     pairs are two cut cells), 55 retired; exchange's claims, and the momentum: the gas gains Fx t over the cells
#     counted once and every step Fx dt, and rho_p u_p / tau V t (1e-8: ice-exchange's); |dp_y|, |dp_z| <= 1e-10
#     |dp_x|; the gas's velocity over the cells not retired gains 0.05 u_p at least and stays uniform (1e-10); the
#     rate of the gain equals the twin's (1e-12: with the frozen source the force of C1 again, read here from the
#     gas's inventory over the cells counted once). The owner's 4 mm cells shorten the steps: 4.07e-4 s against the
#     twin's 7.50e-4 s over the 200 steps. Measured (ifx 2023.1; gfortran 13): the gain against Fx t 2.3e-15
#     (3.2e-16), each step 3.4e-13 (3.2e-13), |dp_y| 8.9e-14 (2.7e-14) |dp_x|, the velocity's spread 6.3e-12
#     (6.5e-12), the rate against the twin's 3.5e-15 (2.7e-16).
#   evap (input.ini): water drops at rest in N2 at 600 K evaporate, MOSE and ICE advance stage by stage (RK3 in
#     both). Every step's length is the twin's (1e-12); the run's balances (H2O, energy) close like the twin's
#     (within 10 times the twin's, a closure below 1e-14 counted as 1e-14); the gas gains what the drops lose, from
#     the solvers' states (1e-6 in H2O, 1e-8 in energy: ice-evap's); the drops lose, and ICE hands the gas, what the
#     twin's do and the gas gains the twin's energy (1e-12); a merged pair holds one ICE state; ICE's hand-off file
#     holds each pair's source on its cut member and nothing at the other member and at the retired cells (ICE's
#     fold).
#   retired: evap with 1000 times fewer drops of the same mass in ICE's retired cells (radius x10): evap's steps, the
#     drops' mass and energy losses over the cells counted once and the gas's energy gain (1e-12). The drops stay
#     slower than the live cells' so that ICE's step bound, which reads every cell (gas_relaxation_step), is the
#     live cells': 1e5 times more, smaller drops there shorten the first step 5.6 times.
#   channel: evap with MOSE in pseudo-time (a channel with an ICE end needs it), the source frozen after one
#     forward-Euler ICE step, 0.01 kg/m3 of steam in the gas and the channel cond = gas:H2O ICE:A constant
#     rate=0.1; channel-off, the same without the channel: ICE takes R V dt more in its step (1e-9), every MOSE
#     block hands the gas -R V and the channel reports moving R V (1e-12).
# The bounds against the twin and evap: 1e-12, from the measured agreement of the first run (ifx 2023.1: largest
# 8.2e-16 in exchange, 1.1e-13 in evap's step lengths, 1.4e-13 in its drops, a factor of 7 at least; gfortran 13, the
# compiler of CI: largest 2.3e-13, evap's step lengths, a factor of 4.4); the others are
# ice-exchange's, ice-evap's and ch-gas-ice's. The books print 9 digits: only closures are read from them.
# On the parent of the commit that couples ICE here, every deck stops at the set-up (the refusal of ICE on a cut mesh).
# With the coupler's every-cell loops (the base's reads, the refusal lifted) what fails depends on the regime: inside a
# stage-by-stage step (evap) the every-cell read is exact and the books after ICE's fold are 0.9375 of what the gas
# gains; with a frozen source or euler (exchange, momentum) the gain itself is off: exchange reports 0.9375 of the
# closed forms and of the twin's rates (the 20 partners' 0.0625 of V lost), momentum 0.9717 (its pairs' other members,
# 0.028 of V), and its gas gains that, with |dp_y| 7.9e-2 |dp_x| and a velocity spread of 3.3 (the report's inventory
# stays the one over the cells counted once, so the gain still matches the books); channel stops in ICE
# (add_absorption_rate asked at a retired cell). On main before the cut-overlap work (every cell at its own volume in
# the inventory too), momentum's gain is also 1.099 of Fx t (each step up to 0.33 off).
# Drag, heat and evaporation are Stokes's and the d2-law in the evaporating decks: Schiller-Naumann, Ranz-Marshall and
# CEM carry the square root of the slip's Reynolds number, which at zero slip turns round-off into a flow that grows
# (0.14 m/s in 5e-4 s on the twin): the cut box and the twin then agree to 1 % only.
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export OMP_NUM_THREADS=1

# key <dir> <section> <key> <value>: one key of a section of input.ini, replaced or added
key() {
  awk -v s="[$2]" -v k="$3" -v v="$4" '/^\[/ {if (in_s && !done) {print k " = " v; done = 1} in_s = ($0 == s)}
       in_s && $1 == k {if (!done) print k " = " v; done = 1; next} {print}
       END {if (in_s && !done) print k " = " v}' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  awk -v s="[$2]" -v k="$3" '/^\[/ {in_s = ($0 == s)} in_s && $1 == k {n++} END {exit n != 1}' "$1/input.ini" ||
    ko "$(basename "$1"): [$2] $3 could not be set"
}
# prep <deck>: make_case.py on the deck's own keys
prep() {
  python3 -B "$here/make_case.py" "$1" > "$1/make_case.log" 2>&1 || ko "$(basename "$1"): make_case.py ($1/make_case.log)"
}
# twin <name> <case> <input.ini>: the case's one-block files with igloo-evap's closed box and the deck's input.ini
twin() {
  local d; d=$(variant "$1" "$cases/$2")
  cp -p "$cases/igloo-evap/INPUT/gas-bc.txt" "$cases/igloo-evap/INPUT/part-bc.txt" "$d/INPUT/"
  cp -p "$3" "$d/input.ini"; prep "$d"; echo "$d"
}
# judge <mode> <dirs...>: check.py's lines counted; a check that does not run is a failure
judge() {
  local out rc; out=$(python3 -B "$here/check.py" "$@" 2>&1); rc=$?; echo "$out" | grep -v '^=='
  npass=$((npass + $(echo "$out" | grep -c '^PASS'))); nfail=$((nfail + $(echo "$out" | grep -c '^FAIL')))
  if [ $rc != 0 ] && [ "$(echo "$out" | grep -c '^FAIL')" = 0 ]; then ko "$1: check.py did not run (exit $rc)"; fi
}
clean() {  # clean <dir> <exit>: the run ends, no error line
  expect "$(basename "$1"): the run ends (exit $2)" ended "$1/run.log"
}

# --- exchange -------------------------------------------------------------------------------------------------------
x=$(variant exchange "$here/exchange"); prep "$x"; runin "$x"; clean "$x" $?
xt=$(twin exchange-twin ice-exchange "$here/exchange/input.ini"); runin "$xt"; clean "$xt" $?
judge exchange "$x" "$xt"

# --- momentum: the twin is ice-exchange with its own files (periodic in x) ------------------------------------------
o=$(variant momentum "$here/momentum"); prep "$o"; runin "$o"; clean "$o" $?
ot=$(variant momentum-twin "$cases/ice-exchange"); cp -p "$here/momentum/input.ini" "$ot/input.ini"; prep "$ot"
runin "$ot"; clean "$ot" $?
judge momentum "$o" "$ot"

# --- evap, retired --------------------------------------------------------------------------------------------------
c=$(variant evap "$here"); prep "$c"; runin "$c"; clean "$c" $?
ct=$(twin evap-twin ice-evap "$here/input.ini"); runin "$ct"; clean "$ct" $?
judge evap "$c" "$ct"
judge fold "$c"
r=$(variant retired "$here"); key "$r" cut-ice retired-np 1e-3; prep "$r"; runin "$r"; clean "$r" $?
judge retired "$r" "$c"

# --- channel --------------------------------------------------------------------------------------------------------
h=$(variant channel "$here")
key "$h" HYDRA-Parameters N-coupling "1 200"; key "$h" HYDRA-Parameters MOSE-iter "0 1"
key "$h" HYDRA-Parameters ICE-iter "1 0"; key "$h" HYDRA-Parameters time-accurate false
sed -i '/^time-threshold *=/d' "$h/input.ini"
key "$h" MOSE-Numerics time-accurate false; key "$h" ICE-Numerics time-scheme euler
key "$h" ICE-IO shell-diter 1; key "$h" cut-ice steam 0.01
h0=$run/channel-off; rm -rf "$h0"; cp -rp "$h" "$h0"
printf '\n[MI2-Channels]\ncond = gas:H2O ICE:A constant rate=0.1\n' >> "$h/input.ini"
for d in "$h" "$h0"; do prep "$d"; runin "$d"; clean "$d" $?; done
judge channel "$h" "$h0"
finish
