#!/bin/bash
# check.sh <run-dir> <exe>
# IGLOO's under-relaxation across a MOSE restart: validation/evap-box (MOSE steady + IGLOO, source coupling) with
# relaxation = true (coefficient 0.5), blocks of M gas iterations.
#   one-go  : sweep, M iterations, sweep, M iterations;
#   part1   : sweep, M iterations, sweep; it leaves OUTPUT/gas-igloo-relaxation.bin, the source the gas last received,
#             with its field;
#   restart : part1 restarted (newrun = false): sweep on the restored gas, M iterations. The store is read back, the
#             block blends the new sweep's source with the one the gas had, and the gas field equals the one-go's.
# A store that cannot be used leaves the restart its first source whole, never a ramp from zero, with a warning:
#   missing : the restart without the file; stale: with the one-go's file (written at another MOSE iteration);
#   cut, tail: with the file cut to half its bytes, and without its last record. Each says why, completes, and ends
#             at less than half the distance
#             from the one-go of
#   zero    : the restart with a store of part1's iteration that holds no source (what a restart had before the file
#             existed: the first block ramps IGLOO's source up from zero). It ends away from the one-go: the claim on
#             `restart` is not vacuous.
# The distance is the largest difference of gas-field.tec's values, as a fraction of each variable's range (fields.py).
#   anew    : a new run (newrun = true) in part1's folder removes the store an earlier run left.
# A store that cannot be written (a directory at its temporary name, gas-igloo-relaxation.part.bin) is a warning,
# '[WARNING] OUTPUT/gas-igloo-relaxation.bin was not written (status N)', N > 0, and the run ends:
#   unwritten: part1 so planted: no store left, neither a file nor the directory renamed over its name;
#   kept     : the restart so planted: part1's store left as it was, byte for byte (its header iteration M, not 2M).
# A full disk, imitated by a limit on the size of every file the run writes (RLIMIT_FSIZE; SIGXFSZ blocked, so that a
# write past it fails instead of ending the run; the log goes through a pipe, out of its reach): gfortran loses the
# error of the write that empties its buffer (WRITE and CLOSE give 0, the file is cut; the store, under its 128 KiB
# buffer, reaches the disk at the close), ifx reports it at the write. Either way the same warning, and the run ends.
# MOSE writes no residual row in those runs (res-diter = 1000): built with ifx, it stops at a row it cannot write
# (forrtl: severe (38)).
#   full-1024, full-half, full-last: part1 so limited at 1024 bytes (the least the Intel OpenMP run-time library
#              starts with: it gives a shared-memory file that size), at half its store and one byte before the
#              store's end: no store left, nor its temporary file;
#   full-kept: the restart so limited at half part1's store: it reads part1's store, which is left byte for byte.
# The fields the limit cuts are not judged here (they are MOSE's, written through ORION).
# Not seen: sol-overwrite = false; a restart killed during the write of the store (the rename is the one of ICE's
# hand-off, which `restart` kills); threads other than the gate's.
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
here=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd); V=$(cd "$cases/../validation" && pwd)
M=100; F=OUTPUT/gas-igloo-relaxation.bin
# measured (ifx 2023.1, 1 and 4 threads): restart 0 (every value equal), zero 0.630, missing = stale = cut = tail 0.208
TOL=1e-12; FAR=0.1
READ="IGLOO's under-relaxation goes on from the source the gas had at MOSE iteration $M, read from $F"
WHOLE="The first relaxed MOSE block takes the source of IGLOO's sweep whole, not ramped from zero"
WARN=" [WARNING] MI2: IGLOO's under-relaxation store $F"

deck() {  # deck <name> <N-coupling> <MOSE-iter> <IGLOO-coupling>: evap-box with relaxation = true on that schedule
  local d; d=$(variant "$1" "$V/evap-box")
  sed -i -e "s/^N-coupling *=.*/N-coupling    = $2/" -e "s/^MOSE-iter *=.*/MOSE-iter     = $3/" \
         -e "s/^IGLOO-coupling *=.*/IGLOO-coupling = $4/" -e "s/^relaxation *=.*/relaxation    = true/" "$d/input.ini"
  echo "$d"; }
capped() {  # capped <bytes> <command...>: the command, every file it writes limited to <bytes> (RLIMIT_FSIZE, SIGXFSZ
            # blocked: a write past it fails); its output to run.log through a pipe, which the limit does not reach
  python3 -c '
import resource, shutil, signal, subprocess, sys
n = int(sys.argv[1])
def cap():
    signal.pthread_sigmask(signal.SIG_BLOCK, {signal.SIGXFSZ})
    resource.setrlimit(resource.RLIMIT_FSIZE, (n, n))
with open("run.log", "wb") as log:
    p = subprocess.Popen(sys.argv[2:], stdout=subprocess.PIPE, stderr=subprocess.STDOUT, preexec_fn=cap)
    shutil.copyfileobj(p.stdout, log)
    sys.exit(p.wait())' "$@"; }
again() {  # again <name> [command on the store, run in the copy]: part1 restarted for a sweep and M iterations;
           # with CAP set, every file it writes limited to CAP bytes (capped), no residual row (res-diter = 1000)
  local d=$run/$1; rm -rf "$d"; cp -rp "$p1" "$d"
  sed -i -e 's/^IGLOO-coupling *=.*/IGLOO-coupling = sources none/' -e '/^\[MOSE-Parameters\]/a newrun = false' "$d/input.ini"
  [ -n "${2:-}" ] && (cd "$d" && eval "$2")
  if [ -n "${CAP:-}" ]; then
    sed -i '/^\[MOSE-IO\]/a res-diter = 1000' "$d/input.ini"
    (cd "$d" && ulimit -s unlimited && KMP_STACKSIZE=100M capped "$CAP" timeout "${RUN_TIMEOUT:-3600}" "$exe")
  else
    (cd "$d" && ulimit -s unlimited && KMP_STACKSIZE=100M timeout "${RUN_TIMEOUT:-3600}" "$exe" > run.log 2>&1)
  fi; }
dist() { python3 -B "$here/fields.py" "$one/OUTPUT/gas-field.tec" "$run/$1/OUTPUT/gas-field.tec"; }
says() { grep -qF -- "$2" "$run/$1/run.log"; }

one=$(deck one-go "1 1 1" "0 $M $M" "sources sources none"); runin "$one"; expect "one-go: the run ends" ended "$one/run.log"
p1=$(deck part1 "1 1" "0 $M" "sources sources"); runin "$p1"; expect "part1: the run ends" ended "$p1/run.log"
expect "part1: the under-relaxation store is left with the field ($F, $(stat -c %s "$p1/$F" 2>/dev/null) bytes)" test -s "$p1/$F"

again restart
expect "restart: the run ends and reads the store back" eval "ended $run/restart/run.log && says restart \"$READ\""
dr=$(dist restart)
expect "restart: the gas field equals the one-go's (largest difference $dr of a variable's range, limit $TOL)" \
  python3 -c "import sys; sys.exit(not float('$dr') <= $TOL)"

again zero "python3 -B $here/fields.py --empty $F"
dz=$(dist zero)
expect "zero: a store without a source ramps the first block up from zero, away from the one-go (difference $dz, at least $FAR)" \
  eval "ended $run/zero/run.log && says zero \"$READ\" && python3 -c \"import sys; sys.exit(not float('$dz') >= $FAR)\""

for leg in missing stale cut tail; do
  case $leg in
    missing) again missing "rm $F"; why="is not used: it is missing";;
    stale)   again stale "cp $one/$F $F"; why="is not used: it is not of the gas field restarted from (written at MOSE iteration $((2*M)), the field is of $M)";;
    cut)     again cut "head -c $(( $(stat -c %s "$p1/$F") / 2 )) $F > $F.half && mv $F.half $F"; why="is not used: it is not whole";;
    tail)    again tail "head -c $(( $(stat -c %s "$p1/$F") - 8 )) $F > $F.short && mv $F.short $F"; why="is not used: it is not whole";;
  esac
  d=$(dist $leg)
  expect "$leg: the store $why; the first block takes the source whole and ends nearer the one-go (difference $d, under half of zero's $dz)" \
    eval "ended $run/$leg/run.log && says $leg \"$WARN $why\" && says $leg \"$WHOLE\" && python3 -c \"import sys; sys.exit(not float('$d') <= 0.5 * float('$dz'))\""
done

rm -rf "$run/anew"; cp -rp "$p1" "$run/anew"
(cd "$run/anew" && ulimit -s unlimited && KMP_STACKSIZE=100M timeout "${RUN_TIMEOUT:-3600}" "$exe" > run.log 2>&1)
expect "anew: a new run removes the store an earlier run left" \
  eval "ended $run/anew/run.log && says anew \"MOSE starts anew: $F of an earlier run removed\""

UNW="^ \[WARNING\] $F was not written (status [1-9][0-9]*)$"
u=$(deck unwritten "1 1" "0 $M" "sources sources")
(cd "$u" && rm -rf OUTPUT && mkdir -p OUTPUT/gas-igloo-relaxation.part.bin && ls INPUT/*phase.txt > filelist.txt \
   && ulimit -s unlimited && KMP_STACKSIZE=100M timeout "${RUN_TIMEOUT:-3600}" "$exe" > run.log 2>&1)
n=$(grep -c "$UNW" "$u/run.log")
expect "unwritten: the run ends, the store's write warned ($n warning(s)), no store left" \
  eval "ended $u/run.log && [ $n -ge 1 ] && [ ! -e $u/$F ]"
again kept "mkdir OUTPUT/gas-igloo-relaxation.part.bin"
n=$(grep -c "$UNW" "$run/kept/run.log")
expect "kept: the restart reads the store, its write warned ($n warning(s)), part1's store left byte for byte" \
  eval "ended $run/kept/run.log && says kept \"$READ\" && [ $n -ge 1 ] && cmp -s $p1/$F $run/kept/$F"

S=$(stat -c %s "$p1/$F"); L=$((S / 2))
for at in 1024:1024 half:$L last:$((S - 1)); do
  fu=$(deck full-${at%%:*} "1 1" "0 $M" "sources sources"); sed -i '/^\[MOSE-IO\]/a res-diter = 1000' "$fu/input.ini"
  (cd "$fu" && rm -rf OUTPUT && mkdir OUTPUT && ls INPUT/*phase.txt > filelist.txt && ulimit -s unlimited \
     && KMP_STACKSIZE=100M capped ${at#*:} timeout "${RUN_TIMEOUT:-3600}" "$exe")
  n=$(grep -c "$UNW" "$fu/run.log"); left=$(stat -c %s "$fu/$F" 2>/dev/null || echo no)
  expect "full-${at%%:*}: files limited to ${at#*:} bytes (store $S): the run ends, the store's write warned ($n warning(s)), no store left ($left bytes)" \
    eval "ended $fu/run.log && [ $n -ge 1 ] && [ ! -e $fu/$F ] && [ ! -e $fu/OUTPUT/gas-igloo-relaxation.part.bin ]"
done
CAP=$L again full-kept
n=$(grep -c "$UNW" "$run/full-kept/run.log")
expect "full-kept: files limited to $L bytes: the restart reads the store, its write warned ($n warning(s)), part1's store kept" \
  eval "ended $run/full-kept/run.log && says full-kept \"$READ\" && [ $n -ge 1 ] && cmp -s $p1/$F $run/full-kept/$F"
finish
