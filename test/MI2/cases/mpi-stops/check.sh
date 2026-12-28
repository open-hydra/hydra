#!/bin/bash
# check.sh <run-dir> <exe>
# The refusals, the stops and the readings that every rank must take together, on 2 MPI ranks (an MPI build of
# hydra-MI2), on mpi-ice's deck unless said. A refusal or a stop ends every rank with its message and an exit code that
# is neither 0 nor the time limit's 124 (a rank left waiting for the others would reach the limit). Claims:
#  igloo   : igloo-burn (a steady IGLOO) on 2 ranks is refused after IGLOO's set-up, by the coupler: no rank reaches
#            IGLOO's own refusal of a steady sweep in block mode (which a run past the coupler's stop meets);
#  setup   : rank 0 runs in one folder, rank 1 in another whose input.ini differs (an allowed key that MI2 refuses):
#            both ranks say that they did not read the same input.ini;
#  start   : the same two folders, rank 1's INPUT/part-phase.txt written otherwise (the same value), its
#            INPUT/part-coupling.txt removed or given a line its parser refuses, or its filelist.txt in another order:
#            every rank stops, naming the file (the coupling file is compared before it is parsed: a rank that parsed
#            first would stop alone, and the others would wait);
#  reread  : the same two folders, the files equal at the start, input.ini read again at every coupling step (each
#            leg MI2_REREAD_RUNS times, default 1): both ranks are stopped (SIGSTOP by the PIDs they wrote) once rank 0
#            has printed cycle 2's fifth report, cycle 2's N-coupling is set from 200 to 100 in one folder, the ranks
#            continued. In rank 1's folder: rank 0's text is every rank's, so the run goes on to step 200 and equals
#            the run without the edit (OUTPUT/ and report); in rank 0's: every rank ends cycle 2 at step 100, and the
#            run equals one given 100 from the start. The step at the stop is below 90 (the edit is read at a later
#            step, ini-diter = 1). The two legs are one claim: on correct code no rank reads rank 1's file, so its leg
#            passes only beside rank 0's, which shows the same edit at the same step is read;
#  handoff : mpi-ice on 2 ranks leaves ICE's hand-off; restarted from it (newrun = false for MOSE and ICE) on 2 ranks,
#            every rank reads it back, and OUTPUT/ and the report equal those of the restart on 1 rank; restarted with
#            rank 1 in a copy without the hand-off, every rank goes without it (ICE iterates in a time-accurate cycle:
#            every rank stops), with rank 1's reason and its number;
#  unwritable: folders at the temporary names of ICE's hand-off, MOSE's field and ICE's field (part-coupling.part.tec,
#            gas-field.part.tec, part-field.part.tec): rank 0 cannot write them and warns, '[WARNING] OUTPUT/<file> was
#            not written (status N)', for the three and for no other file, rank 1 warns nothing; no rank stops (exit 0
#            within the time limit: no rank waits for another; no launcher's abort line), both logs end, and
#            the other files of OUTPUT/ and the report equal those of handoff's run on 2 ranks, which leaves no
#            temporary file;
#  cleanup : rank 0 in one folder, rank 1 in another, each OUTPUT/ holding regular files at temporary names of the
#            hand-off, of MOSE's field and of ICE's field (part-coupling-x.part.tec, gas-field-x.part.tec,
#            part-field-x.part.tec, as a stopped run leaves them): rank 0's three removed (the coupler's line counts
#            its one), rank 1's three kept and no line in its log: rank 0, which writes the files, alone removes their
#            temporary files, at the start and at the end; rank 1's folder gets no hand-off; rank 0's OUTPUT/ and report
#            equal handoff's run;
#  invalid : [HYDRA-IO] atomic-output = sometimes: every rank stops at set-up, naming the value, before any step;
#  relax   : mpi-igloo (a time-accurate IGLOO on MOSE's partition) in two cycles, 100 steps with IGLOO and 130 with
#            IGLOO frozen (IGLOO-coupling = none), input.ini given relaxation = true once cycle 1 has begun and read
#            at cycle 2's step 120: MOSE blends IGLOO's frozen sources, each rank in its own blocks; the runs on 1
#            and 2 ranks end, every block of each under-relaxation store holds a value, and rank 0 writes the store
#            of every block: the store on 2 ranks equals the one-rank store byte for byte;
#  relax-full: relax's run on 2 ranks with [HYDRA-IO] atomic-output = nosync and, once cycle 1 has begun, a symbolic
#            link to /dev/full at the store's temporary name (gas-igloo-relaxation.part.bin; a full disk, which
#            gfortran does not report at the write nor at the close), MOSE's field written at the end only
#            (sol-diter = 1000), so that the store's one write is at the end of the run: the runs end, rank 0 warns
#            that the store was not written, rank 1 warns nothing, and no store is left, neither a file nor the link
#            renamed over its name. Only a gfortran build reaches the coupler's size check here: built with ifx, the
#            write itself reports the full disk.
# The runs compared give the files and parts of run.log of mpi-ice/rank-files.txt.
# MI2_MPIEXEC names the launcher (default mpiexec); one thread per rank.
export LC_ALL=C OMP_NUM_THREADS=1
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"
M2=$(dirname "$cases"); mpx=${MI2_MPIEXEC:-mpiexec}; lim=${RUN_TIMEOUT:-300}; want=$cases/mpi-ice/rank-files.txt
command -v "$mpx" > /dev/null || { ko "no $mpx on PATH: load the MPI environment"; finish; }
# stopped <label> <exit> <log> <message>...: refused or stopped with every message in the log, before GAME OVER
stopped() {
  local l=$1 rc=$2 log=$3 m ok=1; shift 3
  [ "$rc" != 0 ] && [ "$rc" != 124 ] && ! grep -q 'GAME OVER' "$log" || ok=0
  for m in "$@"; do grep -qF -- "$m" "$log" || ok=0; done
  expect "$l (exit $rc)" [ $ok = 1 ]
}
# prep <dir> [keep]: its filelist.txt, and an empty OUTPUT/ unless keep
prep() { (cd "$1" && { [ "${2:-}" = keep ] || { rm -rf OUTPUT && mkdir OUTPUT; }; } && ls INPUT/*phase.txt > filelist.txt); }
# go <dir> <ranks>: the run of <dir> as it is (its OUTPUT/ kept)
go() { (cd "$1" && ulimit -s unlimited && KMP_STACKSIZE=100M timeout "$lim" "$mpx" -n "$2" "$exe" > run.log 2>&1); }
# pair <a> <b>: rank 0 in <a>, rank 1 in <b>, each with its own files; log <a>/run.log
pair() { (cd "$1" && ulimit -s unlimited && KMP_STACKSIZE=100M timeout "$lim" "$mpx" -n 1 "$exe" : -n 1 \
            bash -c "cd '$2' && exec '$exe'" > run.log 2>&1); }
restart() {  # restart <run dir> <dir>: a copy of the run, newrun = false for MOSE and ICE
  rm -rf "$2"; cp -rp "$1" "$2"; rm -f "$2"/MI2-rank*.log
  sed -i -e '/^\[MOSE-Parameters\]/a newrun = false' -e '/^\[ICE-Parameters\]/a newrun = false' "$2/input.ini"
  [ "$(grep -c '^newrun = false$' "$2/input.ini")" = 2 ] || ko "$(basename "$2"): newrun not set"
}

# --- igloo
d=$(variant igloo "$cases/igloo-burn"); prep "$d"; go "$d" 2; rc=$?
stopped "igloo: a steady IGLOO on 2 ranks refused" $rc "$d/run.log" \
  '[ERROR] MI2: a steady IGLOO ([IGLOO-Numerics] time-accurate = false) on more than one MPI rank is not available yet'
expect "igloo: stopped by the coupler, before IGLOO's own refusal of a steady sweep on ranks" \
  eval "! cat '$d/run.log' '$d'/MI2-rank*.log 2> /dev/null | grep -qF 'IGLOO: block mode: solve is not available yet'"

# --- setup
a=$(variant setup-a "$cases/mpi-ice"); b=$(variant setup-b "$cases/mpi-ice")
printf '\n[HYDRA-Multigrid]\ncycle = v\n' >> "$b/input.ini"; prep "$a"; prep "$b"; pair "$a" "$b"; rc=$?
SAME='[ERROR] MI2: the MPI ranks did not all read the same input.ini'
stopped "setup: input.ini differs between the ranks at set-up: rank 0 says so" $rc "$a/run.log" "$SAME"
expect "setup: rank 1 says so in its log" grep -qF -- "$SAME" "$b/MI2-rank1.log"

# --- start
for what in phase coupling coupling-bad list; do
  a=$(variant start-$what-a "$cases/mpi-ice"); b=$(variant start-$what-b "$cases/mpi-ice"); prep "$a"; prep "$b"
  case $what in
    phase)    f=INPUT/part-phase.txt; sed -i 's/ emissivity=0 / emissivity=0.0 /' "$b/$f"
              [ "$(grep -c ' emissivity=0.0 ' "$b/$f")" = 1 ] || ko "start-phase: no emissivity token to edit" ;;
    coupling) f=INPUT/part-coupling.txt; rm -f "$b/$f" ;;
    coupling-bad) f=INPUT/part-coupling.txt; printf 'bogus line\n' >> "$b/$f"
              [ "$(tail -1 "$b/$f")" = 'bogus line' ] || ko "start-coupling-bad: no line added" ;;
    list)     f=filelist.txt; tac "$a/$f" > "$b/$f"
              [ "$(sort "$a/$f")" = "$(sort "$b/$f")" ] && ! cmp -s "$a/$f" "$b/$f" || ko "start-list: no other order" ;;
  esac
  pair "$a" "$b"; rc=$?
  m="[ERROR] MI2: the MPI ranks did not all read the same $f"
  stopped "start-$what: rank 1's $f differs: every rank stops, naming it" $rc "$a/run.log" "$m"
  expect "start-$what: rank 1 says so in its log" grep -qF -- "$m" "$b/MI2-rank1.log"
done

# --- reread
# held <a> <b> <folder>: the pair of <a> (rank 0) and <b> (rank 1), each rank writing its PID; once rank 0 printed
# cycle 2's fifth report both ranks are stopped, cycle 2's N-coupling of <folder>/input.ini set to 100, the ranks
# continued; at: cycle 2's reports rank 0 had printed when stopped (-1: no stop), edited: the lines so set
held() {
  local a=$1 b=$2 w=$3 n=0 p0 p1 pid
  rm -f "$a/solver.pid" "$b/solver.pid" "$a/rc"; at=-1; edited=0
  ( cd "$a" && ulimit -s unlimited && GFORTRAN_UNBUFFERED_PRECONNECTED=y KMP_STACKSIZE=100M timeout "$lim" "$mpx" \
      -n 1 bash -c "echo \$\$ > solver.pid && exec '$exe'" : -n 1 bash -c "cd '$b' && echo \$\$ > solver.pid && exec '$exe'" \
      > run.log 2>&1; echo $? > rc ) &
  pid=$!
  until grep -q '\[MI2-report\] cycle 2 step 5 ' "$a/run.log" 2> /dev/null || [ $n -ge 2400 ] || ! kill -0 $pid 2> /dev/null; do
    sleep 0.05; n=$((n + 1))
  done
  p0=$(cat "$a/solver.pid" 2> /dev/null); p1=$(cat "$b/solver.pid" 2> /dev/null)
  if [ -n "$p0" ] && [ -n "$p1" ]; then
    if kill -STOP "$p0" "$p1" 2> /dev/null; then
      sleep 0.5
      at=$(grep -c '\[MI2-report\] cycle 2 step ' "$a/run.log")
      sed -i 's/^N-coupling *= *1 200$/N-coupling    = 1 100/' "$w/input.ini"
      edited=$(grep -c '^N-coupling    = 1 100$' "$w/input.ini")
    fi
    kill -CONT "$p0" "$p1" 2> /dev/null
  fi
  wait $pid
}
u=$(variant reread-one "$cases/mpi-ice"); sed -i 's/^ini-diter *=.*/ini-diter = 1/' "$u/input.ini"
grep -q '^ini-diter = 1$' "$u/input.ini" || ko "reread: no ini-diter line to edit"
c=$(variant reread-100 "$u"); sed -i 's/^N-coupling *=.*/N-coupling    = 1 100/' "$c/input.ini"
grep -q '^N-coupling    = 1 100$' "$c/input.ini" || ko "reread: no N-coupling line to edit"
prep "$u"; go "$u" 2; expect "reread: the run on two ranks in one folder ends" ended "$u/run.log"
prep "$c"; go "$c" 2; expect "reread: the run given cycle 2's 100 steps from the start ends" ended "$c/run.log"
nr=${MI2_REREAD_RUNS:-1}
[[ "$nr" =~ ^[0-9]+$ ]] && [ "$nr" -ge 1 ] || { ko "reread: MI2_REREAD_RUNS = '$nr': at least one run"; nr=0; }
for who in 1 0; do
  k=0; ats=''
  for i in $(seq 1 "$nr"); do
    a=$(variant reread-$who-$i-a "$u"); b=$(variant reread-$who-$i-b "$u"); prep "$a"; prep "$b"
    if [ $who = 1 ]; then held "$a" "$b" "$b"; else held "$a" "$b" "$a"; fi
    rc=$(cat "$a/rc" 2> /dev/null); last=$(grep -c '\[MI2-report\] cycle 2 step ' "$a/run.log")
    ats="$ats $at/$last"
    if [ $who = 1 ]; then ref=$u; end=200; else ref=$c; end=100; fi
    python3 "$M2/rank_compare.py" "$ref" "$a" 0 --expect "$want" > "$a/compare.txt" 2>&1; same=$?
    if [ "$edited" = 1 ] && [ "$at" -ge 5 ] && [ "$at" -lt 90 ] && [ "$rc" = 0 ] && ended "$a/run.log" \
       && grep -q 'GAME OVER' "$b/MI2-rank1.log" && [ "$last" = $end ] && [ $same = 0 ]; then
      k=$((k + 1))
    else
      echo "      reread-$who-$i: edited $edited, stopped at step $at, exit $rc, cycle 2 ended at step $last; $(grep -c '^FAIL' "$a/compare.txt") FAIL in the comparison with $(basename "$ref")"
    fi
  done
  if [ $who = 1 ]; then
    expect "reread: rank 1's N-coupling 100 from a stopped step (step at the stop / last step:$ats): $k of $nr runs go on to step 200 and equal the run without the edit" \
      [ $k = "$nr" ]
  else
    expect "reread: rank 0's N-coupling 100 from a stopped step (step at the stop / last step:$ats): $k of $nr runs end cycle 2 at step 100 on every rank and equal the run given 100 from the start" \
      [ $k = "$nr" ]
  fi
done

# --- handoff
w=$(variant handoff "$cases/mpi-ice"); prep "$w"; go "$w" 2
expect "handoff: the run on 2 ranks ends with ICE's hand-off" eval "ended '$w/run.log' && [ -f '$w/OUTPUT/part-coupling.tec' ]"
USED="[MI2] ICE restarts with what its last coupling step handed the gas"
for r in 1 2; do restart "$w" "$run/read-r$r"; prep "$run/read-r$r" keep; go "$run/read-r$r" $r; done
expect "handoff: restarted on 2 ranks, every rank reads it back" \
  eval "ended '$run/read-r2/run.log' && grep -qF -- '$USED' '$run/read-r2/run.log' && grep -qF -- '$USED' '$run/read-r2/MI2-rank1.log'"
expect "handoff: the restart on 2 ranks = the restart on 1 rank (OUTPUT/ and [MI2-report])" \
  python3 "$M2/rank_compare.py" "$run/read-r1" "$run/read-r2" 0 --expect "$want"
restart "$w" "$run/miss-a"; restart "$w" "$run/miss-b"; rm -f "$run/miss-b/OUTPUT/part-coupling.tec"
prep "$run/miss-a" keep; prep "$run/miss-b" keep; pair "$run/miss-a" "$run/miss-b"; rc=$?
MISS='OUTPUT/part-coupling.tec is missing'; WHO='(on MPI rank 1; another rank had none)'
stopped "handoff: rank 1 without it: every rank goes without it and stops, rank 0 with rank 1's reason" $rc \
  "$run/miss-a/run.log" "$MISS" "$WHO"
expect "handoff: rank 1 says the same in its log" eval "grep -qF -- '$MISS' '$run/miss-b/MI2-rank1.log' && grep -qF -- '$WHO' '$run/miss-b/MI2-rank1.log'"

# --- the coupler's files on ranks ([HYDRA-IO] atomic-output): handoff's run on 2 ranks, $w, is the reference
# warned <log>: the files the warnings of a failed write name, sorted
warned() { sed -n 's/^ \[WARNING\] OUTPUT\/\([^ ]*\) was not written (status [1-9][0-9]*)\(: .*\)\{0,1\}$/\1/p' "$1" | sort -u | tr '\n' ' '; }
expect "unwritable: handoff's run on 2 ranks leaves no temporary file in OUTPUT/" \
  eval "ended '$w/run.log' && [ -z \"\$(find '$w/OUTPUT' -name '*.part*')\" ]"
d=$(variant unwritable "$cases/mpi-ice"); prep "$d"
for f in part-coupling.part.tec gas-field.part.tec part-field.part.tec; do mkdir "$d/OUTPUT/$f"; done; go "$d" 2; rc=$?
expect "unwritable: no rank stops, none waits past the time limit (exit $rc)" [ "$rc" = 0 ]
expect "unwritable: rank 0's log ends (GAME OVER, no [ERROR])" ended "$d/run.log"
expect "unwritable: rank 1's log ends" ended "$d/MI2-rank1.log"
expect "unwritable: no launcher's abort line" eval "! grep -qE 'MPI_ABORT was invoked|MPI_Abort\\(' '$d/run.log'"
v=$(warned "$d/run.log")
expect "unwritable: rank 0 warned [$v], expected gas-field.tec part-coupling.tec part-field.tec" \
  [ "$v" = "gas-field.tec part-coupling.tec part-field.tec " ]
v=$(warned "$d/MI2-rank1.log")
expect "unwritable: rank 1 warned [$v] in a log that ends, expected none" eval "ended '$d/MI2-rank1.log' && [ -z '$v' ]"
printf '%s\n' gas-residual-history.dat part-residual-history.dat '[MI2-report]' > "$d/expect.txt"
expect "unwritable: the other files of OUTPUT/ and [MI2-report] equal handoff's run" \
  python3 "$M2/rank_compare.py" "$w" "$d" 0 --expect "$d/expect.txt" --skip '^(gas-field|part-field|part-coupling)\.tec$|\.bin$'

LEFT=(part-coupling-x.part.tec gas-field-x.part.tec part-field-x.part.tec)
a=$(variant cleanup-a "$cases/mpi-ice"); b=$(variant cleanup-b "$cases/mpi-ice"); prep "$a"; prep "$b"
for f in "${LEFT[@]}"; do echo "left by a stopped run" > "$a/OUTPUT/$f"; echo "left by a stopped run" > "$b/OUTPUT/$f"; done
pair "$a" "$b"; rc=$?
expect "cleanup: the run ends (exit $rc)" [ "$rc" = 0 ]
expect "cleanup: rank 0's log ends" ended "$a/run.log"
expect "cleanup: rank 1's log ends" ended "$b/MI2-rank1.log"
v=''; for f in "${LEFT[@]}"; do [ -e "$a/OUTPUT/$f" ] && v="$v $f"; done
expect "cleanup: rank 0's folder: ${LEFT[*]} removed (left:${v:- none})" [ -z "$v" ]
expect "cleanup: rank 0 counts the coupler's one" \
  grep -qxF " [MI2] 1 temporary file(s) of the coupler's files a stopped run left in OUTPUT/ removed" "$a/run.log"
v=''; for f in "${LEFT[@]}"; do [ -f "$b/OUTPUT/$f" ] || v="$v $f"; done
expect "cleanup: rank 1's folder: ${LEFT[*]} kept (removed:${v:- none})" [ -z "$v" ]
expect "cleanup: rank 1 counts none, in a log that ends" eval "ended '$b/MI2-rank1.log' && ! grep -q 'temporary file(s)' '$b/MI2-rank1.log'"
v=$(cd "$b/OUTPUT" && ls -A | grep -vxF -e "${LEFT[0]}" -e "${LEFT[1]}" -e "${LEFT[2]}" | tr '\n' ' ')
expect "cleanup: rank 1's folder gets no hand-off (its OUTPUT/ holds besides them: [$v])" \
  eval "[ ! -e '$b/OUTPUT/part-coupling.tec' ] && [ -z \"\$(cd '$b/OUTPUT' && ls -A | grep '^part-coupling' | grep -vxF '${LEFT[0]}')\" ]"
expect "cleanup: rank 0's OUTPUT/ and [MI2-report] equal handoff's run" \
  python3 "$M2/rank_compare.py" "$w" "$a" 0 --expect "$want"

d=$(variant invalid "$cases/mpi-ice"); sed -i '/^\[HYDRA-IO\]/a atomic-output = sometimes' "$d/input.ini"
[ "$(grep -c '^atomic-output = sometimes$' "$d/input.ini")" = 1 ] || ko "invalid: no [HYDRA-IO] line added"
prep "$d"; go "$d" 2; rc=$?
BAD='[ERROR] [HYDRA-IO] atomic-output = sometimes is not one of true, nosync, false'
stopped "invalid: every rank stops at set-up, rank 0 naming the value" $rc "$d/run.log" "$BAD"
expect "invalid: rank 1 names it in its log" grep -qF -- "$BAD" "$d/MI2-rank1.log"
expect "invalid: before any step" eval "! grep -q -- '--- Cycle 1' '$d/run.log'"

# --- relax: IGLOO's under-relaxation store on ranks. relaxation = true is refused wherever a time-accurate IGLOO (the
# only IGLOO on ranks) couples; a re-read can turn it on in a later cycle where IGLOO is frozen (IGLOO-coupling = none),
# whose sources MOSE then blends, each rank in its own blocks
STORE=OUTPUT/gas-igloo-relaxation.bin; PART=OUTPUT/gas-igloo-relaxation.part.bin
relaxdeck() {  # relaxdeck <label>: rd, mpi-igloo in two cycles, 100 steps with IGLOO and 130 with IGLOO frozen, input.ini
  # read again at step 120 of a cycle (only in cycle 2)
  rd=$(variant "$1" "$cases/mpi-igloo")
  sed -i -e 's/^N-coupling *=.*/N-coupling    = 100 130/' -e 's/^MOSE-iter *=.*/MOSE-iter     = 1 1/' \
         -e 's/^IGLOO-coupling *=.*/IGLOO-coupling = sources none/' -e 's/^ini-diter *=.*/ini-diter = 120/' "$rd/input.ini"
  [ "$(grep -cxE 'N-coupling += 100 130|MOSE-iter += 1 1|IGLOO-coupling = sources none|ini-diter = 120' "$rd/input.ini")" = 4 ] \
    || ko "$1: the deck's keys not set"
  prep "$rd"
}
# relaxrun <dir> <ranks> [full]: the run; once cycle 1 has begun, input.ini given relaxation = true (0.5), which the
# re-read at cycle 2's step 120 takes, and with full a link to /dev/full at the store's temporary name; rel: the report
# lines of cycle 2 printed at the edit
relaxrun() {
  local d=$1 n=0 pid
  ( cd "$d" && ulimit -s unlimited && KMP_STACKSIZE=100M timeout "$lim" "$mpx" -n "$2" "$exe" > run.log 2>&1 ) &
  pid=$!
  until grep -q -- '--- Cycle 1' "$d/run.log" 2> /dev/null || [ $n -ge 2400 ] || ! kill -0 $pid 2> /dev/null; do
    sleep 0.05; n=$((n + 1))
  done
  [ "${3:-}" = full ] && ln -s /dev/full "$d/$PART"
  sed -i 's/^relaxation *=.*/relaxation    = true\nrelaxation-coeff = 0.5/' "$d/input.ini"
  rel=$(grep -c '\[MI2-report\] cycle 2 step ' "$d/run.log")
  [ "$(grep -cxE 'relaxation += true|relaxation-coeff = 0\.5' "$d/input.ini")" = 2 ] || rel=edit-failed
  wait $pid
}
# store_cmp <store> <store>: the same blocks and variables, every block of each holding a value other than zero, and
# the largest difference of a variable, against its largest value, within RELAX_TOL (default 0)
store_cmp() {
  python3 - "$1" "$2" "${RELAX_TOL:-0}" << 'EOF'
import struct, sys
def load(p):
    b = open(p, 'rb').read(); o = 0
    def take(fmt):
        nonlocal o
        v = struct.unpack_from(fmt, b, o); o += struct.calcsize(fmt); return v
    head, it = take('<8si'); nb, nv = take('<ii'); dims = [take('<3i') for _ in range(nb)]
    has = [x != 0 for x in take('<%di' % nv)]; data = {}
    for v in range(nv):
        if not has[v]: continue
        for k in range(nb):
            n = dims[k][0] * dims[k][1] * dims[k][2]; data[v, k] = take('<%dd' % n)
    tail = take('<8s')[0]
    nz = sum(any(any(x != 0 for x in data[v, k]) for v in range(nv) if (v, k) in data) for k in range(nb))
    return (head, it, nb, nv, dims, has, tail, o == len(b)), data, nz
(ha, a, na), (hb, b, nbz), tol = load(sys.argv[1]), load(sys.argv[2]), float(sys.argv[3])
worst = 0.0
for (v, k), x in a.items():
    top = max(abs(y) for (w, kk), z in a.items() if w == v for y in z) or 1.0
    worst = max(worst, max(abs(p - q) for p, q in zip(x, b.get((v, k), [0.0] * len(x)))) / top)
same = ha == hb and ha[7] and set(a) == set(b)
print('%d blocks; holding a value other than zero: %d and %d; layout %s; largest difference %.3e' %
      (ha[2], na, nbz, 'equal' if same else 'differs', worst))
sys.exit(0 if same and na == ha[2] and nbz == hb[2] and worst <= tol else 1)
EOF
}
relaxdeck relax-r1; r1=$rd; relaxdeck relax-r2; r2=$rd; relaxrun "$r1" 1; e1=$rel; relaxrun "$r2" 2; e2=$rel
expect "relax: the runs on 1 and 2 ranks end, each with the store (cycle 2's report lines at the edit: $e1, $e2)" \
  eval "[ '$e1' = 0 ] && [ '$e2' = 0 ] && ended '$r1/run.log' && ended '$r2/run.log' && ended '$r2/MI2-rank1.log' \
        && [ -f '$r1/$STORE' ] && [ -f '$r2/$STORE' ]"
v=$(store_cmp "$r1/$STORE" "$r2/$STORE"); rc=$?
expect "relax: every block of each store holds a value other than zero, the values within ${RELAX_TOL:-0} ($v)" [ $rc = 0 ]
expect "relax: rank 0 wrote the store of every block: the store on 2 ranks = the one-rank store, byte for byte" \
  cmp -s "$r1/$STORE" "$r2/$STORE"

# --- relax-full
relaxdeck relax-full; rf=$rd
sed -i -e '/^\[HYDRA-IO\]/a atomic-output = nosync' -e 's/^sol-diter *=.*/sol-diter     = 1000/' "$rf/input.ini"
[ "$(grep -cxE 'atomic-output = nosync|sol-diter += 1000' "$rf/input.ini")" = 2 ] || ko "relax-full: the deck's keys not set"
relaxrun "$rf" 2 full; ef=$rel
UNW="^ \[WARNING\] $STORE was not written (status [1-9][0-9]*)$"
w0=$(grep -c "$UNW" "$rf/run.log"); w1=$(grep -c "$UNW" "$rf/MI2-rank1.log")
expect "relax-full: the runs end (cycle 2's report lines at the edit: $ef), rank 0 warns that the store was not written ($w0 warning(s)), rank 1 warns nothing ($w1)" \
  eval "[ '$ef' = 0 ] && ended '$rf/run.log' && ended '$rf/MI2-rank1.log' && [ $w0 = 1 ] && [ $w1 = 0 ]"
expect "relax-full: no store left, neither a file nor the link renamed over its name, nor the link at its temporary name" \
  eval "[ ! -e '$rf/$STORE' ] && [ ! -L '$rf/$STORE' ] && [ ! -e '$rf/$PART' ] && [ ! -L '$rf/$PART' ]"
finish
