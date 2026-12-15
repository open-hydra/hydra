#!/bin/bash
# check.sh <run-dir> <exe>
# The hot re-read of input.ini ([HYDRA-IO] ini-diter): igloo-evap re-reading its file at every second coupling step.
#   the run ends without an [ERROR]: the keys of the solvers MI2 does not run (FUSS, the multigrid levels) are not
#   required of an MI2 input;
#   re-reading an unchanged file changes nothing: OUTPUT byte-identical to the run without the re-read. The IGLOO
#   sweeps before the re-reads (steps 1, 3, ..., 19 of 20) write their files, untagged under MOSE's sol-overwrite =
#   true, each set replaced by the next: 11 writing sweeps with the last, against 1.
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"

a=$(variant once "$cases/igloo-evap"); runin "$a"
b=$(variant reread "$cases/igloo-evap"); sed -i 's/^ini-diter *=.*/ini-diter = 2/' "$b/input.ini"
grep -q '^ini-diter = 2$' "$b/input.ini" || ko "the base has no ini-diter line to edit"
runin "$b"; rc=$?
expect "the run with the re-read ends (exit $rc)" ended "$b/run.log"
expect "OUTPUT byte-identical to the run without the re-read" diff -rq "$a/OUTPUT" "$b/OUTPUT"
na=$(grep -c ' \[IGLOO\] this sweep writes its files' "$a/run.log")
nb=$(grep -c ' \[IGLOO\] this sweep writes its files' "$b/run.log")
expect "IGLOO's writing sweeps: $nb with the re-reads (expected 11), $na without (expected 1)" eval "[ $nb = 11 ] && [ $na = 1 ]"
finish
