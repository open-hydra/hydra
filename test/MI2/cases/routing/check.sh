#!/bin/bash
# check.sh <run-dir> <exe>
# The phases of a case (MI2_Mod_Import). hydra-MI2 gives the gas to MOSE; ICE and IGLOO choose their phase with the key
# `phase` of their own sections, which hydra does not read, and each says after its setup which one it runs. Each leg
# is igloo-evap cut to one MOSE iteration (ice-igloo-burn for two condensed solvers), then one edit; each must exit as
# expected and print the expected line.
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"

mk() {
  local d; d=$(variant "$1" "$cases/igloo-evap")
  sed -i -e 's/^N-coupling *=.*/N-coupling    = 1/' -e 's/^MOSE-iter *=.*/MOSE-iter     = 1/' "$d/input.ini"
  echo "$d"
}
# phase <dir> <section> <name>: the phase of a solver's section ('': no key)
phase() {
  awk -v s="[$2]" -v p="$3" '/^\[/ {in_s = ($0 == s)} in_s && /^phase *=/ {if (p != "") print "phase = " p; next} {print}' \
    "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
}
# leg <dir> <0|nz> <pattern> <label>: the exit code, and the pattern (grep -E) in the log
leg() {
  runin "$1"; local rc=$?
  if { [ "$2" = 0 ] && [ $rc -eq 0 ]; } || { [ "$2" = nz ] && [ $rc -ne 0 ]; }; then
    grep -qE -- "$3" "$1/run.log" && { ok "$4 (exit $rc)"; return; }
  fi
  ko "$4: exit $rc, wanted $2 and \"$3\" (see $1/run.log)"
}
I=IGLOO-Parameters

# --- the phase a solver names ---------------------------------------------------------------------------------------
d=$(mk named);          leg "$d" 0  "INPUT/part-phase\\.txt +condensed-dispersed, IGLOO$" "the phase IGLOO names"
d=$(mk no-key);         phase "$d" $I ''
                        leg "$d" nz "cannot open INPUT/phase.txt" "IGLOO names no phase and INPUT has no phase.txt"
d=$(mk wrong-key);      phase "$d" $I nosuch
                        leg "$d" nz "cannot open INPUT/nosuch-phase.txt" "IGLOO names a phase without a file"
d=$(mk gas-key);        phase "$d" $I gas
                        leg "$d" nz "INPUT/gas-phase.txt line 2" "IGLOO names the gas"
d=$(variant two-solvers "$cases/ice-igloo-burn")
                        leg "$d" 0  "INPUT/partE-phase\\.txt +condensed-dispersed, ICE$" "ICE and IGLOO, each its own phase"
expect "ICE and IGLOO, each its own phase: IGLOO's" grep -qE "INPUT/partL-phase\\.txt +condensed-dispersed, IGLOO$" "$d/run.log"
d=$(variant one-phase "$cases/ice-igloo-burn"); phase "$d" $I partE; sed -i '/^combustion *=/d' "$d/input.ini"
                        leg "$d" nz "ICE and IGLOO both run INPUT/partE-phase.txt" "two solvers name one phase"
d=$(mk unused);         sed -i 's/^IGLOO-coupling *=.*//' "$d/input.ini"
                        leg "$d" 0  "unused: no solver runs it" "a phase no solver runs: MOSE alone"

# --- the names of the phases ----------------------------------------------------------------------------------------
d=$(mk dash-name);      for f in "$d"/INPUT/part-*; do mv "$f" "${f/part-/part-E-}"; done
                        leg "$d" nz 'contains "-"' "a dash in a phase name"
d=$(mk substring);      for f in "$d"/INPUT/part-*; do cp -p "$f" "${f/part-/partL-}"; done
                        leg "$d" nz "is a substring of" "one phase name inside another"
d=$(mk unnamed);        for f in "$d"/INPUT/part-*; do mv "$f" "${f/part-/}"; done
                        leg "$d" nz "is an UNNAMED phase but the case has" "an unnamed phase beside named ones"
d=$(mk long-name);      for f in "$d"/INPUT/gas-*; do mv "$f" "${f/gas-/averyveryverylonggasname-}"; done
                        leg "$d" nz "does not fit MOSE's prefix buffer" "a name longer than MOSE's prefix"

# --- line 1 of a phase file -----------------------------------------------------------------------------------------
d=$(mk liquid);         sed -i '1s/.*/liquid-dispersed/' "$d/INPUT/part-phase.txt"
                        leg "$d" 0  "liquid-dispersed, IGLOO$" "liquid-dispersed to IGLOO"
d=$(mk solid);          sed -i '1s/.*/solid-dispersed/' "$d/INPUT/part-phase.txt"
                        leg "$d" 0  "solid-dispersed, IGLOO$" "solid-dispersed to IGLOO"
d=$(mk solid-bulk);     sed -i '1s/.*/solid-bulk/' "$d/INPUT/part-phase.txt"
                        leg "$d" nz "is a SOLID BULK phase" "solid-bulk refused"
d=$(mk two-gases);      sed -i '1s/.*/ideal-gas phase/' "$d/INPUT/part-phase.txt"
                        leg "$d" nz "two ideal-gas phases" "two gas phases"
d=$(mk no-gas);         rm -f "$d"/INPUT/gas-phase.txt
                        leg "$d" nz "no ideal-gas phase file found" "no gas phase"

d=$(mk schedule);       sed -i -e 's/^MOSE-iter *=.*/MOSE-iter     = 1 1/' -e 's/^IGLOO-coupling *=.*/IGLOO-coupling = sources sources/' "$d/input.ini"
                        leg "$d" nz "N-coupling has 1 values but MOSE-iter has 2" "a schedule list shorter than MOSE-iter"
finish
