#!/bin/bash
# check.sh <run-dir> <exe>
# The reader of INPUT/<phase>coupling.txt (MI2_Chemistry). Each leg is a case with one edit of the file: a file that
# says the same in another way runs, and a wrong one stops the run at setup, with a message that names the file.
#   ice-al : aluminium burns in ICE, the oxide is born in ICE        (combustion, oxidiser, generated)
#   igloo-al-release : aluminium burns in IGLOO and carries its oxide (carry, carried, release)
#   igloo-evap : water evaporates in IGLOO                            (evaporation)
source "$(dirname "${BASH_SOURCE[0]}")/../../checklib.sh"

# deck <name> <case> <sed edit of the coupling file>: the case cut to one MOSE iteration, its file edited; the edit must
# change the file. f is the file.
deck() {
  d=$(variant "$1" "$cases/$2"); f=$d/INPUT/part-coupling.txt
  [ "$2" = igloo-al-release ] && f=$d/INPUT/partL-coupling.txt
  if [ "$2" = igloo-evap ]; then
    sed -i -e 's/^N-coupling *=.*/N-coupling    = 1/' -e 's/^MOSE-iter *=.*/MOSE-iter     = 1/' "$d/input.ini"
  fi
  cp "$f" "$f.0"; sed -i "$3" "$f"
  if [ -n "$3" ] && cmp -s "$f" "$f.0"; then ko "$1: the edit '$3' changed nothing"; fi
  rm -f "$f.0"
}
# refuse <name> <case> <sed edit> <message>: the run stops on the message, before any step
refuse() {
  deck "$1" "$2" "$3"; RUN_TIMEOUT=300 runin "$d"; local rc=$?
  if [ $rc -ne 0 ] && grep -F -- "$4" "$d/run.log" | grep -qF -- "$(basename "$f")" && ! grep -q 'Iter =' "$d/run.log"
  then ok "$1: refused at setup ($4)"
  else ko "$1: exit $rc; expected \"$4\" of $(basename "$f") before any step (see $d/run.log)"; fi
}

# --- the same file, written in another way --------------------------------------------------------------------------
deck same igloo-evap 's/^  gas H2O 1.0000000000e+00$/\tgas\t H2O   1.0D0\r/; s/^species .*/# a comment\n\n&/; s/^species \([^ ]*\) /species \1\nspecies /'
runin "$d"; expect "same: tabs, a comment, a blank line, the species on two lines, a Windows line end" ended "$d/run.log"

# --- the head of the file -------------------------------------------------------------------------------------------
refuse no-format    ice-al '/^format /d'                       'is the first one and does not read "format 1"'
refuse new-format   ice-al 's/^format 1/format 2/'             'gives the format 2, and this hydra reads the format 1'
refuse empty        ice-al 'd'                                 'is empty'
refuse no-gas       ice-al '/^gas phase/d'                     'has no gas line before its reactions'
refuse two-gas      ice-al 's/^gas phase=gas/&\n&/'            'is a second gas line'
refuse other-gas    ice-al 's/^gas phase=gas/gas phase=air/'   'names the gas phase "air"'
refuse other-name   ice-al 's/^species H2 H2O N2/species H2 CO N2/' 'names the species CO where the gas phase has H2O'
refuse other-order  ice-al 's/^species H2 H2O N2/species H2O H2 N2/' 'names the species H2O where the gas phase has H2'
refuse few-species  ice-al 's/^species H2 H2O N2/species H2 H2O/' 'names fewer species than the gas phase has'
refuse many-species ice-al 's/^species H2 H2O N2/& O2/'        'names more species than the gas phase has'
refuse head-word    ice-al 's/^species /spices /'              '"spices" is not a line of the head'

# --- a reaction -----------------------------------------------------------------------------------------------------
refuse no-home      ice-al 's/ phase=part$//'                  'has no phase='
refuse carried-home ice-al 's/^  generated \(.*\) phase=part$/  carried \1/' 'which only a carry reaction does'
refuse two-products ice-al 's/^  generated .*/&\n&/'           'is a second condensed product'
refuse no-product   ice-al '/^  generated /d'                  'that does not close the mass'
refuse no-process   ice-al 's/^reaction AL(L) combustion/reaction AL(L) burning/' 'names the process "burning"'
refuse no-material  ice-al 's/^reaction AL(L)/reaction MG(L)/' 'names the material MG(L), which ICE does not have'
refuse two-reactions ice-al 's/^reaction .*/&\n  gas N2 1.0\n&/' 'is a second combustion reaction of AL(L)'
refuse no-h298      ice-al 's/^\(reaction .*\) h298=.*/\1/'    'has no h298='
refuse empty-h298   ice-al 's/^\(reaction .*\) h298=.*/\1 h298=/' 'gives no value to h298'
refuse key-unknown  ice-al 's/^\(reaction .*\) h298=/\1 h300=/' 'holds the key "h300"'
refuse key-twice    ice-al 's/ phase=part$/ phase=part phase=part/' 'gives phase twice'
refuse line-unknown ice-al 's/^  oxidiser /  oxidizer /'       '"oxidizer" is not a line of a reaction'
refuse no-missing   ice-al '/^reaction /,$d'                   'has no combustion reaction for the ICE material AL(L)'

deck bad-home ice-al 's/ phase=part$/ phase=dust/'; runin "$d"; rc=$?
expect "bad-home: the oxide born in another phase than ICE's is refused (exit $rc)" eval "[ $rc != 0 ] &&
  grep -q 'is born in the phase of INPUT/dust-phase.txt, and ICE runs that of INPUT/part-phase.txt' '$d/run.log'"

# --- its gas species and oxidisers ----------------------------------------------------------------------------------
refuse gas-unknown  ice-al 's/^  gas H2 /  gas O2 /'           'names the gas species O2, which the gas phase does not have'
refuse gas-twice    ice-al 's/^  gas H2 .*/&\n&/'              'is a second gas line of H2 in the reaction'
refuse gas-short    ice-al 's/^  gas H2 .*/  gas H2/'          'does not read "gas <species> <kg/kg>"'
refuse gas-long     ice-al 's/^  gas H2 .*/& 1.5/'             'does not read "gas <species> <kg/kg>"'
refuse gas-zero     ice-al 's/^  gas H2 .*/  gas H2 0.0/'      'gives 0 kg of H2'
refuse gas-comma    ice-al 's/^  gas H2 1\./  gas H2 1,/'      'which is not a number'
refuse gas-nan      ice-al 's/^  gas H2 .*/  gas H2 NaN/'      'holds "NaN", which is not a number'
refuse gas-huge     ice-al 's/^  gas H2 .*/  gas H2 1e999/'    'holds "1e999", which is not a number'
refuse gas-mass     ice-al 's/^  gas H2 1\.1/  gas H2 1.2/'    'that does not close the mass'
refuse ox-unknown   ice-al 's/^  oxidiser H2O/  oxidiser O2/'  'names the gas species O2, which the gas phase does not have'
refuse ox-twice     ice-al 's/^  oxidiser .*/&\n&/'            'is a second oxidiser line of H2O'
refuse ox-zero      ice-al 's/^  oxidiser H2O .*/  oxidiser H2O 0/' 'gives H2O a weight that is not positive'

# --- evaporation, carry, release ------------------------------------------------------------------------------------
refuse evap-h298    igloo-evap 's/^reaction A evaporation/& h298=1.0/' 'gives h298 to an evaporation'
refuse evap-two     igloo-evap 's/^  gas H2O .*/  gas H2O 0.5\n  gas N2 0.5/' 'that does not give one gas species, its vapour'
refuse evap-ox      igloo-evap 's/^  gas H2O .*/&\n  oxidiser N2 1.0/' 'which only a combustion or a carry reaction has'
refuse evap-made    igloo-evap 's/^  gas H2O .*/&\n  generated A 1.0 h298=0 phase=part/' 'which only a combustion or a release reaction does'
refuse carry-empty  igloo-al-release '/^  carried /d'          'a carry reaction of AL(L) without its carried line'
refuse carry-self   igloo-al-release 's/^  carried AL2O3(L)/  carried AL(L)/' 'has AL(L) carry itself'
refuse carry-home   igloo-al-release 's/^  carried .*/& phase=partE/' 'does not read "carried <material> <kg/kg> h298=<J/kg>"'
refuse carry-none   igloo-al-release '/^reaction AL(L) carry/,/^  carried/d' 'has no carry reaction for the IGLOO material AL(L)'
refuse release-none igloo-al-release '/^reaction AL2O3(L) release/,$d' 'has no release reaction for the IGLOO material AL2O3(L)'

# --- no file, or the one of an earlier ATLAS ------------------------------------------------------------------------
deck no-file ice-al ''; mv "$f" "$d/INPUT/part-products.txt"; runin "$d"; rc=$?
expect "no-file: refused (exit $rc)" eval "[ $rc != 0 ] && grep -q 'part-coupling.txt is missing: run ATLAS GPB' '$d/run.log'"
expect "no-file: the file of an earlier ATLAS is named" \
  grep -q 'INPUT/part-products.txt is of an earlier ATLAS: the coupling file replaces it' "$d/run.log"
finish
