# beckstead.sh: sourced by twins/check.sh and burnout/check.sh.
# beckstead <case dir> <end key line> <end constant>: the material of the case burns with Beckstead on the twins'
# constants, ending with the given key (d-stop or d-burnout): the model in the solver's section, the constants in
# [GPB-Phase2] and on the material's line of the phase file, as ATLAS writes them. The gas is N2 alone: the drops burn
# in it as in a pure oxidiser (X = 1), at K-burn.
BECK='K-burn     = 6.95e-7\nn-burn     = 1.8\nT-ign      = 290\nbeta-part  = 0.3\nq-comb     = 1.0e6'
LINE='q-comb=1000000 T-burn=0 K-burn=6.95e-07 n-burn=1.8 beta-part=0.3 T-ign=290 d-stop=0 d-burnout=0'
# constants <phase file> <key=value>...: the constants on the line of the material A, each of which it must hold
constants() {
  local f=$1 c; shift
  for c in "$@"; do
    grep -q "^A .* ${c%%=*}=" "$f" || ko "$f: the line of A has no ${c%%=*}"
    sed -i "/^A /s/ ${c%%=*}=[^ ]*/ $c/" "$f"
  done
}
beckstead() {
  awk -v blk="$BECK\n$2" '/^\[/ {s = $0; print; if (s == "[GPB-Phase2]") printf "%s\n", blk; next}
       s == "[GPB-Phase2]" && $1 ~ /^(T-burn|K-burn|n-burn|T-ign|beta-part|q-comb|d-stop|d-burnout)$/ {next}
       s ~ /^\[(ICE|IGLOO)-Physics\]$/ && $1 == "combustion" {print "combustion = Beckstead"; next}
       {print}' "$1/input.ini" > "$1/ini" && mv "$1/ini" "$1/input.ini"
  grep -q '^combustion = Beckstead$' "$1/input.ini" || ko "$1: the burning model could not be set"
  constants "$1/INPUT/part-phase.txt" $LINE "$3"
}
