#!/bin/bash
# run.sh <scratch-dir>: regenerates bprime_tacot_n2.uniformT.dat in <scratch-dir> (PATO 3.1's createBprimeTable,
# then FUSS's assemble_uniform_T.py) and compares it with this directory's copy. README.md says how it was made.
set -u
here=$(cd "$(dirname "$0")" && pwd); root=$(cd "$here/../../.." && pwd)
dst=${1:?usage: run.sh <scratch-dir>}
mkdir -p "$dst" && cp "$here/createBprimeTable.inputs" "$dst/" && cd "$dst" || exit 2
set +u                                       # conda's and PATO's activation scripts read unset variables
source /opt/anaconda3/etc/profile.d/conda.sh && conda activate pato || exit 3
. "$PATO_DIR/src/applications/utilities/runFunctions/RunFunctions" && pato_init || exit 3
set -u
createBprimeTable createBprimeTable.inputs > log.createBprimeTable 2>&1 || { echo "createBprimeTable failed: $dst/log.createBprimeTable"; exit 4; }
python3 "$root/src/lib/FUSS/test/pyrolysis/ablation/tables/assemble_uniform_T.py" "$dst" bprime_tacot_n2.uniformT.dat || exit 5
cmp bprime_tacot_n2.uniformT.dat "$here/bprime_tacot_n2.uniformT.dat" && echo "identical to $here/bprime_tacot_n2.uniformT.dat"
