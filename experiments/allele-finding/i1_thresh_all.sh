#!/bin/bash
source ~/work/partis/.venv/bin/activate
cd /tmp/dralph/alrm/af
one() {
    O=$1; T="0.05 0.1 0.15 0.2"
    python i1_thresh.py $O $T
    R=$(python3 -c "import json;print(json.load(open('$O/score-i1.json'))['run'])")
    python score_e2e.py $R $O $O/f8smlink.json $(for t in $T; do echo $O/f8i1-t$t.json; done) > $O/score-i1t.json
}
export -f one
(for f in $(find rep/e2e -name f8i1.json); do dirname $f; done; ls -d /fh/fast/matsen_e/dralph/partis-germline-inference/rep-base10*/{main,ratio}/sample/*/mm-*/seed-*) | xargs -P 14 -I{} bash -c 'one {}'
echo I1TDONE
