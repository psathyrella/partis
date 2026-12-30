#!/bin/bash
# I1 using every clone-collapsed read (no 23-mutation cap), on top of smoothed prototype + link; rescored at b = 0.1 -> f8i1nc-t0.1.json, score-i1nc.json
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
one() {
    O=$1
    [ -f $O/score-i1nc.json ] && return
    python i1v2.py --smooth-h --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --proto-json $O/f8smlink.json --removal-dir $O/allele-removal --outfname-i1 $O/f8i1nc.json > $O/f8i1nc.log 2>&1 || { echo "$O failed"; return; }
    python3 -c "
import json; d=json.load(open('$O/f8i1nc.json'))
d['i1_remove']=[X for X,r in d['i1_results'].items() if any(t['rho_up']<0.1 for t in r['tests'])]
json.dump(d, open('$O/f8i1nc-t0.1.json','w'))"
    R=$(python3 -c "import json;print(json.load(open('$O/score-i1t.json'))['run'])")
    python score_e2e.py $R $O $O/f8smlink.json $O/f8i1-t0.1.json $O/f8i1nc-t0.1.json > $O/score-i1nc.json
}
export -f one
(ls -d rep/e2e/{main,ratio}/*/mm-*/seed-*; ls -d /fh/fast/matsen_e/dralph/partis-germline-inference/rep-base10*/{main,ratio}/sample/*/mm-*/seed-*) | xargs -P 12 -I{} bash -c 'one {}'
echo I1NCDONE
