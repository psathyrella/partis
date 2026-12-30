#!/bin/bash
# I1 (i1v2.py) on top of smoothed prototype + link, on every e2e replay and realistic replay; then score
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
one() {
    O=$1
    python i1v2.py --smooth-h --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --proto-json $O/f8smlink.json --removal-dir $O/allele-removal --outfname-i1 $O/f8i1.json > $O/f8i1.log 2>&1
    R=$(python3 -c "import json;print(json.load(open('$O/score-link.json' if '$O'.startswith('/fh') else '$O/score.json'))['run'])")
    python score_e2e.py $R $O $O/f8smlink.json $O/f8i1.json > $O/score-i1.json
}
export -f one
(for f in $(find rep/e2e -name f8smlink.json); do dirname $f; done; ls -d /fh/fast/matsen_e/dralph/partis-germline-inference/rep-base10*/{main,ratio}/sample/*/mm-*/seed-*) | xargs -P 14 -I{} bash -c 'one {}'
echo I1DONE
