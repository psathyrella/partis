#!/bin/bash
# pooled h(x) + stage 3 fix on every af1 run (prototype only), scored against the prototype without them, pooled h(x) from reads relative to their closest allele: af1_pw2.sh
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
one() {
    O=$(dirname $1)
    [ -f $O/f8-sm-pw2.json ] || python levelfree-frozen8.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend --smooth-h --stage3-null-w0 --pooled-h --outfname $O/f8-sm-pw2.json > /dev/null 2>&1 || { echo $O failed; return; }
    R=$(python3 -c "import json;print(json.load(open('$1'))['run'])")
    python score.py $R $O $O/f8-sm.json $O/f8-sm-pw2.json > $O/score-pw2.json && echo $O done
}
export -f one
find rep/af1 -name score.json | xargs -P 8 -I{} bash -c 'one {}'
echo ALLDONE
