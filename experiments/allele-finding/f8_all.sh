#!/bin/bash
# frozen8 variants on every af1 and e2e replay, then score: f8_all.sh
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
one() {
    O=$(dirname $1)
    declare -A V=( [v0]="" [sm]="--smooth-h" [fb3]="--free-bins 3" [smfb3]="--smooth-h --free-bins 3" [smfb3rf]="--smooth-h --free-bins 3 --stage3-refit" [smrf]="--smooth-h --stage3-refit" )
    js=""
    for v in v0 sm fb3 smfb3 smfb3rf smrf; do
        [ -f $O/f8-$v.json ] || python levelfree-frozen8.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend ${V[$v]} --outfname $O/f8-$v.json > /dev/null 2>&1
        js="$js $O/f8-$v.json"
    done
    R=$(python3 -c "import json;print(json.load(open('$1'))['run'])")
    if [[ $O == rep/e2e/* ]]; then python score_e2e.py $R $O $js > $O/score-f8.json; else python score.py $R $O $js > $O/score-f8.json; fi
}
export -f one
(find rep/e2e -name score.json; find rep/af1 -name score.json) | xargs -P 14 -I{} bash -c 'one {}'
echo F8DONE
