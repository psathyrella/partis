#!/bin/bash
# run link.py on every e2e replay that has a frozen7 output, then score
source ~/work/partis/.venv/bin/activate
cd /tmp/dralph/alrm/af
one() {
    O=$(dirname $1)
    OMP_NUM_THREADS=1 python link.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --proto-json $O/f7c.json --default-dir /tmp/dralph/wt-af/data/germlines/human --removal-dir $O/allele-removal --outfname-link $O/f7link.json > $O/f7link.log 2>&1
    R=$(python3 -c "import json;print(json.load(open('$O/score.json'))['run'])")
    python score_e2e.py $R $O $O/f7c.json $O/f7link.json > $O/score-link.json
}
export -f one
find rep/e2e -name f7c.json | xargs -P 12 -I{} bash -c 'one {}'
echo LINKDONE
