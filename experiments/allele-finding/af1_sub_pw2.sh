#!/bin/bash
# af1 at 2,000 and 500 reads (random subsamples), prototype with and without pooled h(x) + stage 3 fix, scored: af1_sub_pw2.sh
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
one() { O=$1; N=$2; R=$(python3 -c "import json;print(json.load(open('$O/score.json'))['run'])")
  for v in sm sm-pw2; do
    opt="--smooth-h"; [ $v = sm-pw2 ] && opt="--smooth-h --stage3-null-w0 --pooled-h"
    [ -f $O/f8-$v-n$N.json ] || python levelfree-frozen8.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend $opt --subsample $N --outfname $O/f8-$v-n$N.json > /dev/null 2>&1 || { echo $O $N failed; return; }
  done
  python score.py $R $O $O/f8-sm-n$N.json $O/f8-sm-pw2-n$N.json > $O/score-pw2-n$N.json && echo $O $N done; }
export -f one
for N in 2000 500; do find rep/af1 -name score.json | sed 's|/score.json||' | xargs -P 8 -I{} bash -c "one {} $N"; done
echo ALLDONE
