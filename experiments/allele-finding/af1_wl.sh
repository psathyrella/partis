#!/bin/bash
# af1 at full size, 2,000 and 500 reads: prototype with w limited to 50, with the template's own h(x) (sm-wl) and pooled h(x) + stage 3 fix (sm-pwl), scored with the unlimited versions: af1_wl.sh
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
one() { O=$1; N=$2; R=$(python3 -c "import json;print(json.load(open('$O/score.json'))['run'])")
  sub=""; sfx=""; [ $N != full ] && { sub="--subsample $N"; sfx="-n$N"; }
  for v in sm-wl sm-pwl; do
    opt="--smooth-h --max-w 50"; [ $v = sm-pwl ] && opt="--smooth-h --stage3-null-w0 --pooled-h --max-w 50"
    [ -f $O/f8-$v$sfx.json ] || python levelfree-frozen8.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend $opt $sub --outfname $O/f8-$v$sfx.json > /dev/null 2>&1 || { echo $O $N failed; return; }
  done
  python score.py $R $O $O/f8-sm$sfx.json $O/f8-sm-pw2$sfx.json $O/f8-sm-wl$sfx.json $O/f8-sm-pwl$sfx.json > $O/score-wl$sfx.json && echo $O $N done; }
export -f one
for N in full 2000 500; do find rep/af1 -name score.json | sed 's|/score.json||' | xargs -P 8 -I{} bash -c "one {} $N"; done
echo ALLDONE
