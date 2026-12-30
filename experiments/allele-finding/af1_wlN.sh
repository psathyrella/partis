#!/bin/bash
# af1 at full size, 2,000 and 500 reads: prototype with w limited to $W, with the template's own h(x) (sm-wl$T) and pooled h(x) + stage 3 fix (sm-pwl$T), scored with the unlimited versions: af1_wl.sh [W, default 50]
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
export W=${1:-50}; export T=$([ $W = 50 ] && echo "" || echo $W)
one() { O=$1; N=$2; R=$(python3 -c "import json;print(json.load(open('$O/score.json'))['run'])")
  sub=""; sfx=""; [ $N != full ] && { sub="--subsample $N"; sfx="-n$N"; }
  for v in sm-wl$T sm-pwl$T; do
    opt="--smooth-h --max-w $W"; [ $v = sm-pwl$T ] && opt="--smooth-h --stage3-null-w0 --pooled-h --max-w $W"
    [ -f $O/f8-$v$sfx.json ] || python levelfree-frozen8.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend $opt $sub --outfname $O/f8-$v$sfx.json > /dev/null 2>&1 || { echo $O $N failed; return; }
  done
  python score.py $R $O $O/f8-sm-wl$T$sfx.json $O/f8-sm-pwl$T$sfx.json > $O/score-wl$T$sfx.json && echo $O $N done; }
export -f one
for N in full 2000 500; do find rep/af1 -name score.json | sed 's|/score.json||' | xargs -P 8 -I{} bash -c "one {} $N"; done
echo ALLDONE
