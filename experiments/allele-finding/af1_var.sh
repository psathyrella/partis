#!/bin/bash
# af1 at full size, 2,000 and 500 reads, prototype with --smooth-h --consensus-extend plus the given options, scored: af1_var.sh <tag> [options]
# ($SMOOTH='' / $CE='' turn --smooth-h / --consensus-extend off)
# writes f8-sm-<tag>[-n<N>].json and score-<tag>[-n<N>].json in each af1 replay dir
TAG=$1; shift; export TAG OPTS="$*"
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
one() { O=$1; N=$2; R=$(python3 -c "import json;print(json.load(open('$O/score.json'))['run'])")
  sub=""; sfx=""; [ $N != full ] && { sub="--subsample $N"; sfx="-n$N"; }
  f=$O/f8-sm-$TAG$sfx.json
  [ -f $f ] || python levelfree-frozen8.py --afrec $O/${AFREC:-afrec.json} --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 ${CE---consensus-extend} ${SMOOTH---smooth-h} $OPTS $sub --outfname $f > /dev/null 2>&1 || { echo $O $N failed; return; }
  python score.py $R $O $f > $O/score-$TAG$sfx.json && echo $O $N done; }
export -f one
for N in full 2000 500; do find ${AF1_ROOT:-rep/af1} -name score.json | sed 's|/score.json||' | xargs -P 8 -I{} bash -c "one {} $N"; done
echo ALLDONE
