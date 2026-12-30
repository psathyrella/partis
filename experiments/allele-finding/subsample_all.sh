#!/bin/bash
# frozen prototype on random subsamples of each replayed af1 run's reads, scored: subsample_all.sh <n reads>
N=$1
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one() { O=$1; N=$2; R=/fh/fast/matsen_e/dralph/partis-germline-inference/runs/${O#/tmp/dralph/alrm/af/rep/}
  python /tmp/dralph/alrm/af/levelfree-frozen2.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --subsample $N --outfname $O/lfc-n$N.json > /dev/null 2>&1 || return
  python /tmp/dralph/alrm/af/score.py $R $O $O/lfc-n$N.json > $O/score-n$N.json; }
export -f one
find /tmp/dralph/alrm/af/rep/af1 -name afrec.json | sed 's|/afrec.json||' | xargs -P 4 -I{} bash -c "one {} $N"
echo SUBDONE $N
