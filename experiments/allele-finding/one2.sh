#!/bin/bash
# replay + prototype variants + score: one2.sh <run dir> <out dir>. Variants: lf (all reads), lfc (clone-collapse representatives only)
R=$1; O=$2
mkdir -p $O
[ -f $O/score.json ] && exit 0
bash /tmp/dralph/alrm/af/replay.sh $R $O > /dev/null || { echo "$O replay failed"; exit 1; }
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python /tmp/dralph/alrm/af/glseqs.py $R/germlines/inference $O/glseqs.json || exit 1
python /tmp/dralph/alrm/af/levelfree.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --outfname $O/lf.json --debug 1 > $O/lf.log 2>&1 || { echo "$O lf failed"; exit 1; }
python /tmp/dralph/alrm/af/levelfree.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --outfname $O/lfc.json --only-chosen --debug 1 > $O/lfc.log 2>&1 || { echo "$O lfc failed"; exit 1; }
python /tmp/dralph/alrm/af/score.py $R $O $O/lf.json $O/lfc.json > $O/score.json || { echo "$O score failed"; rm -f $O/score.json; exit 1; }
echo "$O done"
