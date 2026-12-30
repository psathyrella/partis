#!/bin/bash
# replay + prototype + score for one af1 run dir: one.sh <run dir>
R=$1; rel=${R#/fh/fast/matsen_e/dralph/partis-germline-inference/runs/}; O=/tmp/dralph/alrm/af/rep/$rel
mkdir -p $O
[ -f $O/score.json ] && exit 0
bash /tmp/dralph/alrm/af/replay.sh $R $O > /dev/null || { echo "$rel replay failed"; exit 1; }
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
GD=$R/germlines/inference; [ -d $GD/igh ] || GD=/tmp/dralph/wt-af/data/germlines/human; python /tmp/dralph/alrm/af/glseqs.py $GD $O/glseqs.json || exit 1
python /tmp/dralph/alrm/af/score.py $R $O > $O/score.json || { echo "$rel score failed"; rm -f $O/score.json; exit 1; }
echo "$rel done"
