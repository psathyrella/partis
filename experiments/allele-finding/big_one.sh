#!/bin/bash
# 100k-read single-gene runs: replay with the recorder, frozen6 prototype (collapsed, <= 23 mutations), score against main: big_one.sh <run dir>
R=$1; rel=${R#/fh/fast/matsen_e/dralph/partis-germline-inference/runs/}; O=/tmp/dralph/alrm/af/rep/$rel
mkdir -p $O
[ -f $O/score.json ] && exit 0
mkdir $O.lock 2>/dev/null || exit 0
trap 'rmdir $O.lock' EXIT
bash /tmp/dralph/alrm/af/replay.sh $R $O > /dev/null || { echo "$rel replay failed"; exit 1; }
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
GD=$R/germlines/inference; [ -d $GD/igh ] || GD=/tmp/dralph/wt-af/data/germlines/human
python /tmp/dralph/alrm/af/glseqs.py $GD $O/glseqs.json
python /tmp/dralph/alrm/af/levelfree-frozen6.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --outfname $O/f6c.json > $O/f6c.log 2>&1
python /tmp/dralph/alrm/af/levelfree-frozen6.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --outfname $O/f6call.json > $O/f6call.log 2>&1
python /tmp/dralph/alrm/af/score.py $R $O $O/f6c.json $O/f6call.json > $O/score.json || rm -f $O/score.json
echo "$rel done"
