#!/bin/bash
# thneed: replay one end-to-end run with the recorder, run the frozen prototype (collapsed, <= 23 mutations; with and without the sample floor), score: e2e_one.sh <run dir>
R=$1; rel=${R#/fh/fast/matsen_e/dralph/partis-germline-inference/runs/}; O=/tmp/dralph/alrm/af/rep/$rel
mkdir -p $O
[ -f $O/score.json ] && exit 0
mkdir $O.lock 2>/dev/null || exit 0  # another loop has it
trap 'rmdir $O.lock' EXIT
WT=/tmp/dralph/wt-af; [[ $rel == e2e/ratio/* ]] && WT=/tmp/dralph/wt-ratio-rec  # #500 runs replay with #500
WT=$WT bash /tmp/dralph/alrm/af/replay.sh $R $O > /dev/null || { echo "$rel replay failed"; exit 1; }
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python /tmp/dralph/alrm/af/glseqs.py /tmp/dralph/wt-af/data/germlines/human $O/glseqs.json
python /tmp/dralph/alrm/af/levelfree-frozen2.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --outfname $O/f2c.json > $O/f2c.log 2>&1
python /tmp/dralph/alrm/af/levelfree-frozen6.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --outfname $O/f6c.json > $O/f6c.log 2>&1
python /tmp/dralph/alrm/af/score_e2e.py $R $O $O/f2c.json $O/f6c.json > $O/score.json || { echo "$rel score failed"; rm -f $O/score.json; exit 1; }
echo "$rel done"
