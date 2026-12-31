#!/bin/bash
# record one held-out af1 simulation as rep/af1-rec was (replay.sh of the harness's own cache-parameters command, main's removal, thneed /tmp/dralph/wt-af,
# vsearch collapse, the recorder with groups_all), into heldout/rep/af1-rec/<rel>: afrec.json (afrec-g.json links to it), glseqs.json, score.json
R=$1; H=/fh/fast/matsen_e/dralph/partis-germline-inference-heldout; rel=${R#$H/runs/}; O=$H/rep/af1-rec/${rel#af1/}
[ -f $O/score.json ] && { echo "$O done"; exit 0; }
mkdir -p $O
PARTIS_AF_COLLAPSE=vsearch WT=/tmp/dralph/wt-af bash /tmp/dralph/alrm/af/replay.sh $R $O > /dev/null || { echo "$O replay failed"; exit 1; }
ln -sf afrec.json $O/afrec-g.json
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
GD=$R/germlines/inference; [ -d $GD/igh ] || GD=/tmp/dralph/wt-af/data/germlines/human; python /tmp/dralph/alrm/af/glseqs.py $GD $O/glseqs.json || exit 1
python /tmp/dralph/alrm/af/score.py $R $O > $O/score.json || { echo "$O score failed"; rm -f $O/score.json; exit 1; }
echo "$O done $(date +%H:%M)"
