#!/bin/bash
# rerun prototype variants on an existing replay dir and rescore: rescore.sh <run dir> <replay dir>
R=$1; O=$2
[ -f $O/afrec.json ] || { echo "$O no afrec"; exit 1; }
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
LF=${LF:-/tmp/dralph/alrm/af/levelfree-frozen1.py}
declare -A V=( [lf]="" [lfc]="--only-chosen" [lf23]="--max-n-mutes 23" [lfsat]="--saturating-null" [lfsat23]="--saturating-null --max-n-mutes 23" [lfsatc]="--saturating-null --only-chosen" )
files=""
for v in ${VARIANTS:-lf lfc lf23 lfsat lfsat23 lfsatc}; do
  python $LF --afrec $O/afrec.json --gl-seqs $O/glseqs.json --outfname $O/$v.json ${V[$v]} --debug 1 > $O/$v.log 2>&1 || { echo "$O $v failed"; continue; }
  files="$files $O/$v.json"
done
python /tmp/dralph/alrm/af/score.py $R $O $files > $O/score.json.tmp && mv $O/score.json.tmp $O/score.json && echo "$O rescored"
