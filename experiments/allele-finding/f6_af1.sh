#!/bin/bash
# frozen6 prototype on every af1 and base5 replay, scored together with the frozen2 lfc: f6_af1.sh
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one() { O=$1; case $O in */rep/base5/*) R=/tmp/dralph/alrm/base5/runs/${O#/tmp/dralph/alrm/af/rep/base5/};; *) R=/fh/fast/matsen_e/dralph/partis-germline-inference/runs/${O#/tmp/dralph/alrm/af/rep/};; esac
  python /tmp/dralph/alrm/af/levelfree-frozen6.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --outfname $O/f6c.json > /dev/null 2>&1 || return
  python /tmp/dralph/alrm/af/score.py $R $O $O/lfc.json $O/f6c.json > $O/score.json.tmp && mv $O/score.json.tmp $O/score.json; }
export -f one
find /tmp/dralph/alrm/af/rep/af1 /tmp/dralph/alrm/af/rep/base5 -name afrec.json | sed 's|/afrec.json||' | xargs -P 3 -I{} bash -c "one {}"
echo F6DONE
