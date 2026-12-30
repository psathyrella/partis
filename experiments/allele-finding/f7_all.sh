#!/bin/bash
# frozen7 with --consensus-extend on af1/base5 (scored with score.py next to lfc and f6c) and on every finished e2e replay (score_e2e.py next to f2c and f6c)
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one() { O=$1
  python /tmp/dralph/alrm/af/levelfree-frozen7.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend --outfname $O/f7c.json > /dev/null 2>&1 || return
  case $O in
    */rep/base5/*) R=/tmp/dralph/alrm/base5/runs/${O#/tmp/dralph/alrm/af/rep/base5/}; python /tmp/dralph/alrm/af/score.py $R $O $O/lfc.json $O/f6c.json $O/f7c.json > $O/score.json.tmp && mv $O/score.json.tmp $O/score.json;;
    */rep/e2e/*) R=/fh/fast/matsen_e/dralph/partis-germline-inference/runs/${O#/tmp/dralph/alrm/af/rep/}; python /tmp/dralph/alrm/af/score_e2e.py $R $O $O/f2c.json $O/f6c.json $O/f7c.json > $O/score.json.tmp && mv $O/score.json.tmp $O/score.json;;
    *) R=/fh/fast/matsen_e/dralph/partis-germline-inference/runs/${O#/tmp/dralph/alrm/af/rep/}; python /tmp/dralph/alrm/af/score.py $R $O $O/lfc.json $O/f6c.json $O/f7c.json > $O/score.json.tmp && mv $O/score.json.tmp $O/score.json;;
  esac; }
export -f one
find /tmp/dralph/alrm/af/rep/${1:-af1} -name f6c.json | sed 's|/f6c.json||' | xargs -P 3 -I{} bash -c "one {}"
echo F7DONE ${1:-af1}
