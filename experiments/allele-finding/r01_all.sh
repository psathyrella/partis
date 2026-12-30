#!/bin/bash
# frozen7 with --consensus-extend --min-rho 0.01 on af1 and base5, scored next to f7c
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
one() { O=$1
  python /tmp/dralph/alrm/af/levelfree-frozen7.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend --min-rho 0.01 --outfname $O/f7r01.json > /dev/null 2>&1 || return
  case $O in */rep/base5/*) R=/tmp/dralph/alrm/base5/runs/${O#/tmp/dralph/alrm/af/rep/base5/};; *) R=/fh/fast/matsen_e/dralph/partis-germline-inference/runs/${O#/tmp/dralph/alrm/af/rep/};; esac
  python /tmp/dralph/alrm/af/score.py $R $O $O/lfc.json $O/f6c.json $O/f7c.json $O/f7r01.json > $O/score.json.tmp && mv $O/score.json.tmp $O/score.json; }
export -f one
find /tmp/dralph/alrm/af/rep/af1 /tmp/dralph/alrm/af/rep/base5 -name f7c.json | sed 's|/f7c.json||' | xargs -P 3 -I{} bash -c "one {}"
echo R01DONE
