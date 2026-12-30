#!/bin/bash
# null_one.py on every #500 whole-repertoire run and every af1 run, after the w-limit reruns finish: null_all.sh
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af/null
until grep -q ALLDONE /tmp/dralph/alrm/af/wl.log && grep -q ALLDONE /tmp/dralph/alrm/af/af1_wl.log; do sleep 30; done
one() { O=$1; sj=$O/score-post2.json; [ -f $sj ] || sj=$O/score.json
  R=$(python3 -c "import json;print(json.load(open('$sj'))['run'])")
  f=out/$(echo ${O#/} | tr '/' '_').json
  { [ -f $f ] || python null_one.py $O $R $f > /dev/null 2>&1; } && echo $O done || echo $O failed; }
export -f one
(cat /tmp/dralph/alrm/af/ratio-dirs.txt; find /tmp/dralph/alrm/af/rep/af1 -name score.json | xargs -n1 dirname) | xargs -P 20 -I{} bash -c 'one {}'
echo ALLDONE
