#!/bin/bash
# wdist_one.py on every af1 run and every #500 whole-repertoire run at 20,000 reads: wdist_all.sh
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
B=/fh/fast/matsen_e/dralph/partis-germline-inference
cd /tmp/dralph/alrm/af/wdist-h
one() { O=$1; sj=$O/score-post2.json; [ -f $sj ] || sj=$O/score.json
  R=$(python3 -c "import json;print(json.load(open('$sj'))['run'])")
  f=out/$(echo ${O#/} | tr '/' '_').json
  [ -f $f ] || python wdist_one.py $O $R $f > /dev/null 2>&1 && echo $O done || echo $O failed; }
export -f one
mkdir -p out
(find /tmp/dralph/alrm/af/rep/af1 -name score.json | xargs -n1 dirname; ls -d $B/rep-base10-vsearch/ratio/sample/*/mm-*/seed-* $B/rep-e2e-vsearch/ratio/*/mm-*/seed-* $B/rep-clonal-vsearch/ratio/geometric-5/base10/sample/*/mm-*/seed-* $B/rep-clonal-vsearch/ratio/geometric-5/e2e/*/mm-*/seed-*) | xargs -P 10 -I{} bash -c 'one {}'
echo ALLDONE
