#!/bin/bash
source ~/work/partis/.venv/bin/activate
cd /tmp/dralph/alrm/af/truth
one() { O=$1; R=$(python3 -c "import json;print(json.load(open('$O/score-post2.json'))['run'])"); f=out/$(echo ${O#/} | tr '/' '_').json
  { [ -f $f ] || python truth_one.py $O $R $f > /dev/null 2>&1; } && echo $O done || echo $O failed; }
export -f one
xargs -P 4 -I{} bash -c 'one {}' < /tmp/dralph/alrm/af/ratio-dirs.txt
echo ALLDONE
