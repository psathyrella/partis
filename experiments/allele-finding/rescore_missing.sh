#!/bin/bash
# rescore (frozen2, lf23 + lfc) every af1 replay dir whose score.json lacks the lfc variant
for O in $(find /tmp/dralph/alrm/af/rep/af1 -name afrec.json | sed 's|/afrec.json||'); do
  python3 -c "import json,sys; d=json.load(open('$O/score.json')); sys.exit(0 if 'lfc' in d else 1)" 2>/dev/null || echo "/fh/fast/matsen_e/dralph/partis-germline-inference/runs/${O#/tmp/dralph/alrm/af/rep/} $O"
done | LF=/tmp/dralph/alrm/af/levelfree-frozen2.py VARIANTS="lf23 lfc" xargs -P 4 -L 1 bash /tmp/dralph/alrm/af/rescore.sh
echo RESCOREMISSINGDONE
