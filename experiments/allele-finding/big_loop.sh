#!/bin/bash
B=/fh/fast/matsen_e/dralph/partis-germline-inference/runs/big
while true; do
  ls -d $B/F*/IGHV4-39_01/mm-*/seed-* $B/F1/IGHV4-39_01/nsnp-*/template-present/new-0.02/mm-*/seed-* 2>/dev/null | while read d; do [ -f $d/partis/performance-final.yaml ] && [ ! -f /tmp/dralph/alrm/af/rep/${d#/fh/fast/matsen_e/dralph/partis-germline-inference/runs/}/score.json ] && echo $d; done > /tmp/dralph/alrm/af/big-todo.txt
  [ $(find /tmp/dralph/alrm/af/rep/big -name score.json 2>/dev/null | wc -l) -ge 18 ] && { echo BIGALLSCORED; break; }
  if [ -s /tmp/dralph/alrm/af/big-todo.txt ]; then cat /tmp/dralph/alrm/af/big-todo.txt | xargs -P 2 -I{} bash /tmp/dralph/alrm/af/big_one.sh {}; else sleep 120; fi
done
