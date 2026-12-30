#!/bin/bash
# replay + prototype + score every finished end-to-end run, 2 at a time, until all 48 are scored
E=/fh/fast/matsen_e/dralph/partis-germline-inference/runs/e2e
while true; do
  for d in $E/*/*/mm-*/seed-*; do [ -f $d/partis/performance-final.yaml ] && [ ! -f /tmp/dralph/alrm/af/rep/${d#/fh/fast/matsen_e/dralph/partis-germline-inference/runs/}/score.json ] && echo $d; done > /tmp/dralph/alrm/af/e2e-todo.txt
  [ $(find /tmp/dralph/alrm/af/rep/e2e -name score.json | wc -l) -ge 48 ] && { echo E2EALLSCORED; break; }
  if [ -s /tmp/dralph/alrm/af/e2e-todo.txt ]; then cat /tmp/dralph/alrm/af/e2e-todo.txt | xargs -P 2 -I{} bash /tmp/dralph/alrm/af/e2e_one.sh {}; else sleep 120; fi
done
