#!/bin/bash
# process af1 runs as they finish, 6 at a time, until all grid lines are scored
F=/fh/fast/matsen_e/dralph/partis-germline-inference/runs/af1
while true; do
  ls -d $(cut -d' ' -f1 $F/grid.txt) 2>/dev/null | while read d; do [ -f $d/partis/performance-final.yaml ] && [ ! -f /tmp/dralph/alrm/af/rep/${d#/fh/fast/matsen_e/dralph/partis-germline-inference/runs/}/score.json ] && echo $d; done > /tmp/dralph/alrm/af/todo.txt
  ndone=$(find /tmp/dralph/alrm/af/rep/af1 -name score.json | wc -l)
  [ $ndone -ge $(wc -l < $F/grid.txt) ] && { echo ALLSCORED; break; }
  if [ -s /tmp/dralph/alrm/af/todo.txt ]; then cat /tmp/dralph/alrm/af/todo.txt | xargs -P 6 -I{} bash /tmp/dralph/alrm/af/one.sh {}; else sleep 120; fi
done
