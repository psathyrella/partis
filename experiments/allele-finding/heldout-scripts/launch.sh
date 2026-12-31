#!/bin/bash
# held-out simulations (plan step 8), dispatched from thneed: launch.sh. PYTHONHASHSEED=0 makes --gls-gen's germline sets reproducible
# (glutils.choose_some_alleles draws from a set, whose order otherwise changes between processes). Progress in runs/<kind>/progress-<host>.txt.
H=/fh/fast/matsen_e/dralph/partis-germline-inference-heldout/runs
ssh orca04 "PYTHONHASHSEED=0 NO_TREES=1 nohup bash ~/work/partis-af/nfs-sim/run_grid_nfs.sh $H/af1/part-00 12 > $H/af1/progress-orca04.txt 2>&1 < /dev/null &"
ssh orca05 "PYTHONHASHSEED=0 NO_TREES=1 nohup bash ~/work/partis-af/nfs-sim/run_grid_nfs.sh $H/af1/part-01 12 > $H/af1/progress-orca05.txt 2>&1 < /dev/null &"
ssh orca06 "PYTHONHASHSEED=0 nohup bash -c 'cat $H/e2e/grid.txt | xargs -P 3 -I{} bash -c \"NO_TREES=1 eval bash {}\"; echo GRIDDONE \$(hostname) \$(date +%H:%M)' > $H/e2e/progress-orca06.txt 2>&1 < /dev/null &"
ssh conatus "PYTHONHASHSEED=0 NO_TREES=1 nohup bash ~/work/partis-gl/nfs-sim/run_grid_nfs.sh $H/base10/grid10.txt 3 > $H/base10/progress-conatus.txt 2>&1 < /dev/null &"
# clonal: trees on thneed (R), then the simulations on ermine once every tree is made
ssh ermine "PYTHONHASHSEED=0 nohup bash -c 'while ! grep -q TREESDONE $H/clonal/trees.log 2>/dev/null; do sleep 60; done; bash ~/work/partis-gl/nfs-sim/run_grid_nfs.sh $H/clonal/grid-geometric-5.txt 3' > $H/clonal/progress-ermine.txt 2>&1 < /dev/null &"
PYTHONHASHSEED=0 nohup bash /tmp/dralph/alrm/nfs-sim/gen_trees_grid.sh $H/clonal/grid-geometric-5.txt > $H/clonal/trees.log 2>&1 < /dev/null &
echo launched
