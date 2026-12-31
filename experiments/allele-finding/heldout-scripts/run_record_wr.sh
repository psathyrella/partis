#!/bin/bash
# the 192 held-out whole-repertoire recordings: base10 sample and clonal geometric-5 at full size, 5,000 and 2,000 reads; e2e at full size
H=/fh/fast/matsen_e/dralph/partis-germline-inference-heldout/runs
python3 /tmp/dralph/alrm/heldout/wait_all.py  # every held-out simulation finished
{ for N in "" 5000 2000; do
    for R in $(cut -d' ' -f1 $H/base10/grid10.txt) $(cut -d' ' -f1 $H/clonal/grid-geometric-5.txt); do echo $R $N; done  # unquoted: no trailing blank at full size (xargs -L joins a line ending in a blank to the next)
  done
  for R in $(cut -d' ' -f2 $H/e2e/grid.txt); do echo "$R"; done; } | xargs -P 6 -L 1 bash /tmp/dralph/alrm/heldout/record_wr.sh
echo RECORD-WR-DONE
