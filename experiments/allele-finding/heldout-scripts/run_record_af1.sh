#!/bin/bash
# the 264 held-out af1 recordings, after the whole-repertoire ones (thneed)
while ! grep -q RECORD-WR-DONE /tmp/dralph/alrm/heldout/record_wr.log; do sleep 60; done
cut -d' ' -f1 /fh/fast/matsen_e/dralph/partis-germline-inference-heldout/runs/af1/grid.txt | xargs -P 12 -I{} bash /tmp/dralph/alrm/heldout/record_af1.sh {}
echo RECORD-AF1-DONE
