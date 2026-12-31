#!/bin/bash
cd /tmp/dralph/alrm/af/real2
for r in 1 2 3 4 5 6; do echo /fh/fast/matsen_e/dralph/partis-germline-inference/real2/briney-326780-$r; done | xargs -P 6 -I{} bash find.sh {}
echo FIND-DONE
