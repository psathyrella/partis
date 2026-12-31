#!/bin/bash
R=/fh/fast/matsen_e/dralph/partis-germline-inference/real2/tang
for s in AG476-naive AG391-naive B14-naive B19-naive; do echo $R/$s; done | xargs -P 4 -I{} bash /tmp/dralph/alrm/af/real2/find.sh {}
echo TANG4-DONE
