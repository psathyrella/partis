#!/bin/bash
# Gidoni 2019 naive IgM (VDJbase-processed, UMI-collapsed), the 10 subjects with the most reads: record, then the prototype
cd /tmp/dralph/alrm/af/real2
R=/fh/fast/matsen_e/dralph/partis-germline-inference/real2/gidoni
for s in S4 S64 S67 S57 S84 S56 S5 S76 S50 S2; do echo "/fh/fast/matsen_e/data/gidoni-2019/vdjbase/$s/igh.fa $R/$s"; done | xargs -P 4 -L 1 bash record_fa.sh
for s in S4 S64 S67 S57 S84 S56 S5 S76 S50 S2; do echo $R/$s; done | xargs -P 6 -I{} bash find.sh {}
echo GIDONI-DONE
