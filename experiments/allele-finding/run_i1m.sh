#!/bin/bash
# I1 with no minimum reads for the kept allele (i1m1) and a minimum of 3 (i1m3), on the new baseline's (phl3) prototype + link, all 192 #500 runs
cd /tmp/dralph/alrm/af
{ for O in $(cat ratio-dirs.txt); do
    echo "$O phl3 i1m1 --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --i1-min-reads 1"
    echo "$O phl3 i1m3 --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --i1-min-reads 3"
  done; } | xargs -P 8 -L 1 bash i1_var.sh
echo ALLDONE
