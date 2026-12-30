#!/bin/bash
# the link with closest-allele reads (--link-closest), on the new baseline's (phl3) prototype output:
#  whole repertoires, 192 #500 runs: link + I1 -> tag lc (baseline: phl3)
#  af1, 264 runs x full / 2,000 / 500: link + I1 for the baseline (score-li-phl3*) and with --link-closest (score-li-lc*, prototype input phl3)
cd /tmp/dralph/alrm/af
P="--stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3"
for O in $(cat ratio-dirs.txt); do echo "$O phl3 lc $P --link-closest"; done | xargs -P 8 -L 1 bash li_var.sh
echo WR-DONE
bash af1_li.sh phl3 $P > af1_li_phl3.log 2>&1
IN_TAG=phl3 bash af1_li.sh lc $P --link-closest > af1_li_lc.log 2>&1
echo ALLDONE
