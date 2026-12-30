#!/bin/bash
# --link-closest, second version (a read leaves the template if any allele of the set after the prototype is strictly closer, on any template),
# on the new baseline's (phl3) prototype output: whole repertoires (192 #500 runs, tag lc2), af1 at all 3 sizes (score-li-lc2*)
cd /tmp/dralph/alrm/af
P="--stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3"
for O in $(cat ratio-dirs.txt); do echo "$O phl3 lc2 $P --link-closest"; done | xargs -P 8 -L 1 bash li_var.sh
echo WR-DONE
IN_TAG=phl3 bash af1_li.sh lc2 $P --link-closest > af1_li_lc2.log 2>&1
echo ALLDONE
