#!/bin/bash
# prototype with --cross-closest (reads moved to a strictly closer template after the first pass), then the link with --link-closest and I1:
# whole repertoires (192 #500 runs, tag xc), af1 at all 3 sizes (prototype score-xc*, link + I1 score-li-xc*). Starts once run_lc2.sh is done.
cd /tmp/dralph/alrm/af
until grep -q "^ALLDONE" lc2.log; do sleep 60; done
P="--stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3"
for O in $(cat ratio-dirs.txt); do echo "$O xc $P --cross-closest --link-closest"; done | xargs -P 12 -L 1 bash post_opt.sh
echo WR-DONE
bash af1_var.sh xc $P --cross-closest > af1_xc.log 2>&1
bash af1_li.sh xc $P --cross-closest --link-closest > af1_li_xc.log 2>&1
echo ALLDONE
