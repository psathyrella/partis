#!/bin/bash
# full grid, pooled h(x), w <= 50, stage 1 threshold --min-lr-candidate 3 (phl3) and 2 (phl2)
cd /tmp/dralph/alrm/af
{ for O in $(cat ratio-dirs.txt); do echo "$O phl3 --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3"; echo "$O phl2 --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 2"; done; } | xargs -P 12 -L 1 bash post_opt.sh
echo WR-ALLDONE
until grep -q "^ALLDONE" hl5.log; do sleep 30; done
bash af1_var.sh phl3 --max-w 50 --pooled-h --stage3-null-w0 --min-lr-candidate 3 > af1_phl3.log 2>&1
bash af1_var.sh phl2 --max-w 50 --pooled-h --stage3-null-w0 --min-lr-candidate 2 > af1_phl2.log 2>&1
echo ALLDONE
