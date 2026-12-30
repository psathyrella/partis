#!/bin/bash
# full grid with stage 1 threshold --min-lr-candidate 5: own h(x) (hl5) and pooled (phl5), both w <= 50
cd /tmp/dralph/alrm/af
{ for O in $(cat ratio-dirs.txt); do echo "$O hl5 --max-w 50 --min-lr-candidate 5"; echo "$O phl5 --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 5"; done; } | xargs -P 14 -L 1 bash post_opt.sh
echo WR-ALLDONE
bash af1_var.sh hl5 --max-w 50 --min-lr-candidate 5 > af1_hl5.log 2>&1
bash af1_var.sh phl5 --max-w 50 --pooled-h --stage3-null-w0 --min-lr-candidate 5 > af1_phl5.log 2>&1
echo ALLDONE
