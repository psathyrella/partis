#!/bin/bash
# the 192 #500 runs in the -vsearch-rec dirs (afrec has the collapse groups): baseline pooled h(x), w <= 50, stage 1 LR 3, without (phl3) and with
# --keep-clone-reads (kcphl3)
cd /tmp/dralph/alrm/af
grep /ratio/ kcpw-dirs.txt > kc-ratio-dirs.txt
{ for O in $(cat kc-ratio-dirs.txt); do
    echo "$O phl3 --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3"
    echo "$O kcphl3 --keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3"
  done; } | xargs -P 14 -L 1 bash post_opt.sh
echo ALLDONE
