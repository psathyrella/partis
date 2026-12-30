#!/bin/bash
# keep every read + the link fix (kclc2), and + --cross-closest too (kcxc), on the -vsearch-rec whole-repertoire dirs (192 #500 runs) and af1-rec
# (prototype, link + I1, all 3 sizes). Starts once run_xc.sh is done.
cd /tmp/dralph/alrm/af
until grep -q "^ALLDONE" xc.log; do sleep 60; done
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3"
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcphl3 kclc2 $P --link-closest"; done | xargs -P 8 -L 1 bash li_var.sh
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxc $P --cross-closest --link-closest"; done | xargs -P 12 -L 1 bash post_opt.sh
echo WR-DONE
AF1_ROOT=rep/af1-rec IN_TAG=kcphl3 bash af1_li.sh kclc2 $P --link-closest > af1rec_li_kclc2.log 2>&1
AF1_ROOT=rep/af1-rec bash af1_var.sh kcxc $P --cross-closest > af1rec_kcxc.log 2>&1
AF1_ROOT=rep/af1-rec bash af1_li.sh kcxc $P --cross-closest --link-closest > af1rec_li_kcxc.log 2>&1
echo ALLDONE
