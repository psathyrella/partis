#!/bin/bash
# the current configuration with the neighbour test's LR condition in the pipeline (I1_MAX_LR=30), to confirm the rescored kcpdhkgilr (946 / 895)
cd /tmp/dralph/alrm/af
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins --keep-snp-changes"
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcpdhkgil $P --link-closest --proto-pooled-h"; done | NT_ALL=1 I1_MAX_LR=30 xargs -P 14 -L 1 bash post_opt.sh
echo WR-DONE
export AF1_ROOT=rep/af1-rec
AFREC=afrec-g.json IN_TAG=kcpdhk I1_MAX_LR=30 I1_OPTS="--groups-all --max-n-mutes 1000" bash af1_li.sh kcpdhkgil $P --link-closest --proto-pooled-h > af1rec_li_kcpdhkgil.log 2>&1
echo ALLDONE
