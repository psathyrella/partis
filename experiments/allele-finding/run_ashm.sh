#!/bin/bash
# on top of the current prototype (kcxcpd: keep every read, --cross-closest, --link-closest, --proto-pooled-h, --drop-top-bins):
#  kcpdgi:  the neighbour test without the 23-mutation cap
#  kcpda:   --allele-shm (group test, link, neighbour test allow for SHM changing the allele's own bases), with the cap
#  kcpdgia: both
# whole repertoires (-vsearch-rec) and af1-rec at all 3 sizes
cd /tmp/dralph/alrm/af
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins"
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcpdgi $P --link-closest --proto-pooled-h"; done | NT_ALL=1 xargs -P 12 -L 1 bash post_opt.sh
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcpda $P --allele-shm --link-closest --proto-pooled-h"; done | xargs -P 12 -L 1 bash post_opt.sh
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcpdgia $P --allele-shm --link-closest --proto-pooled-h"; done | NT_ALL=1 xargs -P 12 -L 1 bash post_opt.sh
echo WR-DONE
export AF1_ROOT=rep/af1-rec
AFREC=afrec-g.json IN_TAG=kcxcpd I1_OPTS="--groups-all --max-n-mutes 1000" bash af1_li.sh kcpdgi $P --link-closest --proto-pooled-h > af1rec_li_kcpdgi.log 2>&1
bash af1_var.sh kcpda $P --allele-shm > af1rec_kcpda.log 2>&1
bash af1_li.sh kcpda $P --allele-shm --link-closest --proto-pooled-h > af1rec_li_kcpda.log 2>&1
AFREC=afrec-g.json IN_TAG=kcpda I1_OPTS="--groups-all --max-n-mutes 1000" bash af1_li.sh kcpdgia $P --allele-shm --link-closest --proto-pooled-h > af1rec_li_kcpdgia.log 2>&1
echo ALLDONE
