#!/bin/bash
# fixes from checking the method document's findings, on top of kcxcpd:
#  kcpdh:     h(x) pooling and smoothing give no weight to the x where no read could carry a base (raw_h sets h = 0 there; --drop-top-bins); now always on with --drop-top-bins
#  kcpdhk:    + --keep-snp-changes (round 2 keeps an allele that changes one of its new allele's SNPs)
#  kcpdhkgi:  + the neighbour test without the 23-mutation cap (it now measures its own pooled h(x), since the search's stops at x = 23)
#  kcpdhkgia: + --allele-shm
# then the neighbour-test LR condition rescored on all four (score-<tag>lr.json)
cd /tmp/dralph/alrm/af
source ~/work/partis/.venv/bin/activate
python checks/rescore_lr.py kcxcpd kcpdgi kcpdgia  # the LR condition on the runs before these fixes
echo RESCORE-OLD-DONE
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins"
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcpdh $P --link-closest --proto-pooled-h"; done | xargs -P 14 -L 1 bash post_opt.sh
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcpdhk $P --keep-snp-changes --link-closest --proto-pooled-h"; done | xargs -P 14 -L 1 bash post_opt.sh
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcpdhkgi $P --keep-snp-changes --link-closest --proto-pooled-h"; done | NT_ALL=1 xargs -P 14 -L 1 bash post_opt.sh
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcpdhkgia $P --keep-snp-changes --allele-shm --link-closest --proto-pooled-h"; done | NT_ALL=1 xargs -P 14 -L 1 bash post_opt.sh
python checks/rescore_lr.py kcpdh kcpdhk kcpdhkgi kcpdhkgia
echo WR-DONE
export AF1_ROOT=rep/af1-rec
bash af1_var.sh kcpdh $P > af1rec_kcpdh.log 2>&1
bash af1_li.sh kcpdh $P --link-closest --proto-pooled-h > af1rec_li_kcpdh.log 2>&1
bash af1_var.sh kcpdhk $P --keep-snp-changes > af1rec_kcpdhk.log 2>&1
bash af1_li.sh kcpdhk $P --keep-snp-changes --link-closest --proto-pooled-h > af1rec_li_kcpdhk.log 2>&1
AFREC=afrec-g.json IN_TAG=kcpdhk I1_OPTS="--groups-all --max-n-mutes 1000" bash af1_li.sh kcpdhkgi $P --keep-snp-changes --link-closest --proto-pooled-h > af1rec_li_kcpdhkgi.log 2>&1
bash af1_var.sh kcpdhka $P --keep-snp-changes --allele-shm > af1rec_kcpdhka.log 2>&1
AFREC=afrec-g.json IN_TAG=kcpdhka I1_OPTS="--groups-all --max-n-mutes 1000" bash af1_li.sh kcpdhkgia $P --keep-snp-changes --allele-shm --link-closest --proto-pooled-h > af1rec_li_kcpdhkgia.log 2>&1
echo ALLDONE
