#!/bin/bash
# on top of kcxc (keep every read, --cross-closest, --link-closest), whole repertoires (-vsearch-rec) and af1-rec, full pipeline:
#  kcxcph:  the link and I1 use the prototype's pooled h(x) (--proto-pooled-h) instead of rebuilding it in one pass
#  kcxcns:  without --smooth-h
#  kcxcnce: without --consensus-extend
# Starts once run_rec_g.sh is done.
cd /tmp/dralph/alrm/af
until grep -q "^ALLDONE" rec_g.log; do sleep 60; done
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest"
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxcph $P --link-closest --proto-pooled-h"; done | xargs -P 12 -L 1 bash post_opt.sh
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxcns $P --link-closest"; done | SMOOTH='' xargs -P 12 -L 1 bash post_opt.sh
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxcnce $P --link-closest"; done | CE='' xargs -P 12 -L 1 bash post_opt.sh
echo WR-DONE
export AF1_ROOT=rep/af1-rec
bash af1_var.sh kcxcph $P > af1rec_kcxcph.log 2>&1
bash af1_li.sh kcxcph $P --link-closest --proto-pooled-h > af1rec_li_kcxcph.log 2>&1
SMOOTH='' bash af1_var.sh kcxcns $P > af1rec_kcxcns.log 2>&1
SMOOTH='' bash af1_li.sh kcxcns $P --link-closest > af1rec_li_kcxcns.log 2>&1
CE='' bash af1_var.sh kcxcnce $P > af1rec_kcxcnce.log 2>&1
bash af1_li.sh kcxcnce $P --link-closest > af1rec_li_kcxcnce.log 2>&1
echo ALLDONE
