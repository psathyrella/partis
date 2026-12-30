#!/bin/bash
# everything adopted so far together (tag kcxcpd): kcxc (keep every read, --cross-closest, --link-closest) + --proto-pooled-h (link and neighbour test
# use the prototype's pooled h(x)) + --drop-top-bins; whole repertoires (-vsearch-rec) and af1-rec at all 3 sizes
cd /tmp/dralph/alrm/af
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins"
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxcpd $P --link-closest --proto-pooled-h"; done | xargs -P 12 -L 1 bash post_opt.sh
echo WR-DONE
export AF1_ROOT=rep/af1-rec
bash af1_var.sh kcxcpd $P > af1rec_kcxcpd.log 2>&1
bash af1_li.sh kcxcpd $P --link-closest --proto-pooled-h > af1rec_li_kcxcpd.log 2>&1
echo ALLDONE
