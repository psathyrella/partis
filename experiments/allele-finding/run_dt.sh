#!/bin/bash
# --drop-top-bins (leave out the bins where no carrier of the tested bases can be) on top of kcxc, prototype + link + neighbour test,
# whole repertoires (-vsearch-rec) and af1-rec at all 3 sizes (tag kcxcdt). Starts once run_wc.sh is done.
cd /tmp/dralph/alrm/af
until grep -q "^ALLDONE" wc.log; do sleep 60; done
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins"
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxcdt $P --link-closest"; done | xargs -P 12 -L 1 bash post_opt.sh
echo WR-DONE
export AF1_ROOT=rep/af1-rec
bash af1_var.sh kcxcdt $P > af1rec_kcxcdt.log 2>&1
bash af1_li.sh kcxcdt $P --link-closest > af1rec_li_kcxcdt.log 2>&1
echo ALLDONE
