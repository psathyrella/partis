#!/bin/bash
# --weight-carriers (stage 2 grouping and consensus-extend count each carrier by its probability of being the allele's) on top of kcxc,
# with the 23-mutation cap (kcxcwc) and without it, every step on every read (kcxcgawc: groups_all, --max-n-mutes 1000);
# whole repertoires (-vsearch-rec) and af1-rec, prototype + link + neighbour test. Starts once run_m7.sh is done.
cd /tmp/dralph/alrm/af
until grep -q "^ALLDONE" m7.log; do sleep 60; done
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --weight-carriers"
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxcwc $P --link-closest"; done | xargs -P 12 -L 1 bash post_opt.sh
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxcgawc $P --link-closest --afrec $O/afrec-g.json --groups-all --max-n-mutes 1000"; done | xargs -P 12 -L 1 bash post_opt.sh
echo WR-DONE
export AF1_ROOT=rep/af1-rec
bash af1_var.sh kcxcwc $P > af1rec_kcxcwc.log 2>&1
bash af1_li.sh kcxcwc $P --link-closest > af1rec_li_kcxcwc.log 2>&1
AFREC=afrec-g.json bash af1_var.sh kcxcgawc $P --groups-all --max-n-mutes 1000 > af1rec_kcxcgawc.log 2>&1
AFREC=afrec-g.json bash af1_li.sh kcxcgawc $P --link-closest --groups-all --max-n-mutes 1000 > af1rec_li_kcxcgawc.log 2>&1
echo ALLDONE
