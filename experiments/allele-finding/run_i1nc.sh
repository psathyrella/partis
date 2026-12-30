#!/bin/bash
# I1 with no 23-mutation cap (--max-n-mutes 1000 for I1 only), on the combined baseline (kcxc: keep every read, --cross-closest, link fix):
# whole repertoires (-vsearch-rec, tag kcxcnc, I1 only on kcxc's link output) and af1-rec (link rerun with kcxc's options, so the same; I1 uncapped).
# Starts once run_kcfull.sh is done.
cd /tmp/dralph/alrm/af
until grep -q "^ALLDONE" kcfull.log; do sleep 60; done
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest"
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcxc kcxcnc $P --max-n-mutes 1000"; done | xargs -P 10 -L 1 bash i1_var.sh
echo WR-DONE
AF1_ROOT=rep/af1-rec IN_TAG=kcxc I1_OPTS="--max-n-mutes 1000" bash af1_li.sh kcxcnc $P --link-closest > af1rec_li_kcxcnc.log 2>&1
echo ALLDONE
