#!/bin/bash
# the current settings (kcpdhkgil) with the reads whose V mutations are the most unevenly spread left out first (checks/even_filter.py, 0.999 of the
# shuffled copies; afrec-even.json): the 192 whole-repertoire runs, af1 (264 runs, full size, 2,000 and 500 reads) and the real samples
cd /tmp/dralph/alrm/af
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
B=/fh/fast/matsen_e/dralph/partis-germline-inference
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins --keep-snp-changes"
REAL="$(ls -d $B/real2/briney-326780-* $B/real2/gidoni/S* $B/real2/tang/*-naive $B/real2/tang/*-pass)"
{ cat kc-ratio-dirs.txt; find rep/af1-rec -name score.json | sed 's|/score.json||'; echo "$REAL"; } | xargs -P 10 -I{} bash -c '[ -f {}/afrec-even.json ] || python checks/even_filter.py {}/afrec-g.json {}/afrec-even.json' > checks/even_filter.log 2>&1
echo FILTER-DONE
for O in $(cat kc-ratio-dirs.txt); do echo "$O kcpdhkgilev $P --link-closest --proto-pooled-h"; done | AFREC_NAME=afrec-even.json AFRECG_NAME=afrec-even.json NT_ALL=1 I1_MAX_LR=30 xargs -P 14 -L 1 bash post_opt.sh
echo WR-DONE
export AF1_ROOT=rep/af1-rec
AFREC=afrec-even.json bash af1_var.sh kcpdhkev $P > af1rec_kcpdhkev.log 2>&1
AFREC=afrec-even.json IN_TAG=kcpdhkev I1_MAX_LR=30 I1_OPTS="--groups-all --max-n-mutes 1000" bash af1_li.sh kcpdhkgilev $P --link-closest --proto-pooled-h > af1rec_li_kcpdhkgilev.log 2>&1
echo AF1-DONE
echo "$REAL" | TAG=curev AFREC_NAME=afrec-even.json xargs -P 10 -I{} bash real2/find.sh {} > real2/find_ev.log 2>&1
echo ALL-EVEN-DONE
