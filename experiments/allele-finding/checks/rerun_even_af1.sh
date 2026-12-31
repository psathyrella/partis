#!/bin/bash
# af1 at 2,000 and 500 reads with the uneven-read filter, again, now that the subsample is drawn from the unfiltered reads (levelfree-frozen8.py sample_uids)
cd /tmp/dralph/alrm/af
source ~/work/partis/.venv/bin/activate
python3 - <<'PY'
import glob, os
n = 0
for f in glob.glob('rep/af1-rec/**/*kcpdhk*ev-n*', recursive=True):
    if 'kcpdhkev-n' in f or 'kcpdhkgilev-n' in f:
        os.remove(f); n += 1
print('removed %d small-size outputs' % n)
PY
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins --keep-snp-changes"
export AF1_ROOT=rep/af1-rec
AFREC=afrec-even.json bash af1_var.sh kcpdhkev $P > af1rec_kcpdhkev2.log 2>&1
AFREC=afrec-even.json IN_TAG=kcpdhkev I1_MAX_LR=30 I1_OPTS="--groups-all --max-n-mutes 1000" bash af1_li.sh kcpdhkgilev $P --link-closest --proto-pooled-h > af1rec_li_kcpdhkgilev2.log 2>&1
echo RERUN-AF1-DONE
