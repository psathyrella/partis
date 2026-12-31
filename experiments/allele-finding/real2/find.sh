#!/bin/bash
# the prototype with its current settings (tag kcpdhkgil) on one recorded real sample: new-allele search, link, neighbour test (uncapped, LR condition 30)
# find.sh <dir>  (writes f8-sm-cur.json, f8smlink-cur.json, f8i1-cur.json, f8i1-cur-t0.1.json)
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
O=$1; D=/tmp/dralph/wt-af/data/germlines/human; T=${TAG:-cur}; A=${AFREC_NAME:-afrec-g.json}  # $TAG, $AFREC_NAME: e.g. curev and afrec-even.json (checks/even_filter.py)
[ -f $O/f8i1-$T-t0.1.json ] && { echo "$O done"; exit 0; }
[ -f $O/glseqs.json ] || python glseqs.py $D $O/glseqs.json
P="--smooth-h --consensus-extend --gl-seqs $O/glseqs.json --only-chosen --keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins --keep-snp-changes"
python levelfree-frozen8.py $P --afrec $O/$A --max-n-mutes 23 --outfname $O/f8-sm-$T.json > $O/f8-sm-$T.log 2>&1 || { echo "$O search failed"; exit 1; }
P=$(echo "$P" | sed 's/--consensus-extend//')
python link.py $P --afrec $O/$A --max-n-mutes 23 --link-closest --proto-pooled-h --proto-json $O/f8-sm-$T.json --default-dir $D --removal-dir $O/allele-removal --outfname-link $O/f8smlink-$T.json > $O/f8smlink-$T.log 2>&1 || { echo "$O link failed"; exit 1; }
python i1v2.py $P --afrec $O/$A --groups-all --max-n-mutes 1000 --proto-pooled-h --proto-json $O/f8smlink-$T.json --removal-dir $O/allele-removal --outfname-i1 $O/f8i1-$T.json > $O/f8i1-$T.log 2>&1 || { echo "$O neighbour test failed"; exit 1; }
python3 -c "
import json; d=json.load(open('$O/f8i1-$T.json'))
d['i1_remove']=[X for X,r in d['i1_results'].items() if any(t['rho_up']<0.1 and t['lr']<30 for t in r['tests'])]
json.dump(d, open('$O/f8i1-$T-t0.1.json','w'))"
echo "$O done"
