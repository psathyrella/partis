#!/bin/bash
# thneed, after a replay (NFS queue) finishes: smoothed prototype, link, I1 (b = 0.1), score. post2.sh <replay dir under rep-base10* or rep-clonal*>
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
O=$1; B=/fh/fast/matsen_e/dralph/partis-germline-inference
[ -f $O/score-post2.json ] && exit 0
[ -f $O/afrec.json ] || exit 0
if [[ $O == $B/rep-clonal* ]]; then rel=${O#$B/rep-clonal*/*/}; R=$B/runs/clonal/$rel; elif [[ $O == $B/rep-e2e* ]]; then rel=${O#$B/rep-e2e*/}; R=$B/runs/e2e/$rel; else rel=${O#$B/rep-base10*/*/}; R=$B/runs/base10/$rel; fi
D=/tmp/dralph/wt-af/data/germlines/human
[ -f $O/glseqs.json ] || python glseqs.py $D $O/glseqs.json
[ -f $O/f8-sm.json ] || python levelfree-frozen8.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend --smooth-h --outfname $O/f8-sm.json > /dev/null 2>&1
[ -f $O/f8smlink.json ] || python link.py --smooth-h --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --proto-json $O/f8-sm.json --default-dir $D --removal-dir $O/allele-removal --outfname-link $O/f8smlink.json > $O/f8smlink.log 2>&1
[ -f $O/f8i1.json ] || python i1v2.py --smooth-h --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --proto-json $O/f8smlink.json --removal-dir $O/allele-removal --outfname-i1 $O/f8i1.json > $O/f8i1.log 2>&1
for v in f8i1; do python3 -c "
import json; d=json.load(open('$O/$v.json'))
d['i1_remove']=[X for X,r in d['i1_results'].items() if any(t['rho_up']<0.1 for t in r['tests'])]
json.dump(d, open('$O/$v-t0.1.json','w'))"; done
python score_e2e.py $R $O $O/f8-sm.json $O/f8smlink.json $O/f8i1-t0.1.json > $O/score-post2.json || { rm -f $O/score-post2.json; echo "$O score failed"; exit 1; }
echo "$O post2 done"
