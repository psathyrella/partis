#!/bin/bash
# post_mc.sh <replay dir> <N>: as post2.sh, but the prototype needs >= N reads with all of a new allele's SNPs (--min-carriers N).
# Writes f8-sm-mcN.json, f8smlink-mcN.json, f8i1-mcN.json, f8i1-mcN-t0.1.json, score-mcN.json in the replay dir.
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
O=$1; N=$2; B=/fh/fast/matsen_e/dralph/partis-germline-inference; D=/tmp/dralph/wt-af/data/germlines/human
[ -f $O/score-mc$N.json ] && exit 0
P=${O%/oracle}
if [[ $P == $B/rep-clonal* ]]; then R=$B/runs/clonal/${P#$B/rep-clonal*/*/}
elif [[ $P == $B/rep-base10* ]]; then R=$B/runs/base10/${P#$B/rep-base10*/*/}
else R=$(python3 -c "import json;print(json.load(open('$P/score.json'))['run'])"); fi
[ -f $O/glseqs.json ] || python glseqs.py $D $O/glseqs.json
o="--smooth-h --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --min-carriers $N"
python levelfree-frozen8.py $o --consensus-extend --outfname $O/f8-sm-mc$N.json > /dev/null 2>&1
python link.py $o --proto-json $O/f8-sm-mc$N.json --default-dir $D --removal-dir $O/allele-removal --outfname-link $O/f8smlink-mc$N.json > $O/f8smlink-mc$N.log 2>&1
python i1v2.py $o --proto-json $O/f8smlink-mc$N.json --removal-dir $O/allele-removal --outfname-i1 $O/f8i1-mc$N.json > $O/f8i1-mc$N.log 2>&1
python3 -c "
import json; d=json.load(open('$O/f8i1-mc$N.json'))
d['i1_remove']=[X for X,r in d['i1_results'].items() if any(t['rho_up']<0.1 for t in r['tests'])]
json.dump(d, open('$O/f8i1-mc$N-t0.1.json','w'))"
python score_e2e.py $R $P $O/f8-sm-mc$N.json $O/f8smlink-mc$N.json $O/f8i1-mc$N-t0.1.json > $O/score-mc$N.json || { rm -f $O/score-mc$N.json; echo "$O $N failed"; exit 1; }
echo "$O $N done"
