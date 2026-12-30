#!/bin/bash
# I1 only, on an existing variant's prototype + link output: i1_var.sh <dir> <base tag> <new tag> [I1 / prototype options]
# writes f8i1-<new tag>.json, f8i1-<new tag>-t0.1.json, score-<new tag>.json (key f8i1-<new tag>-t0.1)
cd /tmp/dralph/alrm/af
O=$1; BT=$2; T=$3; shift 3; X="$@"; B=/fh/fast/matsen_e/dralph/partis-germline-inference
[ -f $O/score-$T.json ] && exit 0
P=${O%/oracle}; P=${P%/nocollapse}
if [[ $P == $B/rep-clonal* ]]; then R=$B/runs/clonal/${P#$B/rep-clonal*/*/}
elif [[ $P == $B/rep-e2e* ]]; then R=$B/runs/e2e/${P#$B/rep-e2e*/}
elif [[ $P == $B/rep-base10* ]]; then R=$B/runs/base10/${P#$B/rep-base10*/*/}
fi
o="--smooth-h --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 $X"
python i1v2.py $o --proto-json $O/f8smlink-$BT.json --removal-dir $O/allele-removal --outfname-i1 $O/f8i1-$T.json > $O/f8i1-$T.log 2>&1
python3 -c "
import json; d=json.load(open('$O/f8i1-$T.json'))
d['i1_remove']=[X for X,r in d['i1_results'].items() if any(t['rho_up']<0.1 for t in r['tests'])]
json.dump(d, open('$O/f8i1-$T-t0.1.json','w'))"
python score_e2e.py $R $P $O/f8i1-$T-t0.1.json > $O/score-$T.json || { rm -f $O/score-$T.json; echo "$O $T failed"; exit 1; }
echo "$O $T done"
