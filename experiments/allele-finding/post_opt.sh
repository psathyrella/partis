#!/bin/bash
# post_opt.sh <dir> <tag> [prototype options]: as post2.sh, with extra options for the prototype (and for the link and I1, which read the same parser),
# writing f8-sm-<tag>.json, f8smlink-<tag>.json, f8i1-<tag>.json, f8i1-<tag>-t0.1.json, score-<tag>.json
# $AFREC_NAME / $AFRECG_NAME: the input files in <dir> (default afrec.json / afrec-g.json; e.g. afrec-even.json, checks/even_filter.py).
# $SMOOTH (default --smooth-h) and $CE (default --consensus-extend): set to '' to turn either off.
# --link-closest goes only to the link, --proto-pooled-h only to the link and the neighbour test. $NT_ALL set: the neighbour test on every read (no 23-mutation cap).
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
O=$1; T=$2; shift 2; X="$@"; B=/fh/fast/matsen_e/dralph/partis-germline-inference; D=/tmp/dralph/wt-af/data/germlines/human
SMOOTH=${SMOOTH---smooth-h}; CE=${CE---consensus-extend}
[ -f $O/score-$T.json ] && exit 0
P=${O%/oracle}; P=${P%/nocollapse}
if [[ $P == $B/rep-clonal* ]]; then R=$B/runs/clonal/${P#$B/rep-clonal*/*/}
elif [[ $P == $B/rep-e2e* ]]; then R=$B/runs/e2e/${P#$B/rep-e2e*/}
elif [[ $P == $B/rep-base10* ]]; then R=$B/runs/base10/${P#$B/rep-base10*/*/}
else R=$(python3 -c "import json;print(json.load(open('$P/score.json'))['run'])"); fi
[ -f $O/glseqs.json ] || python glseqs.py $D $O/glseqs.json
o="$SMOOTH --afrec $O/${AFREC_NAME:-afrec.json} --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 $X"
ol=$o  # the link: everything
oi=$(echo "$o" | sed 's/--link-closest//')  # the neighbour test
o=$(echo "$oi" | sed 's/--proto-pooled-h//')  # the prototype
[ -n "$NT_ALL" ] && oi="$oi --afrec $O/${AFRECG_NAME:-afrec-g.json} --groups-all --max-n-mutes 1000"  # \$NT_ALL: the neighbour test without the 23-mutation cap (only the neighbour test)
python levelfree-frozen8.py $o $CE --outfname $O/f8-sm-$T.json > /dev/null 2>&1
python link.py $ol --proto-json $O/f8-sm-$T.json --default-dir $D --removal-dir $O/allele-removal --outfname-link $O/f8smlink-$T.json > $O/f8smlink-$T.log 2>&1
python i1v2.py $oi --proto-json $O/f8smlink-$T.json --removal-dir $O/allele-removal --outfname-i1 $O/f8i1-$T.json > $O/f8i1-$T.log 2>&1
python3 -c "
import json; d=json.load(open('$O/f8i1-$T.json'))
d['i1_remove']=[X for X,r in d['i1_results'].items() if any(t['rho_up']<0.1 and t['lr']<float('${I1_MAX_LR:-inf}') for t in r['tests'])]  # b = 0.1; \$I1_MAX_LR: also LR below it (the LR condition)
json.dump(d, open('$O/f8i1-$T-t0.1.json','w'))"
python score_e2e.py $R $P $O/f8-sm-$T.json $O/f8smlink-$T.json $O/f8i1-$T-t0.1.json > $O/score-$T.json || { rm -f $O/score-$T.json; echo "$O $T failed"; exit 1; }
echo "$O $T done"
