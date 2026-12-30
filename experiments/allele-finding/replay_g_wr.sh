#!/bin/bash
# re-record one #500 whole-repertoire run (a -vsearch-rec dir) on thneed with the recorder that also writes 'groups_all', into <dir>/afrec-g.json, with
# the command of q/job.sh (vsearchrec), its own parameter and removal dirs: replay_g_wr.sh <rep-*-vsearch-rec*/ratio/... dir>
O=$1; B=/fh/fast/matsen_e/dralph/partis-germline-inference
[ -f $O/afrec-g.json ] && { echo "$O done"; exit 0; }
if [[ $O == $B/rep-clonal* ]]; then R=$B/runs/clonal/${O#$B/rep-clonal*/*/}
elif [[ $O == $B/rep-e2e* ]]; then R=$B/runs/e2e/ratio/${O#$B/rep-e2e*/*/}
else R=$B/runs/base10/${O#$B/rep-base10*/*/}; fi
nmax=$(echo $O | grep -o -- '-vsearch-rec-n[0-9]*' | grep -o '[0-9]*$'); nq=""; [ -n "$nmax" ] && nq="--n-random-queries $nmax"
seed=${R##*seed-}
WT=/tmp/dralph/wt-ratio-rec
source ~/work/partis/.venv/bin/activate
export PYTHONPATH=$WT TERM=xterm PARTIS_AF_COLLAPSE=vsearch
cd $WT
PARTIS_AF_RECORD=$O/afrec-g.json python bin/partis cache-parameters --infname $R/simu.yaml --only-smith-waterman --initial-germline-dir data/germlines/human --allele-removal-outdir $O/allele-removal-g --debug-allele-finding --is-simu --simulation-germline-dir $R/germlines/simulation --n-procs 4 --parameter-dir $O/partis-g --random-seed $seed $nq > $O/replay-g.log 2>&1
e=$?
rm -rf $O/partis-g
python3 -c "
import json
a, b = json.load(open('$O/afrec.json')), json.load(open('$O/afrec-g.json'))
same = sorted(map(sorted, a['groups'])) == sorted(map(sorted, b['groups'])) and a['reads'] == b['reads'] and sorted(a['chosen']) == sorted(b['chosen']) and a['calls'] == b['calls']
print('$O exit $e', 'SAME' if same else 'DIFFERENT', '%d groups_all, %d of %d reads' % (len(b['groups_all']), len(set(u for g in b['groups_all'] for u in g)), len(b['reads'])))"
