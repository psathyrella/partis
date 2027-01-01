#!/bin/bash
# P17: the prototype at the current settings (kcpdhkgil's options, the neighbour test uncapped with LR condition 30) plus a --spans option, on afrec-s.json,
# then the 3+ genes rule (three_genes.py), then for simulation score_e2e.py. p17one.sh <dir> <tag> <--spans options...>
# $AFREC: the afrec json to read (default afrec-s.json); $SUB=<N>: a random subsample of N reads (--subsample, as af1_li.sh), with -n<N> added to the tag.
# Writes f8-sm-<tag>.json, f8smlink-<tag>.json, f8i1-<tag>.json, f8i1-<tag>-t0.1.json, f8i1-<tag>r-t0.1.json (with the rule) and, if <dir>/run.txt or
# <dir>/score.json names a simulation run, score-<tag>r.json.
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
O=$1; T=$2; shift 2; S="$*"; D=/tmp/dralph/wt-af/data/germlines/human
[ -n "$CYST" ] && { T=${T}c; }  # $CYST=1: --drop-past-cyst (set below, once the removal dir is known), with c added to the tag
[ -n "$SUB" ] && { S="$S --subsample $SUB"; T=$T-n$SUB; }
done_already() { [ -f $O/f8i1-${T}r-t0.1.json ] || return 1; if [ -f $O/run.txt ] || [ -f $O/score.json ] || [[ $O == */rep-* ]]; then [ -s $O/score-${T}r.json ]; fi; }  # simulation: done only once scored
done_already && exit 0
[ -f $O/glseqs.json ] || python glseqs.py $D $O/glseqs.json
P="--smooth-h --gl-seqs $O/glseqs.json --only-chosen --keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins --keep-snp-changes --afrec $O/${AFREC:-afrec-s.json} $S"
RM=$O/allele-removal-s; [ -d $RM ] || RM=$O/allele-removal
if [ ! -d $RM ] && [ -f $O/cmd.txt ]; then RM=$(grep -o -- '--initial-germline-dir [^ ]*' $O/cmd.txt | cut -d' ' -f2); D=$RM; fi  # af1 runs with no removal (F1, F6): the given starting set, as af1_li.sh
[ -n "$CYST" ] && P="$P --drop-past-cyst $D,$RM"
python levelfree-frozen8.py $P --consensus-extend --max-n-mutes 23 --outfname $O/f8-sm-$T.json > $O/f8-sm-$T.log 2>&1 || { echo "$O $T search failed"; exit 1; }
python link.py $P --max-n-mutes 23 --link-closest --proto-pooled-h --proto-json $O/f8-sm-$T.json --default-dir $D --removal-dir $RM --outfname-link $O/f8smlink-$T.json > $O/f8smlink-$T.log 2>&1 || { echo "$O $T link failed"; exit 1; }
python i1v2.py $P --groups-all --max-n-mutes 1000 --proto-pooled-h --proto-json $O/f8smlink-$T.json --removal-dir $RM --outfname-i1 $O/f8i1-$T.json > $O/f8i1-$T.log 2>&1 || { echo "$O $T neighbour test failed"; exit 1; }
python3 -c "
import json; d=json.load(open('$O/f8i1-$T.json'))
d['i1_remove']=[X for X,r in d['i1_results'].items() if any(t['rho_up']<0.1 and t['lr']<30 for t in r['tests'])]
json.dump(d, open('$O/f8i1-$T-t0.1.json','w'))"
python three_genes.py --infname $O/f8i1-$T-t0.1.json --outfname $O/f8i1-${T}r-t0.1.json --gl-seqs $O/glseqs.json > $O/three-genes-$T.log 2>&1 || { echo "$O $T rule failed"; exit 1; }
if [ -f $O/run.txt ]; then  # a simulation with 5' ends cut (make_trunc.py): score against the run's simulated set, main's calls from this dir's own partis run
    python score_e2e.py $O $O $O/f8i1-${T}r-t0.1.json > $O/score-${T}r.json || { echo "$O $T score failed"; exit 1; }
elif [ -f $O/score.json ]; then  # af1
    A=/tmp/dralph/alrm/af/rep/af1-rec/${O#/fh/fast/matsen_e/dralph/partis-germline-inference/af1-spans/}/afrec.json  # af1-spans runs: score over the same window as the af1-rec runs
    [ -f $A ] && export SCORE_AFREC=$A
    python score.py $(python3 -c "import json;print(json.load(open('$O/score.json'))['run'])") $O $O/f8i1-${T}r-t0.1.json > $O/score-${T}r.json || { echo "$O $T score failed"; exit 1; }
elif [[ $O == */rep-* ]]; then  # whole repertoire
    B=/fh/fast/matsen_e/dralph/partis-germline-inference
    if [[ $O == $B/rep-clonal* ]]; then R=$B/runs/clonal/${O#$B/rep-clonal*/*/}; elif [[ $O == $B/rep-e2e* ]]; then R=$B/runs/e2e/${O#$B/rep-e2e*/}; else R=$B/runs/base10/${O#$B/rep-base10*/*/}; fi
    python score_e2e.py $R $O $O/f8i1-${T}r-t0.1.json > $O/score-${T}r.json || { echo "$O $T score failed"; exit 1; }
fi
echo "$O $T done"
