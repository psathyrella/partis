#!/bin/bash
# the new current settings: uneven reads left out (kcpdhkgilev / curev) plus the 3+ genes rule (three_genes.py) -> tag kcpdhkgilevr / curevr, scored
cd /tmp/dralph/alrm/af
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
B=/fh/fast/matsen_e/dralph/partis-germline-inference
one_wr() { O=$1; P=${O%/oracle}
  if [[ $P == $B/rep-clonal* ]]; then R=$B/runs/clonal/${P#$B/rep-clonal*/*/}; elif [[ $P == $B/rep-e2e* ]]; then R=$B/runs/e2e/${P#$B/rep-e2e*/}; else R=$B/runs/base10/${P#$B/rep-base10*/*/}; fi
  python three_genes.py --infname $O/f8i1-kcpdhkgilev-t0.1.json --outfname $O/f8i1-kcpdhkgilevr-t0.1.json --gl-seqs $O/glseqs.json --plotdir $O/plots-kcpdhkgilevr > $O/three-genes-kcpdhkgilevr.log 2>&1 || { echo "$O rule failed"; return; }
  python score_e2e.py $R $P $O/f8-sm-kcpdhkgilev.json $O/f8smlink-kcpdhkgilev.json $O/f8i1-kcpdhkgilevr-t0.1.json > $O/score-kcpdhkgilevr.json && echo "$O done" || echo "$O score failed"; }
export -f one_wr; export B
cat kc-ratio-dirs.txt | xargs -P 14 -I{} bash -c 'one_wr {}'
echo WR-DONE
one_af1() { O=$1; R=$(python3 -c "import json;print(json.load(open('$O/score.json'))['run'])")
  for sfx in "" -n2000 -n500; do
    python three_genes.py --infname $O/f8i1-kcpdhkgilev$sfx-t0.1.json --outfname $O/f8i1-kcpdhkgilevr$sfx-t0.1.json --gl-seqs $O/glseqs.json > $O/three-genes-kcpdhkgilevr$sfx.log 2>&1 || { echo "$O $sfx rule failed"; continue; }
    python score.py $R $O $O/f8i1-kcpdhkgilevr$sfx-t0.1.json > $O/score-li-kcpdhkgilevr$sfx.json && echo "$O $sfx done" || echo "$O $sfx score failed"
  done; }
export -f one_af1
find rep/af1-rec -name score.json | sed 's|/score.json||' | xargs -P 14 -I{} bash -c 'one_af1 {}'
echo AF1-DONE
for O in $(ls -d $B/real2/briney-326780-* $B/real2/gidoni/S* $B/real2/tang/*-naive $B/real2/tang/*-pass); do
  python three_genes.py --infname $O/f8i1-curev-t0.1.json --outfname $O/f8i1-curevr-t0.1.json --gl-seqs $O/glseqs.json --plotdir $O/plots-curevr > $O/three-genes-curevr.log 2>&1 && echo "$O done" || echo "$O rule failed"
done
echo ALL-EVR-DONE
