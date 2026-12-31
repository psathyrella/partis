#!/bin/bash
# one full-size development whole-repertoire run, split into two random halves of its reads (split_half.py); on each half: the partis run as the
# development grid's (#500 removal, vsearch collapse, recorder with groups_all; as replay_g_wr.sh), then the prototype at the current settings
# (kcpdhkgil, as run_lrc.sh: post_opt.sh with NT_ALL=1 I1_MAX_LR=30), then score_e2e.py (main's final set is the half's own partis run's).
# half_one.sh <rep-*-vsearch-rec/ratio/... dir>   writes /fh/fast/.../halves/<same path below the rep dir>/h{0,1}/
O=$1; B=/fh/fast/matsen_e/dralph/partis-germline-inference
if [[ $O == $B/rep-clonal* ]]; then R=$B/runs/clonal/${O#$B/rep-clonal*/*/}
elif [[ $O == $B/rep-e2e* ]]; then R=$B/runs/e2e/ratio/${O#$B/rep-e2e*/*/}
else R=$B/runs/base10/${O#$B/rep-base10*/*/}; fi
H=$B/halves/${O#$B/}
WT=/tmp/dralph/wt-ratio-rec
source ~/work/partis/.venv/bin/activate
export TERM=xterm OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
mkdir -p $H
[ -f $H/h1/simu.yaml ] || PYTHONPATH=$WT python /tmp/dralph/alrm/af/halves/split_half.py $R/simu.yaml $H > $H/split.log 2>&1 || { echo "$O split failed"; exit 1; }
seed=${R##*seed-}
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins --keep-snp-changes"
for h in h0 h1; do
    D=$H/$h
    if [ ! -f $D/afrec-g.json ]; then
        (cd $WT && PYTHONPATH=$WT PARTIS_AF_COLLAPSE=vsearch PARTIS_AF_RECORD=$D/afrec-g.json python bin/partis cache-parameters --infname $D/simu.yaml --only-smith-waterman --initial-germline-dir data/germlines/human --allele-removal-outdir $D/allele-removal --debug-allele-finding --is-simu --simulation-germline-dir $D/germlines/simulation --n-procs 4 --parameter-dir $D/partis --random-seed $seed > $D/record.log 2>&1) || { echo "$D partis failed"; exit 1; }
        ln -sf afrec-g.json $D/afrec.json
    fi
    # post_opt.sh finds the run dir from the path; here the half dir is its own run dir (simu.yaml, germlines/), and score_e2e.py falls back to $D/partis/sw/germline-sets for main
    (cd /tmp/dralph/alrm/af && NT_ALL=1 I1_MAX_LR=30 bash halves/post_half.sh $D kcpdhkgil $P --link-closest --proto-pooled-h) || { echo "$D prototype failed"; exit 1; }
done
echo "$O halves done $(date +%H:%M)"
