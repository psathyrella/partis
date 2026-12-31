#!/bin/bash
# record one held-out whole-repertoire simulation as the development grid's -vsearch-rec dirs were (q/job.sh vsearchrec + replay_g_wr.sh): #500 removal,
# vsearch collapse, the recorder with groups_all (thneed /tmp/dralph/wt-ratio-rec), random seed from the dir name, optional --n-random-queries.
# record_wr.sh <run dir under heldout/runs/{base10,clonal,e2e/ratio}> [n reads]. Writes afrec-g.json, and afrec.json as a link to it (same reads and groups).
R=$1; N=$2; H=/fh/fast/matsen_e/dralph/partis-germline-inference-heldout
sfx=""; [ -n "$N" ] && sfx="-n$N"
case $R in
  $H/runs/base10/*) O=$H/rep-base10-vsearch-rec$sfx/ratio/${R#$H/runs/base10/};;
  $H/runs/clonal/*) O=$H/rep-clonal-vsearch-rec$sfx/ratio/${R#$H/runs/clonal/};;
  $H/runs/e2e/ratio/*) O=$H/rep-e2e-vsearch-rec$sfx/ratio/${R#$H/runs/e2e/ratio/};;
  *) echo "$R: unknown kind"; exit 1;;
esac
[ -f $O/afrec-g.json ] && { echo "$O done"; exit 0; }
mkdir -p $O; seed=${R##*seed-}; nq=""; [ -n "$N" ] && nq="--n-random-queries $N"
WT=/tmp/dralph/wt-ratio-rec
source ~/work/partis/.venv/bin/activate
export PYTHONPATH=$WT TERM=xterm PARTIS_AF_COLLAPSE=vsearch
cd $WT
PARTIS_AF_RECORD=$O/afrec-g.json python bin/partis cache-parameters --infname $R/simu.yaml --only-smith-waterman --initial-germline-dir data/germlines/human --allele-removal-outdir $O/allele-removal --debug-allele-finding --is-simu --simulation-germline-dir $R/germlines/simulation --n-procs 4 --parameter-dir $O/partis --random-seed $seed $nq > $O/record.log 2>&1
e=$?
[ $e = 0 ] && ln -sf afrec-g.json $O/afrec.json
echo "$O exit $e $(date +%H:%M)"
