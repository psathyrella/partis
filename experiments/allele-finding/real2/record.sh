#!/bin/bash
# record Briney 326780 biological replicate <r> (first 100,000 reads) for the current prototype: #500 removal + the recorder (groups_all), vsearch collapse,
# as replay_g_wr.sh does for the simulations, on thneed with /tmp/dralph/wt-ratio-rec: record.sh <r>
r=$1; O=/fh/fast/matsen_e/dralph/partis-germline-inference/real2/briney-326780-$r; mkdir -p $O
[ -f $O/afrec-g.json ] && { echo "$O done"; exit 0; }
WT=/tmp/dralph/wt-ratio-rec
source ~/work/partis/.venv/bin/activate
export PYTHONPATH=$WT TERM=xterm PARTIS_AF_COLLAPSE=vsearch
cd $WT
PARTIS_AF_RECORD=$O/afrec-g.json python bin/partis cache-parameters --infname /fh/fast/matsen_e/data/briney-great-rep/326780/consensus-cdr3nt-90_minimal/${r}_consensus.csv --name-column seq_id --seq-column vdj_nt --locus igh --n-max-queries 100000 --only-smith-waterman --initial-germline-dir data/germlines/human --allele-removal-outdir $O/allele-removal --debug-allele-finding --n-procs 6 --parameter-dir $O/partis --random-seed 0 > $O/record.log 2>&1
echo "$O exit $? $(date +%H:%M)"
