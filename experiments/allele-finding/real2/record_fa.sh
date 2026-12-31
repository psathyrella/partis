#!/bin/bash
# as record.sh, for a fasta: record_fa.sh <fasta> <outdir>   (#500 removal + recorder with groups_all, vsearch collapse, thneed /tmp/dralph/wt-ratio-rec)
F=$1; O=$2; mkdir -p $O
[ -f $O/afrec-g.json ] && { echo "$O done"; exit 0; }
WT=/tmp/dralph/wt-ratio-rec
source ~/work/partis/.venv/bin/activate
export PYTHONPATH=$WT TERM=xterm PARTIS_AF_COLLAPSE=vsearch
cd $WT
PARTIS_AF_RECORD=$O/afrec-g.json python bin/partis cache-parameters --infname $F --locus igh --only-smith-waterman --initial-germline-dir data/germlines/human --allele-removal-outdir $O/allele-removal --debug-allele-finding --n-procs 6 --parameter-dir $O/partis --random-seed 0 > $O/record.log 2>&1
echo "$O exit $? $(date +%H:%M)"
