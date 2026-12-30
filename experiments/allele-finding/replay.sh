#!/bin/bash
# rerun one harness run's inference cache-parameters with the recording allele finder (${WT:-/tmp/dralph/wt-af}), writing <outdir>/afrec.json and <outdir>/replay.log: replay.sh <run dir> <outdir>
R=$1; O=$2; mkdir -p $O
[ -f $O/afrec.json ] && exit 0
source ~/work/partis/.venv/bin/activate
export PYTHONPATH=${WT:-/tmp/dralph/wt-af} TERM=xterm
cmd=$(grep -a 'partis cache-parameters' $R/run.log | grep -a -- '--only-smith-waterman' | head -1 | sed 's/\x1b\[[0-9;]*m//g; s/^run //')
[ -z "$cmd" ] && { echo "$R no cmd"; exit 1; }
cmd=$(echo "$cmd" | sed "s|[^ ]*/bin/partis|${WT:-/tmp/dralph/wt-af}/bin/partis|; s|--parameter-dir [^ ]*|--parameter-dir $O/partis|; s|--allele-removal-outdir [^ ]*|--allele-removal-outdir $O/allele-removal|; s|--n-procs [0-9]*|--n-procs 2|")
cd ${WT:-/tmp/dralph/wt-af}  # the harness passes relative paths (e.g. --initial-germline-dir data/germlines/human)
echo "$cmd" > $O/cmd.txt
PARTIS_AF_RECORD=$O/afrec.json $cmd > $O/replay.log 2>&1
echo "$R exit $?"
rm -rf $O/partis/sw-cache-*.yaml
