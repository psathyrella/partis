#!/bin/bash
# as replay.sh, with vsearch collapse, writing the recording to <outdir>/afrec-g.json (which also has 'groups_all': collapse groups of every read,
# including those with more than 23 mutations), with its own parameter and removal dirs, so the existing recording is left alone: replay_g.sh <run dir> <outdir>
R=$1; O=$2
[ -f $O/afrec-g.json ] && exit 0
source ~/work/partis/.venv/bin/activate
export PYTHONPATH=${WT:-/tmp/dralph/wt-af} TERM=xterm PARTIS_AF_COLLAPSE=vsearch
cmd=$(grep -a 'partis cache-parameters' $R/run.log | grep -a -- '--only-smith-waterman' | head -1 | sed 's/\x1b\[[0-9;]*m//g; s/^run //')
[ -z "$cmd" ] && { echo "$R no cmd"; exit 1; }
cmd=$(echo "$cmd" | sed "s|[^ ]*/bin/partis|${WT:-/tmp/dralph/wt-af}/bin/partis|; s|--parameter-dir [^ ]*|--parameter-dir $O/partis-g|; s|--allele-removal-outdir [^ ]*|--allele-removal-outdir $O/allele-removal-g|; s|--n-procs [0-9]*|--n-procs 2|")
cd ${WT:-/tmp/dralph/wt-af}
PARTIS_AF_RECORD=$O/afrec-g.json $cmd > $O/replay-g.log 2>&1
echo "$R exit $?"
rm -rf $O/partis-g
