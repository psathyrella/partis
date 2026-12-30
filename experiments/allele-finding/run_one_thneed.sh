#!/bin/bash
# thneed copy of run_one_nfs.sh for af1 lines, using /tmp/dralph/wt-af (main + env-gated recorder): run_one_thneed.sh <outdir> <harness args...>; skips dirs that already exist (started by an NFS host)
O=$1; shift
[ -f $O/partis/performance-final.yaml ] && { echo "$O done"; exit 0; }
mkdir -p $O
source ~/work/partis/.venv/bin/activate
export PYTHONPATH=/tmp/dralph/wt-af TERM=xterm
cd /tmp/dralph/wt-af
python bin/test-germline-inference.py --methods simu:partis --n-sim-events 10000 --n-procs 16 --outdir $O --partis-path /tmp/dralph/wt-af/bin/partis "$@" > $O/run.log 2>&1
echo "$O exit $? thneed $(date +%H:%M)"
