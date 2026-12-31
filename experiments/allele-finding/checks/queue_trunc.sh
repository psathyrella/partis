#!/bin/bash
# after make_trunc.py: add the 96 runs with real read starts to the NFS queue (p17jobs.txt)
until grep -q TRUNC-DONE /tmp/dralph/alrm/af/checks/make_trunc.log; do sleep 30; done
B=/fh/fast/matsen_e/dralph/partis-germline-inference
for f in $(find $B/p17/trunc -name reads.fa | sort); do d=$(dirname $f); R=$(cat $d/run.txt); echo "fasta $f $d ${R##*seed-}"; done >> $B/q/p17jobs.txt
echo "queued $(find $B/p17/trunc -name reads.fa | wc -l)"
