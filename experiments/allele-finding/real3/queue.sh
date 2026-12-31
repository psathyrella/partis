#!/bin/bash
# after prep.py: append a 'fasta' job (q/p17job.sh: afrec-s.json with every read's span, #500 removal) for each new real sample to q/p17jobs.txt, and
# start p17worker.sh on the NFS hosts (it skips lines already claimed)
until grep -q PREP-DONE /tmp/dralph/alrm/af/real3/prep.log; do sleep 30; done
B=/fh/fast/matsen_e/dralph/partis-germline-inference; Q=$B/q
for f in $(ls $B/real3/*/*/reads.fa | sort); do d=$(dirname $f); grep -q " $d " $Q/p17jobs.txt || echo "fasta $f $d 1" >> $Q/p17jobs.txt; done
wc -l < $Q/p17jobs.txt
for h in ermine conatus orca04 orca05 orca06; do
    n=3; [ $h = ermine ] && n=2
    for i in $(seq $n); do ssh $h "nohup bash $Q/p17worker.sh > /dev/null 2>&1 &"; done
done
echo QUEUED
