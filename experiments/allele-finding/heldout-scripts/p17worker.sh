#!/bin/bash
# pull jobs from p17jobs.txt (one per line), claiming each with a lock dir in p17locks/: p17worker.sh   (new lines can be appended while workers run)
Q=/fh/fast/matsen_e/dralph/partis-germline-inference/q
mkdir -p $Q/p17locks
while true; do
    i=0; claimed=0
    while read -r line; do
        i=$((i + 1))
        mkdir $Q/p17locks/$i 2>/dev/null || continue
        claimed=1
        bash $Q/p17job.sh $line >> $Q/p17progress.txt 2>&1
    done < $Q/p17jobs.txt
    [ $claimed = 0 ] && break
done
echo "worker done $(hostname) $(date +%H:%M)" >> $Q/p17progress.txt
