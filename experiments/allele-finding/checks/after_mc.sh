#!/bin/bash
# once run_mc.sh is done: V naive Hamming distance (q/naive_hamming.py) for its three tags on the 192 whole repertoires, 20 workers on orca04-06 and ermine
B=/fh/fast/matsen_e/dralph/partis-germline-inference
until grep -q MC-DONE /tmp/dralph/alrm/af/checks/run_mc.log; do sleep 120; done
J=$B/q/nh-mc-jobs.txt; L=$B/q/nh-mc-locks; P=$B/q/nh-mc-progress.txt; : > $J; : > $P; mkdir -p $L
awk '$3=="main"{print $1, $2}' $B/q/nh-jobs.txt | sort -u | while read r o; do for N in 10 20 30; do echo "$r $o f8i1-m4evmc${N}cr-t0.1"; done; done > $J
start() { timeout 30 ssh -f -n -o ConnectTimeout=5 $1 "cd /tmp && setsid nohup bash $B/q/genworker.sh $J $L $B/q/nh.sh $P > /dev/null 2>&1 < /dev/null &"; }
for h in orca04 orca05 orca06; do for k in 1 2 3 4 5 6; do start $h; done; done; start ermine; start ermine
left() { while read r o m; do [ -f $o/nh/$m.json ] || echo x; done < $J | wc -l; }
sleep 600
until [ $(left) = 0 ] || [ $(ls $L | wc -l) -ge $(wc -l < $J) -a $(for h in orca04 orca05 orca06 ermine; do timeout 20 ssh -o ConnectTimeout=5 $h "ps -eo args | grep -c '[n]aive_hamming.py'"; done | paste -sd+ | bc) = 0 ]; do sleep 300; done
echo "NH-MC-DONE, jobs without output: $(left)"
