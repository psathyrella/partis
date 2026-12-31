#!/bin/bash
# P17, third round: 3' margins only (no 5' margin). Every option (p17one.sh) on the 96 simulations with real read starts and the 44 real samples, each as soon as its afrec-s.json exists
cd /tmp/dralph/alrm/af
B=/fh/fast/matsen_e/dralph/partis-germline-inference
L=/tmp/dralph/alrm/af/checks/p17locks3; mkdir -p $L
V="m0.3:--spans mask --span-margin 0 --span-margin-3p 3
m0.5:--spans mask --span-margin 0 --span-margin-3p 5"
DIRS="$(find $B/p17/trunc -name run.txt | xargs -n1 dirname | sort) $(ls -d $B/real2/briney-326780-* $B/real2/gidoni/S* $B/real2/tang/*-naive $B/real2/tang/*-pass)"
ND=$(echo $DIRS | wc -w)
while true; do
    todo=""
    for d in $DIRS; do
        [ -f $d/afrec-s.json ] || continue
        while IFS=: read -r t opts; do
            k=$(echo $d | md5sum | cut -c1-12)-$t
            mkdir $L/$k 2>/dev/null && todo="$todo$d|$t|$opts\n"
        done <<< "$V"
    done
    if [ -n "$todo" ]; then
        printf "$todo" | xargs -P 14 -I{} bash -c 'IFS="|" read -r d t opts <<< "{}"; bash p17one.sh $d p17$t $opts'
    fi
    nready=$(for d in $DIRS; do [ -f $d/afrec-s.json ] && echo x; done | wc -l)
    [ $nready -ge $ND ] && [ -z "$todo" ] && break
    sleep 120
done
echo P17-VARIANTS-DONE
