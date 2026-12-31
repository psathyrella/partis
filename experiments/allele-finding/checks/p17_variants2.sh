#!/bin/bash
# P17, second round: separate 5\' and 3\' margins (5\' margin 20 from checks/boundary_rate.py). Every option (p17one.sh) on the 96 simulations with real read starts and the 44 real samples, each as soon as its afrec-s.json exists
cd /tmp/dralph/alrm/af
B=/fh/fast/matsen_e/dralph/partis-germline-inference
L=/tmp/dralph/alrm/af/checks/p17locks2; mkdir -p $L
V="m20.0:--spans mask --span-margin 20 --span-margin-3p 0
m20.5:--spans mask --span-margin 20 --span-margin-3p 5
m20.10:--spans mask --span-margin 20 --span-margin-3p 10
m20.20:--spans mask --span-margin 20 --span-margin-3p 20
m0.10:--spans mask --span-margin 0 --span-margin-3p 10"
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
        printf "$todo" | xargs -P 26 -I{} bash -c 'IFS="|" read -r d t opts <<< "{}"; bash p17one.sh $d p17$t $opts'
    fi
    nready=$(for d in $DIRS; do [ -f $d/afrec-s.json ] && echo x; done | wc -l)
    [ $nready -ge $ND ] && [ -z "$todo" ] && break
    sleep 120
done
echo P17-VARIANTS-DONE
