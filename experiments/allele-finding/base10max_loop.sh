#!/bin/bash
# post-process realistic-run replays as they finish (replay.log has "total time"), until all 32 are scored
B=/fh/fast/matsen_e/dralph/partis-germline-inference
while true; do
    for L in $(ls $B/rep-base10*/*/sample/*/mm-*/seed-*/replay.log 2>/dev/null); do
        O=$(dirname $L)
        grep -q 'total time' $L && [ ! -f $O/score-link.json ] && bash /tmp/dralph/alrm/af/base10_post.sh $O
    done
    n=$(ls $B/rep-base10*/*/sample/*/mm-*/seed-*/score-link.json 2>/dev/null | wc -l)
    [ $n -ge 144 ] && break
    sleep 60
done
echo BASE10MAXDONE
