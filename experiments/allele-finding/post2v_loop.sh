#!/bin/bash
# post2.sh on every finished vsearch-collapse replay (rep-*-vsearch*), until post2v.stop exists
B=/fh/fast/matsen_e/dralph/partis-germline-inference
cd /tmp/dralph/alrm/af
while [ ! -f post2v.stop ]; do
    for f in $(ls $B/rep-clonal-vsearch*/*/*/*/*/mm-*/seed-*/afrec.json $B/rep-clonal-vsearch*/*/*/*/*/*/mm-*/seed-*/afrec.json $B/rep-base10-vsearch*/*/sample/*/mm-*/seed-*/afrec.json $B/rep-e2e-vsearch*/*/*/mm-*/seed-*/afrec.json 2>/dev/null); do
        O=$(dirname $f); [ -f $O/score-post2.json ] || ! grep -q "total time" $O/replay.log 2>/dev/null || echo $O
    done | sort -u | xargs -r -P 8 -n 1 bash post2.sh
    sleep 120
done
