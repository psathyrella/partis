#!/bin/bash
# post_opt.sh <dir> kc --keep-clone-reads on every finished partis run in rep-*-vsearch-rec*, until all 384 have score-kc.json
B=/fh/fast/matsen_e/dralph/partis-germline-inference
cd /tmp/dralph/alrm/af
while true; do
    for f in $(ls $B/rep-clonal-vsearch-rec*/*/*/*/*/mm-*/seed-*/afrec.json $B/rep-clonal-vsearch-rec*/*/*/*/*/*/mm-*/seed-*/afrec.json $B/rep-base10-vsearch-rec*/*/sample/*/mm-*/seed-*/afrec.json $B/rep-e2e-vsearch-rec*/*/*/mm-*/seed-*/afrec.json 2>/dev/null); do
        O=$(dirname $f); [ -f $O/score-kc.json ] || ! grep -q "total time" $O/replay.log 2>/dev/null || echo $O
    done | sort -u | xargs -r -P 8 -I{} bash post_opt.sh {} kc --keep-clone-reads
    n=$(ls $B/rep-*-vsearch-rec*/*/*/*/*/mm-*/seed-*/score-kc.json $B/rep-*-vsearch-rec*/*/*/*/mm-*/seed-*/score-kc.json $B/rep-*-vsearch-rec*/*/*/mm-*/seed-*/score-kc.json 2>/dev/null | sort -u | wc -l)
    [ $n -ge 384 ] && { echo "kc all done $n"; break; }
    sleep 120
done
