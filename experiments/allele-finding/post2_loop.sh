#!/bin/bash
# keep running post2.sh on every finished replay (afrec.json present, replay.log has finished) until told to stop (touch post2.stop)
B=/fh/fast/matsen_e/dralph/partis-germline-inference
cd /tmp/dralph/alrm/af
while [ ! -f post2.stop ]; do
    for f in $(ls $B/rep-base10-n{2000,5000}/*/*/*/mm-*/seed-*/afrec.json $B/rep-base10-n{2000,5000}/*/gls/mm-*/seed-*/afrec.json $B/rep-clonal*/*/*/*/mm-*/seed-*/afrec.json $B/rep-clonal*/*/*/*/*/mm-*/seed-*/afrec.json $B/rep-clonal*/*/*/*/*/*/mm-*/seed-*/afrec.json 2>/dev/null); do
        O=$(dirname $f); [ -f $O/score-post2.json ] || ! grep -q "total time" $O/replay.log 2>/dev/null || echo $O
    done | sort -u | xargs -r -P 10 -n 1 bash post2.sh
    sleep 120
done
