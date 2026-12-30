#!/bin/bash
# wait for all 11 capped real samples, then frozen7, link, frozen8 variants, and reproducibility per person/pair
B=/fh/fast/matsen_e/dralph/partis-germline-inference
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
until [ $(grep -l 'total time' $B/real/cap3p-*/run.log 2>/dev/null | wc -l) -ge 11 ]; do sleep 60; done
post() {
    O=$1
    bash /tmp/dralph/alrm/af/real_post.sh $O
    for v in "sm:--smooth-h" "smfb3:--smooth-h --free-bins 3" "smfb3rf:--smooth-h --free-bins 3 --stage3-refit"; do
        n=${v%%:*}; opt=${v#*:}
        [ -f $O/f8-$n.json ] || python levelfree-frozen8.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend $opt --outfname $O/f8-$n.json > /dev/null 2>&1
    done
}
export -f post
ls -d $B/real/cap3p-* | xargs -P 11 -I{} bash -c 'post {}'
V=f7c:f7link:f8-sm:f8-smfb3:f8-smfb3rf
for grp in "briney:briney-326780-1 briney-326780-2 briney-326780-3" "rubelt-pair1:rubelt-1A-naive rubelt-1A-memory rubelt-1B-naive rubelt-1B-memory" "rubelt-pair2:rubelt-2A-naive rubelt-2A-memory rubelt-2B-naive rubelt-2B-memory"; do
    name=${grp%%:*}; dirs=""
    for s in ${grp#*:}; do dirs="$dirs $B/real/cap3p-$s"; done
    python real/consistency.py --variants $V $dirs > $B/real/consistency-cap3p-$name.txt 2>&1
done
echo REALDONE
