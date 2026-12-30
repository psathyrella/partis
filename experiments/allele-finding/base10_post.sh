#!/bin/bash
# after a realistic-run replay (NFS queue) finishes: frozen7, link, score. base10_post.sh <replay dir under rep-base10>
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
O=$1; B=/fh/fast/matsen_e/dralph/partis-germline-inference
rel=${O#$B/rep-base10*/*/}; R=$B/runs/base10/$rel
[ -f $O/score-link.json ] && exit 0
[ -f $O/glseqs.json ] || python glseqs.py /tmp/dralph/wt-af/data/germlines/human $O/glseqs.json
[ -f $O/f7c.json ] || python levelfree-frozen7.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend --outfname $O/f7c.json > $O/f7c.log 2>&1
[ -f $O/f7link.json ] || python link.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --proto-json $O/f7c.json --default-dir /tmp/dralph/wt-af/data/germlines/human --removal-dir $O/allele-removal --outfname-link $O/f7link.json > $O/f7link.log 2>&1
[ -f $O/f8-sm.json ] || python levelfree-frozen8.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend --smooth-h --outfname $O/f8-sm.json > /dev/null 2>&1
[ -f $O/f8smlink.json ] || python link.py --smooth-h --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --proto-json $O/f8-sm.json --default-dir /tmp/dralph/wt-af/data/germlines/human --removal-dir $O/allele-removal --outfname-link $O/f8smlink.json > $O/f8smlink.log 2>&1
python score_e2e.py $R $O $O/f7c.json $O/f7link.json $O/f8-sm.json $O/f8smlink.json > $O/score-link.json || rm -f $O/score-link.json
echo "$O scored"
