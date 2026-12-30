#!/bin/bash
# 3'-capped real sample: frozen7 and the link: real_post.sh <cap3p dir>
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
O=$1
[ -f $O/glseqs.json ] || python glseqs.py /tmp/dralph/wt-af/data/germlines/human $O/glseqs.json
[ -f $O/f7c.json ] || python levelfree-frozen7.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --consensus-extend --outfname $O/f7c.json > $O/f7c.log 2>&1
# removed alleles: the default set minus the run's final set (no removal output dir on real runs)
[ -f $O/f7link.json ] || python link.py --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --proto-json $O/f7c.json --default-dir /tmp/dralph/wt-af/data/germlines/human --removal-dir $O/partis/sw/germline-sets --outfname-link $O/f7link.json > $O/f7link.log 2>&1
echo "$O done"
