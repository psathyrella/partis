#!/bin/bash
# example plots with plan.md step 6's fixed configuration: prototype, link and neighbour test with --plotdir, on one #500 clonal generated-set run
# (template kept, multiplier 1, seed 1), written to af/plots-example-plan-config (af/plots-example, made without --stage3-null-w0, --max-w 50,
# --pooled-h ..., is left as it is)
cd /tmp/dralph/alrm/af
B=/fh/fast/matsen_e/dralph/partis-germline-inference
O=$B/rep-clonal-vsearch-rec/ratio/geometric-5/e2e/template-kept/mm-1/seed-1
D=$B/af/plots-example-plan-config
mkdir -p $D
P="--smooth-h --afrec $O/afrec.json --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 --keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3"
python levelfree-frozen8.py $P --cross-closest --consensus-extend --outfname $D/proto.json --plotdir $D
python link.py $P --link-closest --proto-json $D/proto.json --default-dir /tmp/dralph/wt-af/data/germlines/human --removal-dir $O/allele-removal --outfname-link $D/link.json --plotdir $D/link
python i1v2.py $P --proto-json $D/link.json --removal-dir $O/allele-removal --outfname-i1 $D/i1.json --plotdir $D/i1
echo done
