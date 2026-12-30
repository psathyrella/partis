#!/bin/bash
# re-record the 264 af1 runs with vsearch clone collapse (which records the collapse groups) into rep/af1-rec/, then run the new baseline (phl3) and
# the new baseline with --keep-clone-reads (kcphl3) at full size, 2,000 and 500 reads
cd /tmp/dralph/alrm/af
export PARTIS_AF_COLLAPSE=vsearch
one_rec() { O=$1; N=rep/af1-rec/${O#rep/af1/}; mkdir -p $N
  R=$(python3 -c "import json;print(json.load(open('$O/score.json'))['run'])")
  bash replay.sh $R $(readlink -f $N) > /dev/null 2>&1
  cp $O/score.json $O/glseqs.json $N/ 2>/dev/null
  [ -f $N/afrec.json ] && echo "$N recorded" || echo "$N failed"; }
export -f one_rec
find rep/af1 -name score.json | sed 's|/score.json||' | xargs -P 12 -I{} bash -c 'one_rec {}'
echo REC-DONE
AF1_ROOT=rep/af1-rec bash af1_var.sh phl3 --max-w 50 --pooled-h --stage3-null-w0 --min-lr-candidate 3 > af1rec_phl3.log 2>&1
AF1_ROOT=rep/af1-rec bash af1_var.sh kcphl3 --keep-clone-reads --max-w 50 --pooled-h --stage3-null-w0 --min-lr-candidate 3 > af1rec_kcphl3.log 2>&1
echo ALLDONE
