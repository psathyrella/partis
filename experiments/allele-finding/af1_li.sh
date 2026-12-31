#!/bin/bash
# af1: the link and I1 (b = 0.1) after an existing prototype output (f8-sm-<tag>[-n<N>].json, from af1_var.sh), at full size, 2,000 and 500 reads
# (the same --subsample as the prototype), scored with score.py into score-li-<tag>[-n<N>].json (keys f8smlink-<tag>[-n<N>], f8i1-<tag>[-n<N>]-t0.1).
# Runs with no removal (F1, F6: a given starting set) use that set as the post-removal set, so the link has nothing to test.
# af1_li.sh <tag> [prototype options]    (root: $AF1_ROOT, default rep/af1)
# $IN_TAG: read the prototype output f8-sm-<IN_TAG>[-n<N>].json instead of f8-sm-<tag> (to try link / I1 options on an existing prototype run)
TAG=$1; IN=${IN_TAG:-$1}; shift; export TAG IN OPTS="$*"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
cd /tmp/dralph/alrm/af
one() { O=$1; N=$2; R=$(python3 -c "import json;print(json.load(open('$O/score.json'))['run'])")
  sub=""; sfx=""; [ $N != full ] && { sub="--subsample $N"; sfx="-n$N"; }
  [ -f $O/score-li-$TAG$sfx.json ] && { echo $O $N done; return; }
  if [ -d $O/allele-removal/igh ]; then RM=$O/allele-removal; DEF=/tmp/dralph/wt-af/data/germlines/human
  else RM=$(grep -o -- '--initial-germline-dir [^ ]*' $O/cmd.txt | cut -d' ' -f2); DEF=$RM; fi
  o="--afrec $O/${AFREC:-afrec.json} --gl-seqs $O/glseqs.json --only-chosen --max-n-mutes 23 ${SMOOTH---smooth-h} $OPTS $sub"  # $SMOOTH='' turns --smooth-h off
  python link.py $o --proto-json $O/f8-sm-$IN$sfx.json --default-dir $DEF --removal-dir $RM --outfname-link $O/f8smlink-$TAG$sfx.json > $O/f8smlink-$TAG$sfx.log 2>&1 || { echo $O $N link failed; return; }
  o=$(echo "$o" | sed 's/--link-closest//')  # a link option
  python i1v2.py $o $I1_OPTS --proto-json $O/f8smlink-$TAG$sfx.json --removal-dir $RM --outfname-i1 $O/f8i1-$TAG$sfx.json > $O/f8i1-$TAG$sfx.log 2>&1 || { echo $O $N i1 failed; return; }
  python3 -c "
import json; d=json.load(open('$O/f8i1-$TAG$sfx.json'))
d['i1_remove']=[X for X,r in d['i1_results'].items() if any(t['rho_up']<0.1 and t['lr']<float('${I1_MAX_LR:-inf}') for t in r['tests'])]  # b = 0.1; \$I1_MAX_LR: also LR below it (the LR condition)
json.dump(d, open('$O/f8i1-$TAG$sfx-t0.1.json','w'))"
  python score.py $R $O $O/f8smlink-$TAG$sfx.json $O/f8i1-$TAG$sfx-t0.1.json > $O/score-li-$TAG$sfx.json && echo $O $N done || echo $O $N score failed; }
export -f one
for N in full 2000 500; do find ${AF1_ROOT:-rep/af1} -name score.json | sed 's|/score.json||' | xargs -P 12 -I{} bash -c "one {} $N"; done
echo ALLDONE
