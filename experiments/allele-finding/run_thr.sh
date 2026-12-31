#!/bin/bash
# the calling thresholds, never scanned (--min-lr 30 and --min-rho 0.02: new alleles in the new-allele search and the link, and the template test), on the
# current settings (kcpdhkgil: neighbour test uncapped with the LR condition at 30, which stays fixed): curL10/20/50/100 and curR01/03
cd /tmp/dralph/alrm/af
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest --drop-top-bins --keep-snp-changes"
V="curL10:--min-lr 10 curL20:--min-lr 20 curL50:--min-lr 50 curL100:--min-lr 100 curR01:--min-rho 0.01 curR03:--min-rho 0.03"
for v in curL10 curL20 curL50 curL100 curR01 curR03; do
  case $v in curL*) X="--min-lr ${v#curL}";; curR01) X="--min-rho 0.01";; curR03) X="--min-rho 0.03";; esac
  for O in $(cat kc-ratio-dirs.txt); do echo "$O $v $P $X --link-closest --proto-pooled-h"; done | NT_ALL=1 I1_MAX_LR=30 xargs -P 14 -L 1 bash post_opt.sh
done
echo WR-DONE
export AF1_ROOT=rep/af1-rec
for v in curL10 curL20 curL50 curL100 curR01 curR03; do
  case $v in curL*) X="--min-lr ${v#curL}";; curR01) X="--min-rho 0.01";; curR03) X="--min-rho 0.03";; esac
  bash af1_var.sh ${v}s $P $X > af1rec_${v}s.log 2>&1
  AFREC=afrec-g.json IN_TAG=${v}s I1_MAX_LR=30 I1_OPTS="--groups-all --max-n-mutes 1000" bash af1_li.sh $v $P $X --link-closest --proto-pooled-h > af1rec_li_$v.log 2>&1
done
echo ALLDONE
