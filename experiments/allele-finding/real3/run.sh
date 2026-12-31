#!/bin/bash
# the new real samples (real3/), each once its afrec-s.json exists: the chosen settings (m4ev: masking with a 4-base 3' margin, the uneven-read filter on
# the same spans, the 3+ genes rule) and the current settings' way of leaving out V's ends (q99ev: main's 99% quantile exclusion, the uneven-read filter on
# main's reads, the 3+ genes rule)
cd /tmp/dralph/alrm/af
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
B=/fh/fast/matsen_e/dralph/partis-germline-inference
L=/tmp/dralph/alrm/af/real3/locks; mkdir -p $L
one() { O=$1
  [ -f $O/afrec-s-ev4.json ] || SPANS=0,4 python checks/even_filter.py $O/afrec-s.json $O/afrec-s-ev4.json > $O/even-filter-ev4.log 2>&1
  [ -f $O/afrec-s-even.json ] || python checks/even_filter.py $O/afrec-s.json $O/afrec-s-even.json > $O/even-filter.log 2>&1
  AFREC=afrec-s-ev4.json bash p17one.sh $O m4ev --spans mask --span-margin 0 --span-margin-3p 4
  AFREC=afrec-s-even.json bash p17one.sh $O q99ev --spans quantile --span-quantile 0.99; }
export -f one
until grep -q QUEUED real3/queue.log; do sleep 60; done
while true; do
  all=$(ls -d $B/real3/*/*/ | grep -v rodriguez-genomic | sed 's|/$||')
  todo=$(for d in $all; do [ -f $d/afrec-s.json ] && mkdir $L/$(echo $d | md5sum | cut -c1-12) 2>/dev/null && echo $d; done)
  [ -n "$todo" ] && echo "$todo" | xargs -P 8 -I{} bash -c 'one {}'
  nleft=$(for d in $all; do [ -f $d/afrec-s.json ] || echo x; done | wc -l)
  [ $nleft = 0 ] && [ -z "$todo" ] && break
  sleep 120
done
echo REAL3-DONE
