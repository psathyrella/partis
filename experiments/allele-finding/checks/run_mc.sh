#!/bin/bash
# a minimum number of carriers for an inferred allele (--min-carriers N: reads in the group test with all of its bases, at most one per collapse group),
# N = 10, 20, 30, on top of m4evc (masking with a 4-base 3' margin, uneven-read filter, 3+ genes rule, --drop-past-cyst): tags m4evmc<N>c (rule output
# m4evmc<N>cr). The 192 whole repertoires, af1 (full size, 2,000 and 500 reads), the real2 and real3 samples. Compared against m4evcr.
cd /tmp/dralph/alrm/af
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CYST=1 AFREC=afrec-s-ev4.json
B=/fh/fast/matsen_e/dralph/partis-germline-inference
WR="$(cat kc-ratio-dirs.txt)"
AF1="$(find $B/af1-spans -name afrec-s.json | xargs -n1 dirname | sort)"
REAL="$(ls -d $B/real2/briney-326780-* $B/real2/gidoni/S* $B/real2/tang/*-naive $B/real2/tang/*-pass; ls -d $B/real3/*/* | grep -v rodriguez-genomic)"
for N in 10 20 30; do
  OPT="--spans mask --span-margin 0 --span-margin-3p 4 --min-carriers $N"
  { echo "$WR"; echo "$REAL"; echo "$AF1"; } | xargs -P 24 -I{} bash p17one.sh {} m4evmc$N $OPT
  for S in 2000 500; do echo "$AF1" | SUB=$S xargs -P 24 -I{} bash p17one.sh {} m4evmc$N $OPT; done
  echo "N$N-DONE"
done
echo MC-DONE
