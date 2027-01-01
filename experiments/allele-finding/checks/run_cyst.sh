#!/bin/bash
# the chosen settings (m4ev: masking with a 4-base 3' margin, the uneven-read filter on the same spans, the 3+ genes rule) plus --drop-past-cyst (drop
# reads whose V span ends before the end of the conserved cysteine codon): tag m4evc (rule output m4evcr). The 192 whole repertoires, af1 (af1-spans, full
# size, 2,000 and 500 reads), the 44 real2 samples and the real3 samples. Compared against m4evr.
cd /tmp/dralph/alrm/af
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 CYST=1 AFREC=afrec-s-ev4.json
B=/fh/fast/matsen_e/dralph/partis-germline-inference
WR="$(cat kc-ratio-dirs.txt)"
AF1="$(find $B/af1-spans -name afrec-s.json | xargs -n1 dirname | sort)"
REAL="$(ls -d $B/real2/briney-326780-* $B/real2/gidoni/S* $B/real2/tang/*-naive $B/real2/tang/*-pass; ls -d $B/real3/*/* | grep -v rodriguez-genomic)"
OPT="--spans mask --span-margin 0 --span-margin-3p 4"
{ echo "$REAL"; echo "$WR"; echo "$AF1"; } | xargs -P 20 -I{} bash p17one.sh {} m4ev $OPT
echo FULL-DONE
for N in 2000 500; do echo "$AF1" | SUB=$N xargs -P 20 -I{} bash p17one.sh {} m4ev $OPT; done
echo CYST-DONE
