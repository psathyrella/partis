#!/bin/bash
# P17, the chosen option on the full grid: masking with a 4-base 3' margin (each read counts from where it starts in V up to 4 bases before its inferred
# V 3' end, no read dropped; 4 = the 99% quantile of how far smith-waterman's V 3' end runs past the true one in simulation, multipliers 0.15-2), with
# the uneven-read filter on the same spans (afrec-s-ev4.json) and the 3+ genes rule: tag m4ev (rule output m4evr). The 192 whole repertoires, af1
# (af1-spans, full size, 2,000 and 500 reads) and the 44 real samples. Compared against the current settings (kcpdhkgilevr / curevr).
cd /tmp/dralph/alrm/af
source ~/work/partis/.venv/bin/activate
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
B=/fh/fast/matsen_e/dralph/partis-germline-inference
WR="$(cat kc-ratio-dirs.txt)"
AF1="$(find $B/af1-spans -name afrec-s.json | xargs -n1 dirname | sort)"
REAL="$(ls -d $B/real2/briney-326780-* $B/real2/gidoni/S* $B/real2/tang/*-naive $B/real2/tang/*-pass)"
{ echo "$WR"; echo "$AF1"; echo "$REAL"; } | SPANS=0,4 xargs -P 20 -I{} bash -c '[ -f {}/afrec-s-ev4.json ] || python checks/even_filter.py {}/afrec-s.json {}/afrec-s-ev4.json' > checks/even_filter_m4.log 2>&1
echo FILTER-DONE
OPT="--spans mask --span-margin 0 --span-margin-3p 4"
export AFREC=afrec-s-ev4.json
{ echo "$WR"; echo "$REAL"; echo "$AF1"; } | xargs -P 20 -I{} bash p17one.sh {} m4ev $OPT
echo FULL-DONE
for N in 2000 500; do echo "$AF1" | SUB=$N xargs -P 20 -I{} bash p17one.sh {} m4ev $OPT; done
echo M4-DONE
