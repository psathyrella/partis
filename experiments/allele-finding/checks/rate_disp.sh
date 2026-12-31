#!/bin/bash
source ~/work/partis/.venv/bin/activate
cd /tmp/dralph/alrm/af
for G in IGHV4-39_01 IGHV1-69_01 IGHV3-23_01; do for S in 1 2 3; do
  A=rep/af1-rec/F6/$G/mm-2/seed-$S; echo "== $A"; python -W ignore checks/rate_disp.py $A/afrec-g.json $A/glseqs.json 2>&1 | tail -14
done; done
echo RATE-DISP-DONE
