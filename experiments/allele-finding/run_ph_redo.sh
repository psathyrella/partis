#!/bin/bash
# rerun the 54 af1-rec kcxcph full-size runs that crashed while levelfree-frozen8.py was being edited (af1_var.sh / af1_li.sh skip finished outputs)
cd /tmp/dralph/alrm/af
P="--keep-clone-reads --stage3-null-w0 --pooled-h --max-w 50 --min-lr-candidate 3 --cross-closest"
export AF1_ROOT=rep/af1-rec
bash af1_var.sh kcxcph $P > af1rec_kcxcph-redo.log 2>&1
bash af1_li.sh kcxcph $P --link-closest --proto-pooled-h > af1rec_li_kcxcph-redo.log 2>&1
echo ALLDONE
