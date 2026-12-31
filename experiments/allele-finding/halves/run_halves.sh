#!/bin/bash
# the 80 full-size development whole-repertoire runs, each split into two halves (half_one.sh), clonal first
cd /tmp/dralph/alrm/af
{ grep -v -- '-rec-n' kc-ratio-dirs.txt | grep rep-clonal; grep -v -- '-rec-n' kc-ratio-dirs.txt | grep -v rep-clonal; } | xargs -P 6 -L 1 bash halves/half_one.sh
echo HALVES-DONE
