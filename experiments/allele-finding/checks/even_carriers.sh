#!/bin/bash
# after the filter step of run_even.sh: even_carriers.py on simulation (80 full-size whole repertoires) and the real samples
until grep -q FILTER-DONE /tmp/dralph/alrm/af/checks/run_even.log; do sleep 30; done
cd /tmp/dralph/alrm/af/checks
python even_carriers.py simulation even-sim.txt Briney even-briney.txt Gidoni even-gidoni.txt Tang-naive even-tang-naive.txt Tang-other even-tang-other.txt
echo CARRIERS-DONE
