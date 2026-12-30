#!/bin/bash
# rescore every replay dir under rep/<sub> that has an afrec.json: rescore_all.sh <sub> <run dir prefix>
SUB=$1; PRE=$2
find /tmp/dralph/alrm/af/rep/$SUB -name afrec.json | sed 's|/afrec.json||' | sort | while read O; do echo "$PRE/${O#/tmp/dralph/alrm/af/rep/$SUB/} $O"; done | xargs -P 4 -L 1 bash /tmp/dralph/alrm/af/rescore.sh
echo RESCOREDONE $SUB
