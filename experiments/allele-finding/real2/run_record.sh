#!/bin/bash
cd /tmp/dralph/alrm/af/real2
printf '%s\n' 1 2 3 4 5 6 | xargs -P 3 -I{} bash record.sh {}
echo RECORD-DONE
