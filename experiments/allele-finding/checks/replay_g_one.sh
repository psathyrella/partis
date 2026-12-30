#!/bin/bash
# replay_g.sh on one -vsearch-rec run, to check that afrec-g.json's 'groups', 'reads' and 'chosen' match the existing afrec.json
B=/fh/fast/matsen_e/dralph/partis-germline-inference
O=$B/rep-base10-vsearch-rec/ratio/sample/tang-AG391/mm-2/seed-1
R=$B/runs/base10/sample/tang-AG391/mm-2/seed-1
bash /tmp/dralph/alrm/af/replay_g.sh $R $O
python3 -c "
import json
a, b = json.load(open('$O/afrec.json')), json.load(open('$O/afrec-g.json'))
print('groups same:', sorted(map(sorted, a['groups'])) == sorted(map(sorted, b['groups'])), ' reads same:', a['reads'] == b['reads'], ' chosen same:', sorted(a['chosen']) == sorted(b['chosen']), ' calls same:', a['calls'] == b['calls'])
ga = set(u for g in b['groups_all'] for u in g)
print('groups_all: %d groups, %d reads of %d' % (len(b['groups_all']), len(ga), len(b['reads'])))"
