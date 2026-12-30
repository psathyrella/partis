# where a re-recording (afrec-g.json) differs from the existing one (afrec.json): rec_diff.py <dir> ...
import json, sys
for O in sys.argv[1:]:
    a, b = json.load(open(O + '/afrec.json')), json.load(open(O + '/afrec-g.json'))
    ga, gb = set(map(lambda g: tuple(sorted(g)), a['groups'])), set(map(lambda g: tuple(sorted(g)), b['groups']))
    ra, rb = a['reads'], b['reads']
    dr = [u for u in set(ra) | set(rb) if ra.get(u) != rb.get(u)]
    print(O.split('inference/')[1])
    print('  reads: %d vs %d, %d differ; groups: %d vs %d, %d only old, %d only new; chosen %d vs %d; calls same %s' % (len(ra), len(rb), len(dr), len(ga), len(gb), len(ga - gb), len(gb - ga), len(a['chosen']), len(b['chosen']), a['calls'] == b['calls']))
    for u in dr[:3]:
        print('   ', u, ra.get(u), '|', rb.get(u))
    if ga != gb:
        oa = sorted(ga - gb, key=len)[-1:]; ob = sorted(gb - ga, key=len)[-1:]
        print('    largest old-only group %d reads, largest new-only %d' % (len(oa[0]) if oa else 0, len(ob[0]) if ob else 0))
