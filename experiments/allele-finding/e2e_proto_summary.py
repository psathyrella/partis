# end-to-end replays: removal, main and prototype (frozen6), missing / spurious summed, by code (main or #500 removal) and multiplier
import json, glob, collections
tot = collections.defaultdict(lambda: [0, 0, 0])
for f in sorted(glob.glob('/tmp/dralph/alrm/af/rep/e2e/*/*/mm-*/seed-*/score.json')):
    d = json.load(open(f)); rel = f.split('/rep/e2e/')[1]
    code, arm, mm = rel.split('/')[:3]
    if 'f6c' not in d: continue
    for k in ['removal', 'main', 'f6c']:
        for key in [(code, 'all', k), (code, mm, k)]:
            t = tot[key]; t[0] += len(d[k]['missing']); t[1] += len(d[k]['spurious']); t[2] += 1
print('%-8s %-8s %-30s %-30s %-30s' % ('removal', 'mm', 'after removal', 'main finding', 'prototype (frozen6)'))
for code in ['main', 'ratio']:
    for mm in ['all', 'mm-0.15', 'mm-0.35', 'mm-1', 'mm-2']:
        if (code, mm, 'main') not in tot: continue
        print('%-8s %-8s %s' % (code, mm, ''.join('%-30s' % ('%d / %d  (%d runs)' % tuple(tot[(code, mm, k)])) for k in ['removal', 'main', 'f6c'])))
