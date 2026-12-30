# sum missing / spurious over e2e runs, by removal and multiplier: after removal, main's finding, frozen7, frozen7 + link
import json, glob, collections
tot = collections.defaultdict(lambda: [0, 0])
for f in glob.glob('/tmp/dralph/alrm/af/rep/e2e/*/*/mm-*/seed-*/score-link.json'):
    d = json.load(open(f))
    rm = f.split('/e2e/')[1].split('/')[0]; mm = f.split('/mm-')[1].split('/')[0]
    for k in ['removal', 'main', 'f7c', 'f7link']:
        for key in [(rm, mm, k), (rm, 'all', k)]:
            tot[key][0] += len(d[k]['missing']); tot[key][1] += len(d[k]['spurious'])
print('%-6s %-5s %-14s %-14s %-14s %-14s' % ('removal', 'mult', 'after removal', "main's finding", 'frozen7', 'frozen7 + link'))
for rm in ['main', 'ratio']:
    for mm in ['all', '0.15', '0.35', '1', '2']:
        print('%-7s %-5s %s' % (rm if rm == 'main' else '#500', mm, '  '.join('%-12s' % ('%d / %d' % tuple(tot[(rm, mm, k)])) for k in ['removal', 'main', 'f7c', 'f7link'])))
