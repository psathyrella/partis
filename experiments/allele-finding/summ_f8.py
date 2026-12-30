# frozen8 variants: af1 runs with >= 1 missing / >= 1 spurious (only af1 runs, as in the 253-run table), and e2e alleles summed, by removal and multiplier
import json, glob, collections
V = ['f8-v0', 'f8-sm', 'f8-fb3', 'f8-smfb3', 'f8-smfb3rf', 'f8-smrf']
af = collections.defaultdict(lambda: [0, 0]); n_af = 0
for f in glob.glob('/tmp/dralph/alrm/af/rep/af1/**/score-f8.json', recursive=True):
    try: d = json.load(open(f))
    except Exception: continue
    s0 = json.load(open(f.replace('score-f8', 'score')))
    if not all(v in d for v in V): continue
    n_af += 1
    for v in V + ['main', 'f7c']:
        src = d if v in d else s0
        if v not in src: continue
        af[v][0] += len(src[v]['missing']) > 0; af[v][1] += len(src[v]['spurious']) > 0
print('single-gene runs (%d): runs with >= 1 missing / >= 1 spurious' % n_af)
for v in ['main', 'f7c'] + V: print('   %-12s %d / %d' % (v, af[v][0], af[v][1]))
e2e = collections.defaultdict(lambda: [0, 0])
for f in glob.glob('/tmp/dralph/alrm/af/rep/e2e/*/*/mm-*/seed-*/score-f8.json'):
    try: d = json.load(open(f))
    except Exception: continue
    rm = f.split('/e2e/')[1].split('/')[0]; mm = f.split('/mm-')[1].split('/')[0]
    for v in V:
        if v not in d: continue
        for key in [(rm, mm, v), (rm, 'all', v)]:
            e2e[key][0] += len(d[v]['missing']); e2e[key][1] += len(d[v]['spurious'])
print('whole-repertoire runs: missing / spurious summed (24 runs per removal)')
print('%-6s %-5s %s' % ('removal', 'mult', '  '.join('%-11s' % v.replace('f8-', '') for v in V)))
for rm in ['main', 'ratio']:
    for mm in ['all', '0.15', '0.35', '1', '2']:
        print('%-7s %-5s %s' % (rm if rm == 'main' else '#500', mm, '  '.join('%-11s' % ('%d / %d' % tuple(e2e[(rm, mm, v)])) for v in V)))
