# earlier I1 variants (older finder): with the 23-mutation cap (score-i1t / f8i1-t0.1), no cap (score-i1nc / f8i1nc-t0.1), every read (score-i1all / f8i1all-t0.1)
import json, glob, os, collections
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
tot = collections.defaultdict(lambda : [0, 0, 0])
for f in glob.glob(B + '/rep-*/**/score-i1nc.json', recursive=True):
    O = os.path.dirname(f)
    if not os.path.exists(O + '/score-i1t.json'): continue
    kind = O[len(B) + 1:].split('/')[0] + (' #500' if '/ratio/' in O else ' main')
    for i, (sf, k) in enumerate([('score-i1t.json', 'f8i1-t0.1'), ('score-i1nc.json', 'f8i1nc-t0.1'), ('score-i1all.json', 'f8i1all-t0.1')]):
        if not os.path.exists(O + '/' + sf): continue
        j = json.load(open(O + '/' + sf))
        if k not in j: k = [x for x in j if x.startswith('f8i1')][0]
        tot[(kind, i)][0] += len(j[k]['missing']); tot[(kind, i)][1] += len(j[k]['spurious']); tot[(kind, i)][2] += 1
print('| runs | cap 23 | no cap | every read |')
for kind in sorted(set(k for k, _ in tot)):
    print('| %s | %s |' % (kind, ' | '.join('%d / %d (%d)' % tuple(tot[(kind, i)]) for i in range(3))))
