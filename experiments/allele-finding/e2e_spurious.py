#!/usr/bin/env python
# classify the prototype's (frozen6) spurious alleles in the end-to-end replays: e2e_spurious.py [variant]
#  - kept by removal: an absent default-set allele that removal kept (not a new allele call)
#  - near a missing allele: within 2 differences of a simulated allele that the final set lacks (a wrong version of a real allele)
#  - template + SHM: the closest simulated allele is the template itself, which is present (an offset at a hot spot or a misfit)
#  - other: anything else (e.g. reads of a different present gene)
from __future__ import print_function
import sys, json, glob, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
var = sys.argv[1] if len(sys.argv) > 1 else 'f6c'
def hd(a, b):
    n = min(len(a), len(b)) - 12
    return sum(x != y for x, y in zip(a[:n], b[:n])) if abs(len(a) - len(b)) <= 12 else 999
tot = collections.Counter(); bymm = collections.defaultdict(collections.Counter)
examples = collections.defaultdict(list)
for f in sorted(glob.glob('/tmp/dralph/alrm/af/rep/e2e/*/*/mm-*/seed-*/score.json')):
    d = json.load(open(f))
    if var not in d:
        continue
    O = f.replace('/score.json', ''); mm = f.split('/mm-')[1].split('/')[0]
    sim = glutils.read_glfo(d['run'] + '/germlines/simulation', 'igh')['seqs']['v']
    glseqs = json.load(open(O + '/glseqs.json'))
    pr = json.load(open(O + '/%s.json' % var))
    calls = {}
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            calls[g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps'])] = (g, na)
    missing = set(d[var]['missing'])
    for name in d[var]['spurious']:
        if name not in calls:
            c = 'kept by removal'
        else:
            g, na = calls[name]
            near_missing = [s for s in missing if hd(sim[s], na['seq']) <= 2]
            closest = min(sim, key=lambda s: hd(sim[s], na['seq']))
            if near_missing:
                c = 'near a missing allele'
            elif g in sim and closest == g:
                c = 'template + SHM'
            else:
                c = 'other'
            if len(examples[c]) < 4:
                examples[c].append('%s (rho %.2f, closest sim %s at %d)' % (name, na['rho'], closest, hd(sim[closest], na['seq'])))
        tot[c] += 1; bymm[mm][c] += 1
print('%s spurious, by kind (all runs): %s' % (var, ', '.join('%s %d' % kv for kv in tot.most_common())))
for mm in sorted(bymm, key=float):
    print('   mm %s: %s' % (mm, ', '.join('%s %d' % kv for kv in bymm[mm].most_common())))
for c, ex in examples.items():
    print('   e.g. %s: %s' % (c, '; '.join(ex)))
