# are the prototype's multi-SNP calls on real data blocks borrowed from another gene? For each new allele with >= 3 SNPs: the default-set allele
# (other than the template's) that has the most of its SNP bases at those positions, and the fraction it has
import sys, json, os, collections, numpy
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
key = lambda s: s[:-12]; dkeys = set(key(s) for s in default.values())
calls = []; cnt = collections.Counter()
for O in sys.argv[1:]:
    pr = json.load(open(O + '/f8i1-cur-t0.1.json'))
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            if key(na['seq']) in dkeys: continue
            cnt[key(na['seq'])] += 1; calls.append((g, [tuple(x) for x in na['snps']], key(na['seq'])))
rows = []
for g, S, k in calls:
    if len(S) < 3: continue
    best = max(((sum(1 for p, b in S if p < len(s) and s[p] == b) / len(S), n) for n, s in default.items() if n.split('*')[0] != g.split('*')[0]), key=lambda x: x[0])
    rows.append((len(S), best[0], best[1], g, cnt[k]))
f = [r[1] for r in rows]
print('%d calls with >= 3 SNPs; another gene has all their bases in %d, >= 75%% in %d' % (len(rows), sum(x == 1 for x in f), sum(x >= .75 for x in f)))
for lab, sel in [('in 1 replicate', lambda c: c == 1), ('in 2+', lambda c: c >= 2)]:
    rr = [r for r in rows if sel(r[4])]
    print('  %s: %d calls, another gene has all bases in %d, >= 75%% in %d' % (lab, len(rr), sum(r[1] == 1 for r in rr), sum(r[1] >= .75 for r in rr)))
print('genes they borrow from, all bases:', collections.Counter(r[2].split('*')[0] for r in rows if r[1] == 1).most_common(12))
