# how mutated are the carriers of the prototype's multi-SNP calls on the Briney replicates? median mutations outside the block (x) of carriers against all of
# the template's reads (cap 23), and the share of carriers with x <= 3, for calls in 1 replicate and in 2+
import sys, json, os, collections, numpy
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
key = lambda s: s[:-12]; dkeys = set(key(s) for s in default.values())
cnt = collections.Counter(); calls = []
for O in sys.argv[1:]:
    pr = json.load(open(O + '/f8i1-cur-t0.1.json'))
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            if key(na['seq']) in dkeys: continue
            cnt[key(na['seq'])] += 1; calls.append((O, g, [tuple(x) for x in na['snps']], key(na['seq'])))
res = collections.defaultdict(list); recs = {}
for O, g, S, k in calls:
    if O not in recs: recs[O] = json.load(open(O + '/afrec-g.json'))
    rec = recs[O]; Ss = set(S)
    reads = [(n, set(map(tuple, m))) for gg, n, m in rec['reads'].values() if gg == g and n <= 23]
    cx = [n - len(S) for n, m in reads if Ss <= m]; ax = [n for n, m in reads]
    if not cx: continue
    grp = ('1 rep' if cnt[k] == 1 else '2+ reps') + (', 1-2 SNPs' if len(S) <= 2 else ', 3+ SNPs')
    res[grp].append((numpy.median(cx), numpy.median(ax), numpy.mean(numpy.array(cx) <= 3), numpy.mean(numpy.array(ax) <= 3)))
for grp in sorted(res):
    a = numpy.array(res[grp])
    print('%-20s %3d calls: carriers median x %.0f (template reads %.0f); carriers with x <= 3: %.2f (template reads %.2f)' % (grp, len(a), numpy.median(a[:, 0]), numpy.median(a[:, 1]), numpy.median(a[:, 2]), numpy.median(a[:, 3])))
