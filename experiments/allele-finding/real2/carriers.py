# for the prototype's new alleles called in only one Briney replicate: their carriers (reads of the template with all of the allele's bases), how many
# clone-collapse groups they fall in, and how much they share apart from the allele's bases (median Jaccard of their other mutations, over carrier pairs)
# against random pairs of the template's reads: carriers from one clone that the collapse split share most of their other mutations
import sys, json, os, collections, random, itertools, numpy
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
key = lambda s: s[:-12]
dkeys = set(key(s) for s in default.values())
dirs = sys.argv[1:]
cnt = collections.Counter(); calls = []
for O in dirs:
    pr = json.load(open(O + '/f8i1-cur-t0.1.json'))
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            if key(na['seq']) in dkeys: continue
            cnt[key(na['seq'])] += 1; calls.append((O, g, [tuple(x) for x in na['snps']], key(na['seq'])))
def jac(a, b): return len(a & b) / max(1, len(a | b))
random.seed(1)
out = []
recs = {}
for O, g, S, k in calls:
    if O not in recs:
        rec = json.load(open(O + '/afrec-g.json'))
        grp = {u: i for i, gr in enumerate(rec['groups_all']) for u in gr}
        recs[O] = (rec, grp)
    rec, grp = recs[O]
    reads = [(u, set(map(tuple, m))) for u, (gg, n, m) in rec['reads'].items() if gg == g and n <= 23]
    Ss = set(S)
    car = [(u, m - Ss) for u, m in reads if Ss <= m]
    if len(car) < 2: continue
    pairs = list(itertools.combinations(range(len(car)), 2)); random.shuffle(pairs)
    jc = numpy.median([jac(car[i][1], car[j][1]) for i, j in pairs[:500]])
    allr = [m for _, m in reads]
    jr = numpy.median([jac(*random.sample(allr, 2)) for _ in range(500)])
    ngr = len(set(grp.get(u, u) for u, _ in car))
    out.append((cnt[k] == 1, len(S), len(car), ngr, jc, jr, g, os.path.basename(O)[-1]))
for lab, sel in [('in 1 replicate', True), ('in 2+ replicates', False)]:
    rr = [r for r in out if r[0] == sel]
    print('%s: %d calls; carriers median %d, in median %d collapse groups; other-mutation overlap of carrier pairs median %.2f, of random template read pairs %.2f' % (
        lab, len(rr), numpy.median([r[2] for r in rr]), numpy.median([r[3] for r in rr]), numpy.median([r[4] for r in rr]), numpy.median([r[5] for r in rr])))
    print('   by SNPs: ' + '; '.join('%s SNPs: overlap %.2f (%d calls)' % (lab2, numpy.median([r[4] for r in rr if f(r[1])]), sum(f(r[1]) for r in rr)) for lab2, f in [('1-2', lambda n: n <= 2), ('3-5', lambda n: 3 <= n <= 5), ('6+', lambda n: n >= 6)] if any(f(r[1]) for r in rr)))
