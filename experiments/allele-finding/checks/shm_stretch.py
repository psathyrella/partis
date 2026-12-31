# Are a read's V mutations more often packed into a short stretch than SHM's targeting alone gives? One read per collapse group (groups_all, its
# least mutated read), every read's mutations (no cap). Per read: the most mutations in any W bases in a row. Compared, at the same x, with the same
# read's x mutations redrawn without replacement over the gene's positions, weighted by how often each position is mutated in this sample's reads of
# that gene (positions mutated in more than 30% of the gene's reads are left out of both, as likely allele SNPs). 20 redraws per read.
# shm_stretch.py <label> <afrec-g.json> ...   (one table row per label; several files with one label are pooled)
import sys, json, collections, numpy
W, K = 10, 4  # a stretch: >= K mutations within W bases in a row
XB = [(1, 5), (6, 10), (11, 15), (16, 23), (24, 40)]
rng = numpy.random.default_rng(0)
def densest(ps):
    ps = sorted(ps); best = 0; j = 0
    for i in range(len(ps)):
        while ps[i] - ps[j] >= W: j += 1
        best = max(best, i - j + 1)
    return best
groups = collections.OrderedDict()
a = sys.argv[1:]; cur = None
for t in a:
    if t.endswith('.json'): groups[cur].append(t)
    else: cur = t; groups[cur] = []
print('fraction of reads with >= %d mutations within some %d bases in a row: observed / with the read\'s mutations redrawn over its gene\'s positions (ratio); reads in parentheses' % (K, W))
print('| sample | ' + ' | '.join('x %d-%d' % b for b in XB) + ' |')
for lab, fns in groups.items():
    obs = collections.Counter(); nul = collections.Counter(); nr = collections.Counter()
    for fn in fns:
        rec = json.load(open(fn))
        reads = rec['reads']
        use = [min((u for u in g if u in reads), key=lambda q: (reads[q][1], q)) for g in rec['groups_all'] if any(u in reads for u in g)]
        bygene = collections.defaultdict(list)
        for u in use:
            gene, n, muts = reads[u]
            bygene[gene].append([p for p, _ in muts])
        for gene, rl in bygene.items():
            if len(rl) < 50: continue
            c = collections.Counter(p for ps in rl for p in ps)
            allele = set(p for p, v in c.items() if v > 0.3 * len(rl))
            L = max(max(c) + 1, 1)
            wts = numpy.array([0. if p in allele else c.get(p, 0) for p in range(L)])
            if wts.sum() == 0: continue
            wts = wts / wts.sum(); nz = int((wts > 0).sum())
            for ps in rl:
                ps = [p for p in ps if p not in allele]; x = len(ps)
                b = [i for i, (lo, hi) in enumerate(XB) if lo <= x <= hi]
                if not b or x > nz: continue
                b = b[0]; nr[b] += 1
                obs[b] += densest(ps) >= K
                nul[b] += numpy.mean([densest(rng.choice(L, size=x, replace=False, p=wts)) >= K for _ in range(20)])
    cells = []
    for b in range(len(XB)):
        if nr[b] < 50: cells.append('-'); continue
        o, e = obs[b] / nr[b], nul[b] / nr[b]
        cells.append('%.3f / %.3f (%s) (%d)' % (o, e, '%.1f' % (o / e) if e > 0 else 'inf', nr[b]))
    print('| %s | %s |' % (lab, ' | '.join(cells)))
    sys.stdout.flush()
print('STRETCH-DONE')
