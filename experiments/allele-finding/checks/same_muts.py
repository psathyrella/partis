# the most common exact sets of V mutations (gene, mutations) among one read per collapse group (as checks/shm_scan.py uses), reads with >= 2 mutations,
# and whether the prototype calls a new allele with those SNPs. same_muts.py <dir> ...   (each dir with afrec-g.json and f8i1-cur-t0.1.json)
import sys, json, collections
for O in sys.argv[1:]:
    rec = json.load(open(O + '/afrec-g.json')); reads = rec['reads']
    use = [min((u for u in g if u in reads), key=lambda q: (reads[q][1], q)) for g in rec['groups_all'] if any(u in reads for u in g)]
    pr = json.load(open(O + '/f8i1-cur-t0.1.json'))
    called = set((na['template'], frozenset(tuple(s) for s in na['snps'])) for gfo in pr['genes'].values() for na in gfo['new'])
    ngene = collections.Counter(reads[u][0] for u in use)
    c = collections.Counter((reads[u][0], frozenset(tuple(m) for m in reads[u][2])) for u in use if len(reads[u][2]) >= 2)
    for (g, ms), k in c.most_common(3):
        print('%-32s %-14s %4d of %5d reads: %-30s called: %s' % (O.split('/')[-1], g, k, ngene[g], ' '.join('%d%s' % m for m in sorted(ms)), (g, ms) in called))
