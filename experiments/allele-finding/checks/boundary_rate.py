# P17: are bases close to the ends of a read's V span (its 5' start, or V's 3' end in the read) mutated more often than the same positions in reads where
# they lie well inside the span? From afrec-s.json 'spans' (gene, start, end, mutations, ambiguous positions). For each gene with 100+ reads, leaving out
# positions mutated in more than 30% of its reads (new-allele SNPs): the reference rate at position p is the mutated fraction among reads in which p is at
# least R bases from both span ends. For each distance k (0 = the first or last base of the span) the ratio is (mutations at distance k from that end) /
# (the sum of the reference rates at those positions), pooled over reads and genes. 1 = no extra mutations near the ends.
# boundary_rate.py <label> <afrec-s.json> ... ; writes <label>s and ratios as json to stdout's last line
import sys, os, json, collections, numpy
R = int(os.environ.get("R", 20)); K = int(os.environ.get('K', 20))  # $K: the largest distance + 1
args = sys.argv[1:]
res = {}
for lab, fn in zip(args[::2], args[1::2]):
    rec = json.load(open(fn))
    bygene = collections.defaultdict(list)
    for u, (g, s, e, muts, amb) in rec['spans'].items(): bygene[g].append((s, e, set(p for p, _ in muts), set(amb)))
    obs = {side : numpy.zeros(K) for side in '53'}; exp = {side : numpy.zeros(K) for side in '53'}; nread = {side : numpy.zeros(K) for side in '53'}
    for g, rl in bygene.items():
        if len(rl) < 100: continue
        L = max(e for _, e, _, _ in rl)
        M = numpy.zeros((len(rl), L), bool); C = numpy.zeros((len(rl), L), bool); S = numpy.array([s for s, _, _, _ in rl]); E = numpy.array([e for _, e, _, _ in rl])
        for i, (s, e, mp, amb) in enumerate(rl):
            C[i, s:e] = True
            for p in amb: C[i, p] = False
            for p in mp:
                if p < L: M[i, p] = True
        frac = M.sum(0) / numpy.maximum(C.sum(0), 1)
        good = frac <= 0.3
        pos = numpy.arange(L)
        inner = C & (pos[None, :] >= S[:, None] + R) & (pos[None, :] < E[:, None] - R)
        ni = inner.sum(0); ref = numpy.where(ni >= 20, (M & inner).sum(0) / numpy.maximum(ni, 1), numpy.nan)
        for side in '53':
            for k in range(K):
                P = S + k if side == '5' else E - 1 - k
                ok = (P >= 0) & (P < L)
                idx = numpy.nonzero(ok)[0]; pp = P[idx]
                keep = C[idx, pp] & good[pp] & ~numpy.isnan(ref[pp])
                idx, pp = idx[keep], pp[keep]
                obs[side][k] += M[idx, pp].sum(); exp[side][k] += ref[pp].sum(); nread[side][k] += len(idx)
    res[lab] = {side : {'ratio' : list(obs[side] / numpy.maximum(exp[side], 1e-9)), 'obs' : list(obs[side]), 'exp' : list(exp[side]), 'n' : list(nread[side])} for side in '53'}
    for side in '53':
        print('%-14s %s  ratio by distance 0..%d: %s   (reads counted at k=0: %d)' % (lab, "5'" if side == '5' else "3'", K - 1, ' '.join('%.2f' % x for x in res[lab][side]['ratio']), nread[side][0]))
    sys.stdout.flush()
print(json.dumps(res))
