#!/usr/bin/env python
# I1 prototype: test every kept allele T for presence. For each kept neighbour N of the same length and cysteine position within --max-snps
# differences, pool T's and N's reads, express them relative to N, and test D = T's bases at their differing positions as a new allele from N
# (stage 3 of levelfree: a constant share at every level of other mutations). T is present if some neighbour's test passes, or if it has no
# testable neighbour. Writes the list of alleles to remove: i1_check.py --afrec <> --gl-seqs <> --outfname <> [levelfree options]
import sys, json, collections, itertools
argv = sys.argv[1:]
def pop(name, default=None):
    if name in argv:
        i = argv.index(name); v = argv[i + 1]; del argv[i : i + 2]; return v
    return default
outfname = pop('--outfname-i1')
sys.argv = [sys.argv[0]] + argv
exec(open('/tmp/dralph/alrm/af/levelfree-frozen7.py').read().split("all_groups = []")[0])
rec = json.load(open(args.afrec)); glseqs = json.load(open(args.gl_seqs)); chosen = set(rec['chosen'])
reads_by_gene = collections.defaultdict(list)
for u, (g, n, m) in rec['reads'].items():
    if (not args.only_chosen or u in chosen) and (args.max_n_mutes is None or n <= args.max_n_mutes):
        reads_by_gene[g].append((n, frozenset((p, b) for p, b in m)))
genes = [g for g in reads_by_gene if g in glseqs and len(reads_by_gene[g]) >= 10]
def window(g):
    ex = rec['counts'].get(g, {}).get('n_bases_to_exclude', {'5p' : 0, '3p' : 0})
    return ex['5p'] or 0, len(glseqs[g]) - (ex['3p'] or 0)
def relative_to_N(m, T, N, D):  # a read's mutations (relative to T) re-expressed relative to N, over the positions D where T and N differ
    out = set(pb for pb in m if pb[0] not in D)
    mpos = {p : b for p, b in m}
    for p in D:
        b = mpos.get(p, T[p])  # the read's base at p
        if b != N[p]:
            out.add((p, b))
    return frozenset(out)
results = {}
for T in genes:
    tests = []
    for N in genes:
        if N == T or len(glseqs[N]) != len(glseqs[T]):
            continue
        lo = max(window(T)[0], window(N)[0]); hi = min(window(T)[1], window(N)[1])
        D = [p for p in range(lo, hi) if glseqs[T][p] != glseqs[N][p]]
        if not 0 < len(D) <= args.max_snps:
            continue
        pooled = [(len(relative_to_N(m, glseqs[T], glseqs[N], set(D))), relative_to_N(m, glseqs[T], glseqs[N], set(D))) for g in [T, N] for n, m in reads_by_gene[g]]
        pooled = [(n, m) for n, m in pooled if args.max_n_mutes is None or n <= args.max_n_mutes]
        xmax = max(n for n, _ in pooled)
        s1, hx = stage1(pooled, xmax, tseq=glseqs[N])
        S = [(p, glseqs[T][p]) for p in D]
        for pb in S:  # positions where nobody carries T's base have no stage-1 fit; give them a tiny rate
            if pb not in s1:
                s1[pb] = {'w1' : 1e-4, 'c1' : 1.}
        s3 = stage3(S, pooled, xmax, s1, hx)
        tests.append({'N' : N, 'n_snps' : len(D), 'rho' : s3['rho'], 'lr' : s3['lr'], 'n_T' : len(reads_by_gene[T]), 'n_N' : len(reads_by_gene[N]),
                      'present' : bool(s3['rho'] >= args.min_rho and s3['lr'] >= args.min_lr)})
    results[T] = {'tests' : tests, 'present' : len(tests) == 0 or any(t['present'] for t in tests)}
    if args.debug:
        print('%-28s %5d reads  %s  %s' % (T, len(reads_by_gene[T]), 'present' if results[T]['present'] else 'ABSENT', '  '.join('%s(%d snps, rho %.3f, lr %.0f)' % (t['N'], t['n_snps'], t['rho'], t['lr']) for t in tests)))
json.dump({'remove' : sorted(T for T, r in results.items() if not r['present']), 'results' : results}, open(outfname, 'w'), default=float)
