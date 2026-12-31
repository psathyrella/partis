#!/usr/bin/env python
# the neighbour test (called I1 before 2026-12-30), second version: test every allele that removal kept for presence, after the new-allele search and the link.
# For each kept allele X with reads, and each other allele N in the final set (kept, new, or re-added by the link) of the same length within --max-snps
# visible differences: pool the reads assigned to X and to N's template, express every read relative to N's sequence, and test X's bases at the
# positions where X and N differ as a new allele of N (group test, null rates fitted with rho = 0, as in link.py). X stays if some test passes, or if it
# has no testable neighbour. Writes the input json plus 'i1_remove': i1v2.py --afrec <> --gl-seqs <> --proto-json <> --removal-dir <> --outfname-i1 <> [levelfree options]
import sys, json, collections
argv = sys.argv[1:]
def pop(name):
    i = argv.index(name); v = argv[i + 1]; del argv[i : i + 2]; return v
outfname, protofname, rmdir = pop('--outfname-i1'), pop('--proto-json'), pop('--removal-dir')
proto_pooled_h = '--proto-pooled-h' in argv  # with --pooled-h: use the new-allele search's pooled h(x), from --proto-json
if proto_pooled_h:
    argv.remove('--proto-pooled-h')
min_reads = int(pop('--i1-min-reads')) if '--i1-min-reads' in argv else 10  # a kept allele needs this many reads (after clone collapse, <= --max-n-mutes) to be tested
sys.argv = [sys.argv[0]] + argv
exec(open('/tmp/dralph/alrm/af/levelfree-frozen8.py').read().split("all_groups = []")[0])
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
kept = glutils.read_glfo(rmdir, 'igh')['seqs']['v']  # the post-removal set
proto = json.load(open(protofname))
final = {}  # name -> (seq, template whose reads it has)
for g, s in kept.items():
    if g in proto['genes'] and not proto['genes'][g]['keep_template']:
        continue
    final[g] = (s, g)
for g, gfo in proto['genes'].items():
    for na in gfo['new']:
        final[na.get('relinked', g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps']))] = (na['seq'], g)
reads_by_gene = collections.defaultdict(list)  # gene -> [(read's base at each observed mutated position, positions where it isn't observed, its mutations there)]
all_reads = load_reads(sample_uids())  # the new-allele search's reads (its --subsample, if set)
if args.pooled_h:
    covers = proto_pooled_h and 'pooled_h' in proto and (args.max_n_mutes or numpy.inf) <= (proto.get('pooled_h_max_n_mutes', 23) or numpy.inf)  # its h(x) is measured only on reads up to its own cap (None: no cap; 23 in every search run before it was recorded)
    if proto_pooled_h and not covers:
        print('  the new-allele search\'s pooled h(x) comes from reads with fewer mutations than these (its --max-n-mutes is lower): measuring it here instead')
    if covers:  # the new-allele search's own pooled h(x) (two passes, reads against their closest allele), passed on by the link
        POOLED_H.update({k : numpy.array(v) for k, v in proto['pooled_h'].items()})
    else:  # one pass, on the reads as assigned
        set_pooled_h(all_reads)
for gene, rl in all_reads.items():
    reads_by_gene[gene] = [(dict(m), unobs(m), n - len(m)) for n, m in rl]
def window(g):
    ex = rec['counts'].get(g, {}).get('n_bases_to_exclude', {'5p' : 0, '3p' : 0})
    return ex['5p'] or 0, len(glseqs[g]) - (ex['3p'] or 0)
def relative(mdict, gseq, rseq, lo, hi, D):  # a read's mutations relative to rseq, over [lo, hi): its own mutations, plus positions where its gene differs from rseq
    md, u, _ = mdict
    out = set()
    for p in (set(p for p in md if lo <= p < hi) | D) - u:
        b = md.get(p, gseq[p])
        if b != rseq[p]:
            out.add((p, b))
    return Read(out, u)
remove, results = [], {}
for X in sorted(g for g in final if g in kept and len(reads_by_gene[g]) >= min_reads):
    xseq = final[X][0]
    tests = []
    for N, (nseq, ntemplate) in final.items():
        if N == X or len(nseq) != len(xseq) or ntemplate not in glseqs or X not in glseqs:
            continue
        lo = max(window(X)[0], window(ntemplate)[0]); hi = min(window(X)[1], window(ntemplate)[1])
        D = [p for p in range(lo, hi) if xseq[p] != nseq[p]]
        if not 0 < len(D) <= args.max_snps:
            continue
        Dset = set(D) | set(p for p in range(lo, hi) if glseqs[ntemplate][p] != nseq[p])
        pooled = []
        for g in set([X, ntemplate]):
            for md in reads_by_gene[g]:
                m = relative(md, glseqs[g], nseq, lo, hi, Dset)
                pooled.append((len(m) + md[2], m))  # md[2]: mutations at positions where the read isn't observed
        if args.max_n_mutes is not None:
            pooled = [(n, m) for n, m in pooled if n <= args.max_n_mutes]
        if len(pooled) < 10:
            continue
        xmax = max(n for n, _ in pooled)
        s1, hx = stage1(pooled, xmax, tseq=nseq)
        S = [(p, xseq[p]) for p in D]
        for pb in S:
            if pb not in s1:
                s1[pb] = {'w1' : 1e-4, 'w0' : 1e-4, 'c1' : 1.}
        Sset = set(S); xs, ys = [], []
        totals = set(n for n, _ in pooled)
        for n, m in pooled:
            if unobs(m) & set(D):  # not observed at one of the positions where X and N differ
                continue
            nS = len(Sset & m)
            if args.drop_top_bins and n - nS + len(Sset) not in totals:  # no read could carry all of X's bases at this x
                continue
            xs.append(min(n - nS, xmax)); ys.append(1. if nS == len(Sset) else 0.)
        nb, kb = bin_counts(numpy.array(xs, dtype=int), numpy.array(ys, dtype=float), xmax)
        p0, p1 = numpy.ones(xmax + 1), numpy.ones(xmax + 1)
        for pb in S:
            p0 *= 1 - numpy.exp(-s1[pb].get('w0', s1[pb]['w1']) * hx)
            p1 *= 1 - numpy.exp(-s1[pb]['w1'] * hx)
        l0 = nll(p0, nb, kb)
        q = keep_prob(hx, len(S))
        r = minimize_scalar(lambda rho: nll(rho * q + (1 - rho) * p1, nb, kb), bounds=(0., 1.), method='bounded')
        rho, lr = r.x, 2 * (l0 - min(r.fun, l0))
        # 95% upper bound on rho (profile likelihood, 2 * delta nll = 3.84): X's reads are explained by N's if it's below --min-rho
        lbest = min(r.fun, l0)
        rgrid = numpy.linspace(rho, 1., 400)
        above = [rr for rr in rgrid if 2 * (nll(rr * q + (1 - rr) * p1, nb, kb) - lbest) > 3.84]
        rho_up = above[0] if len(above) > 0 else 1.
        if args.plotdir is not None and (rho_up < 0.3 or rho_up < args.min_rho):  # tests near or below the bound
            protoplots.fit_plot(args.plotdir, 'i1/' + protoplots.sanitize(X), 'vs-' + N, 'neighbour test: ' + X,
                                'neighbour test: kept %s against %s (%d pooled reads of %s and %s\'s template; %d have all of %s\'s %d bases)' % (X, N, len(pooled), X, N, int(kb.sum()), X, len(S)),
                                nb, kb, p0, rho * q + (1 - rho) * p1,
                                ['bases of %s: %s' % (X, ' '.join('%d%s' % pb for pb in S)), 'rho  %.3f' % rho, '95%% upper bound on rho  %.3f' % rho_up, 'b = %.2f' % args.min_rho],
                                ('%s EXPLAINED by %s: upper bound %.3f < b' % (X, N, rho_up)) if rho_up < args.min_rho else ('not explained by %s: upper bound %.3f >= b' % (N, rho_up)),
                                'fraction of pooled reads with $\\bf{all}$ of %s\'s bases' % X, 'neighbour test: kept %s tested against %s' % (X, N),
                                null_label='%s\'s reads with SHM only (no %s), each position at its w fitted with rho = 0' % (N, X), alt_label='share rho from %s, plus SHM at each position\'s w fitted with rho free (a separate fit)' % X)
            rg = numpy.linspace(0., 1., 401)
            protoplots.profile_plot(args.plotdir, 'i1/' + protoplots.sanitize(X), 'vs-' + N + '-profile', 'neighbour test: ' + X, 'neighbour test: kept %s against %s: profile likelihood of rho' % (X, N),
                                    rg, [nll(rr * q + (1 - rr) * p1, nb, kb) - lbest for rr in rg], rho, rho_up, args.min_rho, 'neighbour test: %s against %s, profile likelihood of rho' % (X, N))
        tests.append({'N' : N, 'n_snps' : len(D), 'rho' : rho, 'rho_up' : float(rho_up), 'lr' : lr, 'n_all' : int(kb.sum()), 'n_pooled' : len(pooled),
                      'explained' : bool(rho_up < args.min_rho)})
    present = not any(t['explained'] for t in tests)  # removed only if some neighbour confidently explains its reads; too few reads to tell means it stays
    results[X] = {'tests' : tests, 'present' : present}
    if not present:
        remove.append(X)
proto['i1_remove'] = remove
proto['i1_results'] = results
json.dump(proto, open(outfname, 'w'), default=lambda o: o.item() if hasattr(o, 'item') else str(o))
print('%d kept alleles tested, %d removed: %s' % (len(results), len(remove), ' '.join(remove)))
if args.plotdir is not None:
    protoplots.write_index(args.plotdir, 'neighbour test: kept alleles tested against their neighbours', 'For each kept allele, each neighbour within %d SNPs whose 95%% upper bound on rho is below 0.3: the fit, and the profile likelihood of rho, with b = %.2f. Alleles the neighbour test removed come first. Run: %s' % (args.max_snps, args.min_rho, ' '.join(sys.argv[1:])),
                          summaries={'neighbour test: ' + X : (int(not r['present']), ('REMOVED' if not r['present'] else 'kept') + '; lowest upper bound %.3f' % min([t['rho_up'] for t in r['tests']] or [1.])) for X, r in results.items()})
