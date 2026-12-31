#!/usr/bin/env python
# Removal -> finding link, offline: after the new-allele search (frozen7 output), test each allele that removal removed directly, as a candidate new allele of
# each kept template of the same length within --max-snps visible differences: group test on the template's reads with S = the removed allele's bases at
# those positions. Re-add it if rho >= --min-rho and LR >= --min-lr. Writes the new-allele search's output plus the re-added alleles.
# link.py --afrec <> --gl-seqs <> --proto-json <f7c.json> --default-dir <germline dir> --outfname-link <> [levelfree options]
import sys, json, collections
argv = sys.argv[1:]
def pop(name):
    i = argv.index(name); v = argv[i + 1]; del argv[i : i + 2]; return v
outfname, protofname, defdir, rmdir = pop('--outfname-link'), pop('--proto-json'), pop('--default-dir'), pop('--removal-dir')
link_closest = '--link-closest' in argv  # leave out each read that is closer to one of the new-allele search's new alleles than to its template (else: only reads with all of a new allele's SNPs)
if link_closest:
    argv.remove('--link-closest')
proto_pooled_h = '--proto-pooled-h' in argv  # with --pooled-h: use the new-allele search's pooled h(x), from --proto-json
if proto_pooled_h:
    argv.remove('--proto-pooled-h')
sys.argv = [sys.argv[0]] + argv
exec(open('/tmp/dralph/alrm/af/levelfree-frozen8.py').read().split("all_groups = []")[0])
args.link_closest = link_closest
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
default = glutils.read_glfo(defdir, 'igh')['seqs']['v']
kept_seqs = set(glutils.read_glfo(rmdir, 'igh')['seqs']['v'].values())  # the post-removal set
removed = {g: s for g, s in default.items() if s not in kept_seqs}
proto = json.load(open(protofname))
called = set(kept_seqs) | set(na['seq'] for gfo in proto['genes'].values() for na in gfo['new'])
reads_by_gene = load_reads(sample_uids())  # the new-allele search's reads (its --subsample, if set)
if args.pooled_h:
    covers = proto_pooled_h and 'pooled_h' in proto and (args.max_n_mutes or numpy.inf) <= (proto.get('pooled_h_max_n_mutes', 23) or numpy.inf)  # its h(x) is measured only on reads up to its own cap (None: no cap; 23 in every search run before it was recorded)
    if proto_pooled_h and not covers:
        print('  the new-allele search\'s pooled h(x) comes from reads with fewer mutations than these (its --max-n-mutes is lower): measuring it here instead')
    if covers:  # the new-allele search's own pooled h(x) (two passes, reads against their closest allele)
        POOLED_H.update({k : numpy.array(v) for k, v in proto['pooled_h'].items()})
    else:  # one pass, on the reads as assigned
        set_pooled_h(reads_by_gene)
def stage3_w0(S, reads, xmax, s1, hx):  # as stage3, but the null uses each position's SHM-only rate w0 (fitted with rho = 0), and the alt its rate w1 (fitted with rho free)
    Sset = set(S)
    Spos = set(p for p, _ in S)
    xs, ys = [], []
    totals = set(n for n, _ in reads)
    for n, m in reads:
        if unobs(m) & Spos:  # not observed at one of S's positions
            continue
        nS = len(Sset & m)
        if args.drop_top_bins and n - nS + len(Sset) not in totals:  # no read could carry all of S at this x
            continue
        xs.append(min(n - nS, xmax)); ys.append(1. if nS == len(Sset) else 0.)
    n, k = bin_counts(numpy.array(xs, dtype=int), numpy.array(ys, dtype=float), xmax)
    p0, p1 = numpy.ones(xmax + 1), numpy.ones(xmax + 1)
    for pb in S:
        p0 *= 1 - numpy.exp(-s1[pb].get('w0', s1[pb]['w1']) * hx)
        p1 *= 1 - numpy.exp(-s1[pb]['w1'] * hx)
    l0 = nll(p0, n, k)
    q = keep_prob(hx, len(S))
    r = minimize_scalar(lambda rho: nll(rho * q + (1 - rho) * p1, n, k), bounds=(0., 1.), method='bounded')
    return {'rho' : r.x, 'lr' : 2 * (l0 - min(r.fun, l0)), 'n_all' : int(k.sum()), 'n' : n, 'k' : k, 'p0' : p0, 'p1' : r.x * q + (1 - r.x) * p1}
tests = []
best = {}  # removed allele -> accepted test
MIN_CARRY = 10  # reads with all of S
kept_names = glutils.read_glfo(rmdir, 'igh')['seqs']['v']
final_seqs = {g : s for g, s in kept_names.items() if proto['genes'].get(g, {}).get('keep_template', True)}  # the set after the new-allele search: kept templates and new alleles
final_seqs.update({g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps']) : na['seq'] for g, gfo in proto['genes'].items() for na in gfo['new']})
def closer_elsewhere(n, m, tseq, nbrs):  # True if some neighbour allele is strictly closer to the read than its template is
    md, u = dict(m), unobs(m)
    for D in nbrs:  # D: the (position, base) where the neighbour differs from the template
        delta = 0  # read's distance to the neighbour minus its distance to the template
        for p, a in D:
            if p in u:
                continue
            b = md.get(p, tseq[p])
            delta += 1 if b == tseq[p] else -1 if b == a else 0
        if delta < 0:
            return True
    return False
for T in sorted(reads_by_gene):
    tseq = glseqs[T]
    ex = rec['counts'].get(T, {}).get('n_bases_to_exclude', {'5p' : 0, '3p' : 0})
    lo, hi = ex['5p'] or 0, len(tseq) - (ex['3p'] or 0)
    if args.link_closest:
        # reads closer to another allele of the set after the new-allele search (a new allele of T or of another template, or another kept template; same
        # length, within --max-snps) than to T are left out (ties stay with T). Otherwise the reads of a nearby allele, e.g. a new allele's reads in
        # which SHM changed one of its SNPs back, become carriers of a removed allele that has the rest of its SNPs
        nbrs = []
        for A, aseq in final_seqs.items():
            if len(aseq) != len(tseq) or aseq == tseq:
                continue
            D = [(p, aseq[p]) for p in range(lo, hi) if aseq[p] != tseq[p]]
            if 0 < len(D) <= args.max_snps:
                nbrs.append(D)
        reads = [(n, m) for n, m in reads_by_gene[T] if not closer_elsewhere(n, m, tseq, nbrs)]
    else:  # reads with all of a new allele of T's SNPs are left out
        nas = [frozenset(map(tuple, na['snps'])) for na in proto['genes'].get(T, {}).get('new', [])]
        reads = [(n, m) for n, m in reads_by_gene[T] if not any(na <= m for na in nas)]
    if len(reads) < 10:
        continue
    cands = {}
    for R, rseq in sorted(removed.items()):
        if len(rseq) != len(tseq) or rseq in called:
            continue
        D = [p for p in range(lo, hi) if rseq[p] != tseq[p]]
        if 0 < len(D) <= args.max_snps:
            cands[R] = [(p, rseq[p]) for p in D]
    # greedy: test every candidate on the reads not yet explained, accept the best passing one, move the reads with all of its S to it, repeat
    while len(cands) > 0 and len(reads) >= 10:
        xmax = max(n for n, _ in reads)
        s1, hx = stage1(reads, xmax, tseq=tseq)
        res = {}
        for R, S in cands.items():
            for pb in S:
                if pb not in s1:
                    s1[pb] = {'w1' : 1e-4, 'w0' : 1e-4, 'c1' : 1.}
            s3 = stage3_w0(S, reads, xmax, s1, hx)
            res[R] = s3
            tests.append({'T' : T, 'R' : R, 'n_snps' : len(S), 'rho' : s3['rho'], 'lr' : s3['lr'], 'n_all' : s3['n_all'], 'n_reads' : len(reads)})
        ok = [R for R, s3 in res.items() if s3['rho'] >= args.min_rho and s3['lr'] >= args.min_lr and s3['n_all'] >= MIN_CARRY]
        R = max(ok, key=lambda r: res[r]['lr']) if len(ok) > 0 else None
        if args.plotdir is not None:  # the accepted candidate, and the three others with the largest LR that some read carries all of
            for Rp in [R] * (R is not None) + [q for q in sorted(res, key=lambda q: -res[q]['lr']) if q != R and res[q]['n_all'] > 0][:3]:
                s3, S = res[Rp], cands[Rp]
                why = ('RE-ADDED: rho >= %.2f, LR >= %.0f, >= %d reads with all its bases' % (args.min_rho, args.min_lr, MIN_CARRY)) if Rp == R else \
                      ('not re-added: ' + ('rho %.3f < %.2f' % (s3['rho'], args.min_rho) if s3['rho'] < args.min_rho else 'LR %.1f < %.0f' % (s3['lr'], args.min_lr) if s3['lr'] < args.min_lr else '%d < %d reads with all its bases' % (s3['n_all'], MIN_CARRY) if s3['n_all'] < MIN_CARRY else 'another candidate had a larger LR'))
                protoplots.fit_plot(args.plotdir, 'link/' + protoplots.sanitize(T), Rp, 'link: ' + T,
                                    'link: removed allele %s as a new allele of kept %s (%d of %d reads have all %d of its bases)' % (Rp, T, s3['n_all'], len(reads), len(S)),
                                    s3['n'], s3['k'], s3['p0'], s3['p1'],
                                    ['bases: %s' % ' '.join('%d%s' % pb for pb in S), 'rho  %.3f  (min %.2f)' % (s3['rho'], args.min_rho), 'LR   %.1f  (min %.0f)' % (s3['lr'], args.min_lr), 'reads with all its bases: %d (min %d)' % (s3['n_all'], MIN_CARRY)],
                                    why, 'fraction of reads with $\\bf{all}$ of %s\'s bases' % Rp, 'link: removed allele %s tested against kept %s' % (Rp, T),
                                    null_label='SHM only: each position at its w fitted with rho = 0', alt_label='share rho from %s, plus SHM at each position\'s w fitted with rho free (a separate fit)' % Rp)
        if R is None:
            break
        best[R] = dict(T=T, S=cands[R], rho=res[R]['rho'], lr=res[R]['lr'], n_reads=len(reads))
        Sset = frozenset(cands[R])
        reads = [(n, m) for n, m in reads if not Sset <= m]
        del cands[R]
for R, t in best.items():
    gfo = proto['genes'].setdefault(t['T'], {'n_reads' : t['n_reads'], 'keep_template' : True, 'new' : []})
    gfo['new'].append({'template' : t['T'], 'snps' : t['S'], 'seq' : removed[R], 'rho' : t['rho'], 'lr' : t['lr'], 'relinked' : R})
proto['link_tests'] = tests
json.dump(proto, open(outfname, 'w'), default=lambda o: o.item() if hasattr(o, 'item') else str(o))
print('%d removed alleles, %d tests, %d re-added' % (len(removed), len(tests), len(best)))
if args.plotdir is not None:
    protoplots.write_index(args.plotdir, 'link: removed alleles tested as new alleles of kept templates', 'For each kept template, the accepted removed allele and the three others with the largest LR, each round. Templates with a re-added allele come first. Run: %s' % ' '.join(sys.argv[1:]),
                          summaries={'link: ' + t['T'] : (1, 're-added: ' + ', '.join(R for R, t2 in best.items() if t2['T'] == t['T'])) for t in best.values()})
