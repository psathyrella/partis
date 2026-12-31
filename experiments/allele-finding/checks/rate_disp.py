# Do hot spots co-occur more than independent at a fixed x, and does a per-read rate factor g ~ Gamma(k, k) (mean 1) explain it?
# rate_disp.py <afrec-g.json> <glseqs.json> [gene]: reads as the uncapped new-allele search sees them (--keep-clone-reads --groups-all, no cap).
# For each template with >= 300 reads and each x with >= 40 reads: Q = the 8 (position, base) pairs with the highest carrier fraction at x - 1 and x + 1
# together (chosen away from x, so their fraction at x isn't selected high), leaving out any pair with fraction >= 0.5 (alleles). At x:
#   observed pairs = reads carrying both p and q, summed over pairs in Q; expected = sum over pairs of n f_p f_q (independent at x).
#   observed 4-sets / expected the same for every 4 of Q, to compare with the pairs' ratio under the gamma model.
# Model: s_p(g) = 1 - exp(-a_p g), with a_p = k (exp(-log(1 - f_p) / k) - 1) so that E_g[s_p] = f_p; ratio(set) = E_g[prod s_p] / prod f_p.
import sys, json, numpy, itertools, collections
from scipy.special import roots_genlaguerre, gammaln
afrec, glseqs = sys.argv[1], sys.argv[2]
only = sys.argv[3] if len(sys.argv) > 3 else None
sys.argv = ['x', '--afrec', afrec, '--gl-seqs', glseqs, '--keep-clone-reads', '--groups-all']
g = {'__name__' : 'lf'}
exec(open('/tmp/dralph/alrm/af/levelfree-frozen8.py').read().split("all_groups = []")[0], g)
rbg = g['load_reads']()
def gamma_expect(fs, k, nq=48):  # E_g[prod_p (1 - exp(-a_p g))], g ~ Gamma(k, k)
    t, w = roots_genlaguerre(nq, k - 1)  # integrates t^(k-1) e^-t f(t)
    w = numpy.exp(numpy.log(w) - gammaln(k))
    a = k * (numpy.exp(-numpy.log(1 - numpy.array(fs)) / k) - 1)
    gg = t / k
    return float(numpy.sum(w * numpy.prod(1 - numpy.exp(-numpy.outer(a, gg)), axis=0)))
rows = []
DIST = collections.defaultdict(lambda: [0., 0.])
for gene, rl in sorted(rbg.items()):
    if only and gene != only or len(rl) < 300: continue
    byx = collections.defaultdict(list)
    for n, m in rl:
        byx[n].append(m)  # x here = the read's mutation count; carriers of p have x - 1 others, close enough for a dependence check
    for x in sorted(byx):
        ms = byx[x]
        if len(ms) < 40 or x < 2: continue
        nb = byx.get(x - 1, []) + byx.get(x + 1, [])
        if len(nb) < 40: continue
        cnt = collections.Counter(pb for m in nb for pb in m)
        cand = [pb for pb, c in cnt.most_common(40) if c / len(nb) < 0.5][:8]
        f = {pb : numpy.mean([pb in m for m in ms]) for pb in cand}
        cand = [pb for pb in cand if 0 < f[pb] < 0.5]
        if len(cand) < 4: continue
        o2 = e2 = 0.; m2 = []
        for p, q in itertools.combinations(cand, 2):
            obs_reads = [m for m in ms if p[0] not in g['unobs'](m) and q[0] not in g['unobs'](m)]
            o2 += sum(p in m and q in m for m in obs_reads); e2 += len(obs_reads) * f[p] * f[q]; m2.append((f[p], f[q], len(obs_reads)))
        o4 = e4 = 0.; m4 = []
        for S in itertools.combinations(cand, 4):
            obs_reads = [m for m in ms if not (set(s[0] for s in S) & g['unobs'](m))]
            o4 += sum(all(s in m for s in S) for m in obs_reads); e4 += len(obs_reads) * numpy.prod([f[s] for s in S]); m4.append(([f[s] for s in S], len(obs_reads)))
        rows.append((gene, x, len(ms), o2, e2, m2, o4, e4, m4))
        for p, q in itertools.combinations(cand, 2):  # by distance between the two positions
            obs_reads = [m for m in ms if p[0] not in g['unobs'](m) and q[0] not in g['unobs'](m)]
            d = abs(p[0] - q[0]); key = 'same position' if d == 0 else ('1-5 apart' if d <= 5 else ('6-20 apart' if d <= 20 else '> 20 apart'))
            DIST[(key, x >= 24)][0] += sum(p in m and q in m for m in obs_reads); DIST[(key, x >= 24)][1] += len(obs_reads) * f[p] * f[q]
print('%d (template, x) cells' % len(rows))
def model_ratio(m2, m4, k):
    e2m = sum(nr * gamma_expect([a, b], k) for a, b, nr in m2); e4m = sum(nr * gamma_expect(fs, k) for fs, nr in m4)
    return e2m, e4m
print('x range   cells   reads   pairs obs/indep   4-sets obs/indep   gamma k fitted to pairs   4-sets predicted at that k')
for lo, hi in [(2, 8), (9, 15), (16, 23), (24, 35), (36, 60)]:
    rr = [r for r in rows if lo <= r[1] <= hi]
    if not rr: continue
    O2, E2, O4, E4 = sum(r[3] for r in rr), sum(r[4] for r in rr), sum(r[6] for r in rr), sum(r[7] for r in rr)
    m2 = [t for r in rr for t in r[5]]; m4 = [t for r in rr for t in r[8]]
    best = None
    for k in [0.5, 1, 2, 3, 5, 8, 12, 20, 40, 100, 1000]:
        e2m, e4m = model_ratio(m2, m4, k)
        d = abs(numpy.log(O2 / e2m)) if O2 > 0 else 1e9
        if best is None or d < best[0]: best = (d, k, e4m)
    print('%2d-%-2d %8d %8d %12.2f %18.2f %20s %22.2f' % (lo, hi, len(rr), sum(r[2] for r in rr), O2 / E2, O4 / E4 if E4 > 0 else float('nan'), best[1], best[2] / E4 if E4 > 0 else float('nan')))
print('pairs by distance (obs / indep, summed over cells):')
for (key, hi), (o, e) in sorted(DIST.items()):
    print('  %-14s x %s: %6.0f / %7.1f = %.2f' % (key, '>= 24' if hi else '< 24', o, e, o / e if e > 0 else float('nan')))
