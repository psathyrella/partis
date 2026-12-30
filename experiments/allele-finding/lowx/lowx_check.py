# for spurious new alleles that --pooled-h removed: the template's own h(x) and pooled h(x) at low x, reads at each x, and the allele's carriers at each x
import sys, numpy, json
O, pairs = sys.argv[1], sys.argv[2:]  # pairs: template:pos.base,pos.base
src = open('/tmp/dralph/alrm/af/levelfree-frozen8.py').read().split('\nall_groups = []')[0]
sys.argv = ['x', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '23', '--smooth-h', '--consensus-extend']
exec(src)
rec_reads = load_reads(sorted(rec['reads']))
set_pooled_h(rec_reads)
numpy.set_printoptions(precision=4, suppress=True, linewidth=200)
for pr in pairs:
    T, snps = pr.split(':'); S = [(int(s[:-1]), s[-1]) for s in snps.split(',')]
    rl = rec_reads[T]; xmax = 8
    _, N_all, hx = raw_h(rl, max(n for n, _ in rl))
    ph, pn = pooled_for(len(hx) - 1)
    carr = numpy.zeros(xmax + 1, int)
    for n, m in rl:
        if all(pb in m for pb in S): carr[min(n - len(S), xmax)] += 1
    print('%s %s  template reads %d' % (T, snps, len(rl)))
    print('  x:                 ', numpy.arange(xmax + 1))
    print('  template reads at x', N_all[:xmax + 1].astype(int))
    print('  own h(x)           ', hx[:xmax + 1])
    print('  pooled h(x)        ', ph[:xmax + 1])
    print('  carriers at x      ', carr)
