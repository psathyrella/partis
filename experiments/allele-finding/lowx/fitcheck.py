# stage 3 and template test for one template and one group, with the template's own h(x) and with pooled h(x): reads, carriers and both curves at each x
import sys, numpy, json
O, T, snps = sys.argv[1], sys.argv[2], sys.argv[3]
S = [(int(s[:-1]), s[-1]) for s in snps.split(',')]
src = open('/tmp/dralph/alrm/af/levelfree-frozen8.py').read().split('\nall_groups = []')[0]
numpy.set_printoptions(precision=3, suppress=True, linewidth=220)
for pooled in [False, True]:
    sys.argv = ['x', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '23', '--smooth-h', '--consensus-extend', '--stage3-null-w0', '--plotdir', '/tmp/dralph/alrm/af/lowx/junk'] + (['--pooled-h'] if pooled else [])
    exec(src)
    rbg = load_reads(sorted(rec['reads']))
    if pooled: set_pooled_h(rbg)
    reads = rbg[T]; xmax = max(n for n, _ in reads)
    s1, hx = stage1(reads, xmax, glseqs[T])[:2]
    s3 = stage3(S, reads, xmax, s1, hx)
    tt = template_test(set(S), reads, xmax, hx)
    print('\n%s h(x): %s' % ('pooled' if pooled else 'own', hx[:12]))
    for pb in S: print('  stage 1 %s: w0 %.1f w1 %.1f rho %.3f lr %.1f' % (pb, s1[pb]['w0'], s1[pb]['w1'], s1[pb]['rho'], s1[pb]['lr']))
    for name, r in [('stage 3', s3), ('template test', tt)]:
        print('  %s: rho %.3f LR %.1f' % (name, r['rho'], r['lr']))
        print('     reads  ', r['n'][:12].astype(int)); print('     k      ', r['k'][:12].astype(int)); print('     SHM only', r['p0'][:12]); print('     with rho', r['p1'][:12])
