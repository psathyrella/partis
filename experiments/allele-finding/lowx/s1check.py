# stage 1 for given (position, base) of one template, own vs pooled h(x) (current prototype, w <= 50), as the prototype runs it (two-pass pooled)
import sys, numpy
O, T, pbs = sys.argv[1], sys.argv[2], [(int(s[:-1]), s[-1]) for s in sys.argv[3].split(',')]
src = open('/tmp/dralph/alrm/af/levelfree-frozen8.py').read(); defs, main = src.split('\nall_groups = []'); setup = 'all_groups = []' + main.split('\nresult = {')[0]
numpy.set_printoptions(precision=3, suppress=True, linewidth=220)
for pooled in [False, True]:
    g = {}
    sys.argv = ['x', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '23', '--smooth-h', '--consensus-extend', '--max-w', '50'] + (['--pooled-h', '--stage3-null-w0'] if pooled else [])
    exec(defs + '\n' + setup, g)
    reads = g['reads_by_gene'][T]; xmax = max(n for n, _ in reads)
    s1, hx = g['stage1'](reads, xmax, g['glseqs'][T])[:2]
    nk = g['PLOT_STASH'].get('nk') if 'nk' in g['PLOT_STASH'] else None
    print('\n%s: h(x) %s' % ('pooled' if pooled else 'own', hx[:10]))
    for pb in pbs:
        fo = s1.get(pb)
        print('  ', pb, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in fo.items()} if fo else 'not in stage 1 (fewer than --min-count carriers)')
    _, N, _ = g['raw_h'](reads, xmax); nkr = g['raw_h'](reads, xmax)[0]
    for pb in pbs:
        if pb in nkr: print('   n(x)', nkr[pb][0][:10].astype(int), '\n   k(x)', nkr[pb][1][:10].astype(int))
