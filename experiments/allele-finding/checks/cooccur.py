# are a group's bases mutated together more often than independent positions would give? On one template, without the 23-mutation cap: at each x
# (bins of 5), the fraction of reads with all of the group's bases, against the product of each base's own fraction at that x (independence given x)
import sys, json, numpy
sys.path.insert(0, '/tmp/dralph/wt-af')
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/'
for rel, T, S in [('rep-base10-vsearch-rec/ratio/sample/briney-326780-1/mm-2/seed-1', 'IGHV3-33*06', '8A.38C.91A.233A.262T.284T'),
                  ('rep-base10-vsearch-rec/ratio/sample/briney-326780-1/mm-2/seed-1', 'IGHV3-33*06', '38C.91A'),
                  ('rep-base10-vsearch-rec/ratio/sample/briney-326780-1/mm-1/seed-1', 'IGHV3-33*06', '8A.38C.91A.233A.262T.284T')]:
    rec = json.load(open(B + rel + '/afrec-g.json'))
    Sset = [(int(x[:-1]), x[-1]) for x in S.split('.')]
    reads = [(n, set(map(tuple, m))) for g, n, m in rec['reads'].values() if g == T]
    print('%s %s+%s: %d reads' % (rel.split('sample/')[1], T, S, len(reads)))
    print('  x (other mutations)   reads   all of them: observed   product of each one\'s fraction   observed / product')
    for lo in range(0, 80, 10):
        sel = [(n, m) for n, m in reads if lo <= n - sum(pb in m for pb in Sset) < lo + 10]
        if len(sel) < 30: continue
        obs = numpy.mean([all(pb in m for pb in Sset) for n, m in sel])
        prod = numpy.prod([numpy.mean([pb in m for n, m in sel]) for pb in Sset])
        print('  %2d-%-2d %16d %18.4f %25.5f %18s' % (lo, lo + 9, len(sel), obs, prod, '%.1f' % (obs / prod) if prod > 0 else '-'))
