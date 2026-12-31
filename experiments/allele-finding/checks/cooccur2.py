# co-mutation, done right: at each exact x, the fraction of reads with all of a group's bases against the product of each base's own fraction at
# that same x; summed over reads in ranges of x (expected = sum over reads of the product at the read's own x), so no averaging over x inside a bin
import json, numpy, collections
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/'
for rel, T, S in [('rep-base10-vsearch-rec/ratio/sample/briney-326780-1/mm-2/seed-1', 'IGHV3-33*06', '8A.38C.91A.233A.262T.284T'),
                  ('rep-base10-vsearch-rec/ratio/sample/briney-326780-1/mm-2/seed-1', 'IGHV3-33*06', '38C.91A'),
                  ('rep-base10-vsearch-rec/ratio/sample/briney-326780-1/mm-1/seed-1', 'IGHV3-33*06', '8A.38C.91A.233A.262T.284T')]:
    rec = json.load(open(B + rel + '/afrec-g.json'))
    Sset = [(int(x[:-1]), x[-1]) for x in S.split('.')]
    reads = [(n, set(map(tuple, m))) for g, n, m in rec['reads'].values() if g == T]
    byx = collections.defaultdict(list)
    for n, m in reads:
        byx[n - sum(pb in m for pb in Sset)].append(m)  # x: mutations outside the group
    # each base's own fraction at x must use the same x definition per position (mutations outside that position): use reads binned by x outside the group, as the group test does
    print('%s %s+%s: %d reads' % (rel.split('sample/')[1], T, S, len(reads)))
    print('  x range   reads   observed with all   expected (independent at each x)   observed / expected')
    for lo in range(0, 80, 10):
        obs = exp = nr = 0
        for x in range(lo, lo + 10):
            ms = byx.get(x, [])
            if not ms: continue
            fr = [numpy.mean([pb in m for m in ms]) for pb in Sset]
            obs += sum(all(pb in m for pb in Sset) for m in ms); exp += len(ms) * numpy.prod(fr); nr += len(ms)
        if nr >= 30:
            print('  %2d-%-2d %8d %14d %22.1f %22s' % (lo, lo + 9, nr, obs, exp, '%.2f' % (obs / exp) if exp > 0 else '-'))
