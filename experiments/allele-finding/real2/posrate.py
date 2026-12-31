# per-sample read artifacts at fixed V positions: among reads with at most 3 V mutations (little SHM), the fraction mutated at each position, pooled over
# all genes; prints the positions where this sample is far above the median sample. posrate.py <dir> ...
import sys, json, os, collections, numpy
L = 300
rates = {}
for O in sys.argv[1:]:
    rec = json.load(open(O + '/afrec-g.json'))
    cnt = numpy.zeros(L); n = 0
    for g, nm, m in rec['reads'].values():
        if nm > 3: continue
        n += 1
        for p, b in m:
            if p < L: cnt[p] += 1
    rates[os.path.basename(O)] = cnt / max(n, 1)
M = numpy.median(numpy.array(list(rates.values())), axis=0)
for s, r in rates.items():
    top = sorted(range(L), key=lambda p: -(r[p] - M[p]))[:6]
    print('%-18s low-SHM reads mutated at a position, top excess over the median sample: %s' % (s, '  '.join('%d: %.3f (median %.3f)' % (p, r[p], M[p]) for p in top)))
