# print the per-x bins (reads with x other mutations, of which carrying b at p) for given (gene, pos, base) in a sample: pbbins.py <afrec> gene:pos:base ...
import sys, json, collections, numpy
rec = json.load(open(sys.argv[1])); chosen = set(rec['chosen'])
for spec in sys.argv[2:]:
    gene, pos, base = spec.split(':'); pos = int(pos)
    n, k = collections.Counter(), collections.Counter()
    for uid, (g, nm, muts) in rec['reads'].items():
        if g != gene or uid not in chosen or nm > 23: continue
        carries = [pos, base] in muts
        x = nm - (1 if carries else 0)
        n[x] += 1; k[x] += carries
    print('%s  x:      %s' % (spec, ' '.join('%5d' % x for x in range(16))))
    print('%s  reads:  %s' % (' ' * len(spec), ' '.join('%5d' % n[x] for x in range(16))))
    print('%s  frac:   %s' % (' ' * len(spec), ' '.join('%5.3f' % (k[x] / float(n[x])) if n[x] else '    -' for x in range(16))))
