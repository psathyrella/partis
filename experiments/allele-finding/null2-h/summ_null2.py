# background LR with x corrected (each read counted against its closest allele), by the tested allele's reads; and the share of (position, base)
# where an allele has the base that reach LR 30
import json, glob, numpy, collections, re, sys
bins = [(50, 200), (200, 1000), (1000, 10 ** 9)]
bg = collections.defaultdict(list); al = collections.defaultdict(list)
for f in glob.glob('out/*.json'):
    kind = ('af1 ' + re.search(r'af1_(F\d|R\d)', f).group(1) + (' template absent' if 'template-absent' in f else '')) if '_af1_' in f else 'whole repertoires'
    for v, rows in json.load(open(f)).items():
        for key, nr, p, b, is_allele, lr, rho, w0 in rows:
            bn = next(i for i, (lo, hi) in enumerate(bins) if lo <= nr < hi)
            (al if is_allele else bg)[(kind, v, bn)].append(lr)
for kind in sorted(set(k[0] for k in bg)):
    print('\n%s: per million (position, base) with no allele, how many reach LR 10 / LR 30' % kind)
    print('| h(x) | ' + ' | '.join('%s reads' % ('%d-%d' % b if b[1] < 10 ** 9 else '%d+' % b[0]) for b in bins) + ' | allele (p,b) at LR 30, by the same bins |')
    for v in ['own', 'pooled']:
        cells = []
        for bn in range(len(bins)):
            x = numpy.array(bg[(kind, v, bn)])
            cells.append('%d / %d (of %d)' % (1e6 * (x >= 10).mean(), 1e6 * (x >= 30).mean(), len(x)) if len(x) else '-')
        cells.append(', '.join('%.2f (%d)' % ((numpy.array(al[(kind, v, bn)]) >= 30).mean(), len(al[(kind, v, bn)])) if al[(kind, v, bn)] else '-' for bn in range(len(bins))))
        print('| %s | %s |' % (v, ' | '.join(cells)))
