# background LR: stage 1 LR at (position, base) where no simulated allele has that base, by template size, for each variant; and, for contrast,
# the share of (position, base) where an allele has that base that reach LR 30
import json, glob, numpy, collections
bins = [(50, 200), (200, 1000), (1000, 10 ** 9)]
bg = collections.defaultdict(list); al = collections.defaultdict(list)
for f in glob.glob('out/*.json'):
    kind = 'af1' if '_af1_' in f else 'whole'
    for v, rows in json.load(open(f)).items():
        for T, nr, p, b, is_allele, lr, rho, w0 in rows:
            bn = next(i for i, (lo, hi) in enumerate(bins) if lo <= nr < hi)
            (al if is_allele else bg)[(kind, v, bn)].append(lr)
for kind in ['whole', 'af1']:
    print('\n%s: background LR (no allele has the base): per million (position, base), how many reach LR 10 / LR 30' % kind)
    print('| variant | ' + ' | '.join('template %s reads' % ('%d-%d' % b if b[1] < 10 ** 9 else '%d+' % b[0]) for b in bins) + ' |')
    for v in ['own', 'own-wl', 'pooled', 'pooled-wl']:
        cells = []
        for bn in range(len(bins)):
            x = numpy.array(bg[(kind, v, bn)])
            cells.append('%d / %d (of %d)' % (1e6 * (x >= 10).mean(), 1e6 * (x >= 30).mean(), len(x)) if len(x) else '-')
        print('| %s | %s |' % (v, ' | '.join(cells)))
    print('%s: share of (position, base) where an allele has the base that reach LR 30' % kind)
    for v in ['own', 'own-wl', 'pooled', 'pooled-wl']:
        print('| %s | %s |' % (v, ' | '.join('%.2f (of %d)' % ((numpy.array(al[(kind, v, bn)]) >= 30).mean(), len(al[(kind, v, bn)])) if al[(kind, v, bn)] else '-' for bn in range(len(bins)))))
