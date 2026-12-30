# w (fitted with rho = 0, as SHM-only uses it) at every (position, base) of every template with >= 1000 reads, split by whether a simulated allele has that base there
import json, glob, re, numpy, collections
d = collections.defaultdict(list)
for f in glob.glob('out/*.json'):
    kind = 'af1' if '_af1_' in f else 'whole repertoire'
    mm = re.search(r'mm-([0-9.]+)', f).group(1)
    for T, nr, p, b, is_allele, cnt, w0, w1, rho, lr in json.load(open(f)):
        d[(kind, mm, is_allele)].append(w0)
        d[('all', 'all', is_allele)].append(w0)
print('| runs | multiplier | (position, base) | number | w: median | 99% | 99.9% | largest | at 403 |')
for k in sorted(d, key=lambda k: (k[0] != 'all', k[0], float(k[1]) if k[1] != 'all' else 0, k[2])):
    w = numpy.array(d[k])
    print('| %s | %s | %s | %d | %.1f | %.1f | %.1f | %.1f | %d |' % (k[0], k[1], 'allele has the base' if k[2] else 'no allele', len(w), *numpy.percentile(w, [50, 99, 99.9]), w.max(), (w > 400).sum()))
