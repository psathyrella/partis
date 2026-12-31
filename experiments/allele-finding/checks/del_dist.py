# V 5' and 3' deletion lengths in a sample's smith-waterman annotations (partis/sw-cache-*.yaml), as main's allele finding sees them: the fraction of
# reads with each deletion longer than 0, 5, 10, 20, 40 bases, and the spread over genes (with 100+ reads) of the 99% quantile (main's exclusion).
# del_dist.py <label> <dir> ...
import sys, glob, collections, numpy
sys.path.insert(0, '/tmp/dralph/wt-ratio-rec')
from partis import utils
K = [0, 5, 10, 20, 40]
print('| sample | side | reads | fraction longer than %s | genes | 99%% quantile over genes: median, 90th pct, max |' % ', '.join(str(k) for k in K))
print('|---|---|---|---|---|---|')
args = sys.argv[1:]
for lab, d in zip(args[::2], args[1::2]):
    f = (glob.glob(d + '/partis/sw-cache-*.yaml') or glob.glob(d + '/partis/sw-cache.yaml'))
    if not f: print('| %s | no sw cache |' % lab); continue
    _, alist, _ = utils.read_yaml_output(f[0])
    for side in ['5p', '3p']:
        dels = [l['v_%s_del' % side] for l in alist]
        bygene = collections.defaultdict(list)
        for l in alist: bygene[l['v_gene']].append(l['v_%s_del' % side])
        q = [numpy.quantile(v, 0.99, method='higher') for v in bygene.values() if len(v) >= 100]
        print('| %s | %s | %d | %s | %d | %d, %d, %d |' % (lab, side, len(dels), ' '.join('%.4f' % numpy.mean(numpy.array(dels) > k) for k in K), len(q), numpy.median(q), numpy.quantile(q, 0.9), max(q)))
    sys.stdout.flush()
