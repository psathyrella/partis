# end-to-end runs (--gls-gen, 6 novel alleles at 1, 1, 2, 3, 4, 6 SNPs, removal + finding): harness evaluator results, main vs #500, after removal and final
from __future__ import print_function
import yaml, glob, collections, os
E = '/fh/fast/matsen_e/dralph/partis-germline-inference/runs/e2e'
rows = collections.defaultdict(dict)
for f in sorted(glob.glob(E + '/*/*/mm-*/seed-*/partis/performance-final.yaml')):
    code, arm, mm, seed = f.replace(E + '/', '').split('/')[:4]
    fin = yaml.safe_load(open(f))
    rm = yaml.safe_load(open(f.replace('performance-final', 'performance-allele-removal'))) if os.path.exists(f.replace('performance-final', 'performance-allele-removal')) else None
    rows[(arm, mm, seed)][code] = (rm, fin)
print('%-36s %-34s %-34s' % ('', 'main: removal / final', '#500: removal / final'))
print('%-36s %-34s %-34s' % ('arm  mm  seed  (n sim alleles)', 'missing,spurious / missing,spurious', 'missing,spurious / missing,spurious'))
tot = {c : [0, 0, 0, 0, 0] for c in ['main', 'ratio']}
for key in sorted(rows, key=lambda k: (k[0], float(k[1].replace('mm-', '')), k[2])):
    strs = []
    nsim = None
    for c in ['main', 'ratio']:
        if c not in rows[key]:
            strs.append('%-34s' % '-'); continue
        rm, fin = rows[key][c]
        nsim = fin['n-sim']
        r = '%d,%d' % (rm['n-missing-exact'], rm['n-spurious-exact']) if rm else '-'
        strs.append('%-34s' % ('%s / %d,%d' % (r, fin['n-missing-exact'], fin['n-spurious-exact'])))
        if 'main' in rows[key] and 'ratio' in rows[key]:
            t = tot[c]; t[0] += rm['n-missing-exact'] if rm else 0; t[1] += rm['n-spurious-exact'] if rm else 0; t[2] += fin['n-missing-exact']; t[3] += fin['n-spurious-exact']; t[4] += 1
    print('%-36s %s' % ('%s %s %s (%s)' % (key[0], key[1], key[2], nsim), ''.join(strs)))
for c in tot:
    print('%s total over %d paired runs: removal %d missing, %d spurious; final %d missing, %d spurious' % (c, tot[c][4], tot[c][0], tot[c][1], tot[c][2], tot[c][3]))
