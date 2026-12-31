# alleles whose fate the neighbour test's LR condition changes (removed now, kept with it), with their tests; and the alleles --allele-shm changes once the LR condition is in
import json, sys, collections
dirs = open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt').read().split()
def sc(O, t):
    d = json.load(open('%s/score-%s.json' % (O, t)))
    k = [k for k in d if k.startswith('f8i1-')][0]
    return set(d[k]['missing']), set(d[k]['spurious'])
def mm(O): return O.split('/mm-')[1].split('/')[0]
def kind(O): return O.split('inference/')[1].split('/')[0]
T = sys.argv[1]
rows = []
for O in dirs:
    d = json.load(open('%s/f8i1-%s.json' % (O, T)))
    m0, s0 = sc(O, T); m1, s1 = sc(O, T + 'lr')
    for X, r in d['i1_results'].items():
        old = any(t['rho_up'] < 0.1 for t in r['tests']); new = any(t['rho_up'] < 0.1 and t['lr'] < 30 for t in r['tests'])
        if old and not new:
            fate = 'present' if X in m0 - m1 else 'absent' if X in s1 - s0 else '?'
            t = min([t for t in r['tests'] if t['rho_up'] < 0.1], key=lambda t: t['lr'])
            rows.append((fate, mm(O), kind(O), X, t['N'], t['n_snps'], t['n_all'], t['rho'], t['rho_up'], t['lr']))
print('%d alleles the LR condition keeps: %s' % (len(rows), dict(collections.Counter(r[0] for r in rows))))
print('by multiplier:', {f: dict(collections.Counter(r[1] for r in rows if r[0] == f)) for f in ['present', 'absent']})
import numpy
for f in ['present', 'absent']:
    rr = [r for r in rows if r[0] == f]
    print(f, 'median reads %d, median rho %.3f, median LR %.0f, median SNPs %.0f' % (numpy.median([r[6] for r in rr]), numpy.median([r[7] for r in rr]), numpy.median([r[9] for r in rr]), numpy.median([r[5] for r in rr])))
    print('  LR quartiles', numpy.percentile([r[9] for r in rr], [25, 50, 75]).round(0), ' rho quartiles', numpy.percentile([r[7] for r in rr], [25, 50, 75]).round(3))
for r in sorted(rows, key=lambda r: (r[0], -r[9]))[:12] + sorted([r for r in rows if r[0] == 'absent'], key=lambda r: -r[9])[:8]:
    print('  %-7s mm-%-4s %-26s %-38s vs %-34s snps %d reads %5d rho %.3f up %.3f LR %6.0f' % r)
