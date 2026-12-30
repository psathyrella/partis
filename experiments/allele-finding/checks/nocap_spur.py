# af1-rec, full size: spurious alleles the prototype calls on every read (kcxcga: groups_all, --max-n-mutes 1000) but not with the 23-mutation cap
# (kcxc), with the call's rho, LR, SNPs, and how many of its carriers have > 23 mutations
import json, glob, os, collections
rows = []
for f in sorted(glob.glob('/tmp/dralph/alrm/af/rep/af1-rec/**/score-kcxcga.json', recursive=True)):
    O = os.path.dirname(f)
    a = json.load(open(O + '/score-kcxc.json'))['f8-sm-kcxc']; b = json.load(open(f))['f8-sm-kcxcga']
    new = set(b['spurious']) - set(a['spurious'])
    if not new: continue
    p = json.load(open(O + '/f8-sm-kcxcga.json'))
    rec = json.load(open(O + '/afrec-g.json'))
    for g, gfo in p['genes'].items():
        for na in gfo['new']:
            name = g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps'])
            if name not in new: continue
            S = set(map(tuple, na['snps']))
            car = [n for u, (gene, n, m) in rec['reads'].items() if gene == g and S <= set(map(tuple, m))]
            rows.append((O.split('af1-rec/')[1], name, na['rho'], na['lr'], len(car), sum(n > 23 for n in car), sorted(car)[len(car) // 2] if car else -1, gfo['n_reads']))
for r in rows:
    print('%-45s %-40s rho %.3f LR %6.0f carriers %4d (> 23 mutations: %4d, median mutations %d) template reads %d' % r)
print(len(rows), 'calls;', collections.Counter(r[0].split('/')[0] for r in rows))
