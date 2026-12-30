# whole repertoires: spurious new alleles from the prototype without the 23-mutation cap (kcxcgawc) that the capped one (kcxc) doesn't call:
# by multiplier and kind, number of SNPs, rho, LR, and round (depth 0 = round 1)
import json, re, collections
c = collections.Counter(); rows = []
for O in [l.strip() for l in open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt')]:
    a = set(json.load(open(O + '/score-kcxc.json'))['f8-sm-kcxc']['spurious']); b = json.load(open(O + '/score-kcxcgawc.json'))['f8-sm-kcxcgawc']['spurious']
    new = set(b) - a
    if not new: continue
    p = json.load(open(O + '/f8-sm-kcxcgawc.json'))
    depth = {(g['template'].split('|')[0], tuple(map(tuple, g['snps']))) : g['depth'] for g in p['groups']}
    mm = re.search(r'/mm-([\d.]+)/', O).group(1); kind = ('clonal ' if 'clonal' in O else 'singleton ') + ('real-set' if 'base10' in O else 'generated-set')
    for g, gfo in p['genes'].items():
        for na in gfo['new']:
            name = g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps'])
            if name not in new: continue
            c[('mm', mm)] += 1; c[('kind', kind)] += 1; c[('n_snps', min(len(na['snps']), 4))] += 1
            c[('rho', '<0.05' if na['rho'] < 0.05 else '0.05-0.2' if na['rho'] < 0.2 else '>=0.2')] += 1
            rows.append((O.split('inference/')[1][:70], name, len(na['snps']), na['rho'], na['lr']))
for k in ['mm', 'kind', 'n_snps', 'rho']:
    print(k, sorted((v, n) for (kk, v), n in c.items() if kk == k))
for r in rows[:12]:
    print('%-72s %-50s snps %d rho %.3f LR %.0f' % r)
print(len(rows), 'calls')
