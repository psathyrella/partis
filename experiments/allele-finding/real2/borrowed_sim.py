# control for borrowed.py: the same measure on the prototype's new alleles in the 192 simulation runs (current settings, kcpdhkgil), split into
# true and spurious calls. Simulation has no reads mixing two genes, so a high fraction here means the measure doesn't tell mixing from chance.
import sys, json, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
dirs = open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt').read().split()
rows = []
for O in dirs:
    sc = json.load(open(O + '/score-kcpdhkgil.json')); spur = set(sc['f8i1-kcpdhkgil-t0.1']['spurious'])
    pr = json.load(open(O + '/f8i1-kcpdhkgil-t0.1.json'))
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            S = [tuple(x) for x in na['snps']]
            if len(S) < 3: continue
            name = g + '+' + '.'.join('%d%s' % pb for pb in S)
            best = max(sum(1 for p, b in S if p < len(s) and s[p] == b) / len(S) for n, s in default.items() if n.split('*')[0] != g.split('*')[0].split('_')[0])
            rows.append((name in spur, best))
for lab, sel in [('spurious', True), ('true', False)]:
    rr = [b for s, b in rows if s == sel]
    print('simulation, %s new alleles with >= 3 SNPs: %d; another gene has all their bases in %d, >= 75%% in %d' % (lab, len(rr), sum(b == 1 for b in rr), sum(b >= .75 for b in rr)))
