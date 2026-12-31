# Briney replicate agreement (as real2/compare.py) for the prototype with uneven reads left out (curev), with and without the 3+ genes rule (a new allele
# is dropped when one of its SNPs is also on 2 or more other genes' new alleles in the same replicate)
import sys, os, collections
os.environ['TAG'] = 'curev'
src = open('/tmp/dralph/alrm/af/real2/compare.py').read().split('dirs = sys.argv[1:]')[0]
g = {}; exec(src, g)
R = '/fh/fast/matsen_e/dralph/partis-germline-inference/real2/'
dirs = [R + 'briney-326780-%d' % i for i in range(1, 7)]
def snps(name): return [] if '+' not in name else name.split('+', 1)[1].split('.')
for rule in [False, True]:
    cnt = collections.Counter()
    for O in dirs:
        new = {n : v for n, v in g['final_sets'](O)['prototype'].items() if g['key'](v) not in g['dkeys']}
        genes = collections.defaultdict(set)
        for n in new:
            for s in snps(n): genes[s].add(n.split('*')[0])
        for n, v in new.items():
            if rule and any(len(genes[s]) >= 3 for s in snps(n)): continue
            cnt[g['key'](v)] += 1
    h = collections.Counter(cnt.values())
    print('curev%s: new alleles in 1..6 replicates: %s (%d distinct)' % (' + 3+ genes rule' if rule else '', ' '.join(str(h[i]) for i in range(1, 7)), len(cnt)))
