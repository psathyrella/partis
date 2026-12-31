# real data, post hoc: the prototype's new alleles on the six Briney replicates (current settings), keeping only those whose group-test LR and rho clear a
# higher bar; replicates counted by exact sequence over the kept calls. An approximation: a real rerun at that threshold also changes the template test.
import sys, json, os, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
key = lambda s: s[:-12]; dkeys = set(key(s) for s in default.values())
calls = []
for O in sys.argv[1:]:
    pr = json.load(open(O + '/f8i1-cur-t0.1.json'))
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            if key(na['seq']) in dkeys or na.get('relinked'): continue
            calls.append((os.path.basename(O), key(na['seq']), na['lr'], na['rho'], len(na['snps'])))
print('| kept calls | calls | distinct alleles in 1 replicate | in 2+ replicates |')
for lab, f in [('all', lambda c: True), ('LR >= 50', lambda c: c[2] >= 50), ('LR >= 100', lambda c: c[2] >= 100), ('LR >= 300', lambda c: c[2] >= 300),
               ('rho >= 0.05', lambda c: c[3] >= 0.05), ('rho >= 0.1', lambda c: c[3] >= 0.1), ('<= 2 SNPs', lambda c: c[4] <= 2)]:
    kept = [c for c in calls if f(c)]
    cnt = collections.Counter(len(set(c[0] for c in kept if c[1] == k)) for k in set(c[1] for c in kept))
    print('| %s | %d | %d | %d |' % (lab, len(kept), cnt[1], sum(v for n, v in cnt.items() if n >= 2)))
