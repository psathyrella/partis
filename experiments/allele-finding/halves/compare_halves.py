# agreement between the two halves of each simulated sample (half_one.sh), counted as real2/compare.py counts it between replicates: for main's allele
# finding and the prototype (current settings), the new alleles (no default-set allele has the sequence, ignoring the last 12 bases) of each half's final
# V set, in one half only or in both; and which of them are in the simulated set (true) or not (spurious). compare_halves.py <dir list>
import sys, json, os, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
def key(s): return s[:-12]
dkeys = set(key(s) for s in default.values())
def final_sets(O):  # as real2/compare.py, for tag kcpdhkgil
    out = {'main' : glutils.read_glfo(O + '/partis/sw/germline-sets', 'igh')['seqs']['v']}
    removal = glutils.read_glfo(O + '/allele-removal', 'igh')['seqs']['v']
    pr = json.load(open(O + '/f8i1-kcpdhkgil-t0.1.json'))
    seqs = dict(removal)
    for g, gfo in pr['genes'].items():
        if not gfo['keep_template'] and g in seqs: del seqs[g]
        for na in gfo['new']:
            if na.get('relinked') in pr.get('i1_remove', []): continue
            seqs[g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps'])] = na['seq']
    for g in pr.get('i1_remove', []): seqs.pop(g, None)
    out['prototype'] = seqs
    return out
tab = collections.defaultdict(collections.Counter)  # (kind, method) -> counts
nruns = collections.Counter()
for O in [l.strip() for l in open(sys.argv[1])]:
    H = B + '/halves/' + O[len(B) + 1:]
    if not all(os.path.exists('%s/h%d/f8i1-kcpdhkgil-t0.1.json' % (H, i)) for i in (0, 1)): continue
    kind = O[len(B) + 1:].split('/')[0].replace('rep-', '').replace('-vsearch-rec', '')
    nruns[kind] += 1
    sim = set(key(s) for s in glutils.read_glfo(H + '/h0/germlines/simulation', 'igh')['seqs']['v'].values())
    sets = [final_sets('%s/h%d' % (H, i)) for i in (0, 1)]
    for meth in ['main', 'prototype']:
        k0, k1 = [set(key(s) for s in st[meth].values()) - dkeys for st in sets]
        for k in k0 | k1:
            where = 'both' if k in k0 and k in k1 else 'one'
            tab[(kind, meth)]['%s %s' % (where, 'true' if k in sim else 'spurious')] += 1
        tab[(kind, meth)]['true new alleles'] += len(sim - dkeys)
print('| kind | runs | method | new alleles in both halves (true / spurious) | in one half only (true / spurious) | simulated new alleles, summed over runs |')
print('|---|---|---|---|---|---|')
for kind in sorted(nruns):
    for meth in ['main', 'prototype']:
        c = tab[(kind, meth)]
        print('| %s | %d | %s | %d (%d / %d) | %d (%d / %d) | %d |' % (kind, nruns[kind], meth, c['both true'] + c['both spurious'], c['both true'], c['both spurious'], c['one true'] + c['one spurious'], c['one true'], c['one spurious'], c['true new alleles']))
