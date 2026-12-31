# agreement between replicates of one person: for main's allele finding, removal alone, and the prototype (current settings), the final V set of each
# replicate, and for each allele (by sequence, ignoring the last 12 bases, as the simulation scoring does) the number of replicates that have it.
# Alleles are split into default-set alleles and new ones (no default-set allele has the sequence). compare.py <dir> ...
import sys, json, os, glob, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
def key(s): return s[:-12]
dkeys = set(key(s) for s in default.values())
def final_sets(O):
    out = {}
    out['main'] = glutils.read_glfo(O + '/partis/sw/germline-sets', 'igh')['seqs']['v']
    removal = glutils.read_glfo(O + '/allele-removal', 'igh')['seqs']['v']
    out['removal'] = dict(removal)
    pr = json.load(open(O + '/f8i1-%s-t0.1.json' % os.environ.get('TAG', 'cur')))  # $TAG: e.g. curev (uneven reads left out)
    seqs = dict(removal)
    for g, gfo in pr['genes'].items():
        if not gfo['keep_template'] and g in seqs: del seqs[g]
        for na in gfo['new']:
            if na.get('relinked') in pr.get('i1_remove', []): continue
            seqs[g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps'])] = na['seq']
    for g in pr.get('i1_remove', []): seqs.pop(g, None)
    out['prototype'] = seqs
    return out
dirs = sys.argv[1:]
sets = {O: final_sets(O) for O in dirs}
n = len(dirs)
print('%d replicates: %s' % (n, ' '.join(os.path.basename(O) for O in dirs)))
print('| method | alleles per replicate | default-set alleles: in 1, 2, ..., %d replicates | new alleles: in 1, ..., %d replicates |' % (n, n))
detail = {}
for meth in ['main', 'removal', 'prototype']:
    names = collections.defaultdict(set); cnt = collections.Counter()
    for O in dirs:
        for g, s in sets[O][meth].items():
            cnt[key(s)] += 1; names[key(s)].add(g)
    per = [len(sets[O][meth]) for O in dirs]
    hd = collections.Counter(c for k, c in cnt.items() if k in dkeys); hn = collections.Counter(c for k, c in cnt.items() if k not in dkeys)
    print('| %s | %s | %s | %s |' % (meth, ' '.join(map(str, per)), ' '.join(str(hd[i]) for i in range(1, n + 1)), ' '.join(str(hn[i]) for i in range(1, n + 1))))
    detail[meth] = sorted(((c, sorted(names[k])) for k, c in cnt.items() if k not in dkeys), key=lambda x: -x[0])
for meth in ['main', 'prototype']:
    print('\nnew alleles, %s (replicates with it: names):' % meth)
    for c, nm in detail[meth]:
        print('  %d: %s' % (c, ' '.join(nm)))
