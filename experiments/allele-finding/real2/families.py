# the prototype's new alleles on the Briney replicates, grouped across replicates into families: same template, SNP sets overlapping by at least half of
# the smaller one (so calls of one allele with a few SNPs more or fewer go together). How many replicates each family is called in.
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
            if key(na['seq']) in dkeys: continue
            calls.append((os.path.basename(O)[-1], g, frozenset(tuple(x) for x in na['snps'])))
fam = []  # [template, set of snps (union), replicates, calls]
for r, g, S in calls:
    for f in fam:
        if f[0] == g and len(f[1] & S) >= 0.5 * min(len(f[1]), len(S)):
            f[1] |= S; f[2].add(r); f[3].append(S); break
    else:
        fam.append([g, set(S), {r}, [S]])
h = collections.Counter(len(f[2]) for f in fam)
print('%d calls in %d families; families by number of replicates (1-6): %s' % (len(calls), len(fam), ' '.join(str(h[i]) for i in range(1, 7))))
print('families in 1 replicate, by size of their SNP set:', dict(sorted(collections.Counter(min(len(f[1]), 9) for f in fam if len(f[2]) == 1).items())))
for f in sorted(fam, key=lambda f: -len(f[2]))[:40]:
    print('  %d reps  %-20s %2d calls  union of SNPs: %s' % (len(f[2]), f[0], len(f[3]), '.'.join('%d%s' % pb for pb in sorted(f[1]))))
