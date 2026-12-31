# The 3+ genes rule, applied after the fact to existing calls: in each sample, drop every final new allele with a SNP (position, base) that the final new
# alleles also have on 2 or more other genes (3+ genes in all, genes by name without the allele). Final new alleles as real2/compare.py takes them.
# For simulation: true / spurious alleles dropped. For each dropped SNP: its genes, and the fewest differences between any two of their templates
# (near-identical genes can share a real variant). recurrent_rule.py <tag> <label> <dir list file> [<label> <dir list file> ...]
import sys, json, os, collections, itertools
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
dkeys = set(s[:-12] for s in default.values())
def simdir(O):
    for k, r in [('/rep-clonal', '/runs/clonal/'), ('/rep-e2e', '/runs/e2e/ratio/'), ('/rep-base10', '/runs/base10/')]:
        if k in O: return B + r + O.split('-vsearch-rec')[1].split('/', 2)[2] + '/germlines/simulation'
    return None
def hd(a, b):
    n = min(len(a), len(b)); return sum(x != y for x, y in zip(a[:n], b[:n]))
tag = sys.argv[1]; args = sys.argv[2:]
print('| samples | new alleles | dropped by the rule | dropped, true (simulation) | dropped, spurious (simulation) |')
print('|---|---|---|---|---|')
detail = []
for lab, lf in zip(args[::2], args[1::2]):
    c = collections.Counter()
    for O in [l.strip() for l in open(lf) if l.strip()]:
        f = '%s/f8i1-%s-t0.1.json' % (O, tag)
        if not os.path.exists(f): continue
        pr = json.load(open(f)); sd = simdir(O)
        sim = None if sd is None else set(s[:-12] for s in glutils.read_glfo(sd, 'igh')['seqs']['v'].values())
        calls = [na for gfo in pr['genes'].values() for na in gfo['new'] if na.get('relinked') not in pr.get('i1_remove', []) and na['seq'][:-12] not in dkeys]
        genes = collections.defaultdict(set)
        for na in calls:
            for pb in na['snps']: genes[tuple(pb)].add(na['template'])
        bad = {pb : ts for pb, ts in genes.items() if len(set(t.split('*')[0] for t in ts)) >= 3}
        for na in calls:
            c['calls'] += 1
            if any(tuple(pb) in bad for pb in na['snps']):
                c['dropped'] += 1
                if sim is not None: c['true' if na['seq'][:-12] in sim else 'spurious'] += 1
        known = dict(default); known.update(glutils.read_glfo(O + '/allele-removal', 'igh')['seqs']['v'])
        for g, gfo in pr['genes'].items():
            for na in gfo['new']:
                for sep in '+|': known[g + sep + '.'.join('%d%s' % tuple(x) for x in na['snps'])] = na['seq']  # round 2's templates are named <gene>|<SNPs>
        for pb, ts in bad.items():
            ts = sorted(ts)
            pairs = [(a, b) for a, b in itertools.combinations(ts, 2) if a.split('*')[0] != b.split('*')[0] and a in known and b in known]  # different genes only
            dmin = min((hd(known[a], known[b]) for a, b in pairs), default=-1)
            detail.append((lab, os.path.basename(O), '%d%s' % pb, len(set(t.split('*')[0] for t in ts)), dmin, ' '.join(t.split('*')[0] for t in ts)))
    print('| %s | %d | %d | %s | %s |' % (lab, c['calls'], c['dropped'], c['true'] if 'true' in c or lab.startswith('sim') else '', c['spurious'] if lab.startswith('sim') else ''))
print('\nSNPs on 3+ genes: sample, SNP, number of genes, fewest differences between the templates of two different genes (-1: a template sequence not found), genes')
for d in sorted(detail, key=lambda d: d[4]):
    print('  %-10s %-28s %-6s %2d genes  fewest differences %3d   %s' % d)
