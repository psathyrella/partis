# Rodriguez primer libraries, m4evr: for each allele-finding new allele whose sequence isn't in the default set, redo the reads the new-allele search sees
# (levelfree-frozen8.py load_reads() with --spans mask --span-margin 0 --span-margin-3p 4 on afrec-s-ev4.json: within each collapse group, in order of
# fewest mutations, a read is unobserved at positions mutated in an earlier read of the group) and count, among the template's reads, those observed at
# every SNP position and carrying every SNP (carriers as the fit sees them), the collapse groups they're in, and the reads observed at every SNP position.
import sys, os, glob, json, csv, collections, numpy
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils
dkeys = set(x[:-12] for x in glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v'].values())
csv.field_size_limit(10**8)
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/real3'; lo = 50
gen = collections.defaultdict(set)
for fn in glob.glob(B + '/rodriguez-genomic/vdjb-csv/*.csv'):
    for r in csv.DictReader(open(fn)):
        if r['gene'].startswith('IGHV') and r['V-REGION']: gen[r['subject']].add(r['V-REGION'].upper())
def dist(a, b):
    n = min(len(a), len(b)) - 12; return sum(x != y for x, y in zip(a[lo:n], b[lo:n]))
rows = []
for O in sorted(glob.glob(B + '/rodriguez-primer/*')):
    s = os.path.basename(O)
    if s not in gen or not os.path.exists(O + '/f8i1-m4evr-t0.1.json'): continue
    pr = json.load(open(O + '/f8i1-m4evr-t0.1.json')); rec = json.load(open(O + '/afrec-s-ev4.json'))
    sp = rec['spans']; masked = {}
    for grp in rec['groups_span']:
        grp = [u for u in grp if u in sp and len(sp[u][3]) <= 23]
        seen = set()
        for u in sorted(grp, key=lambda q: (len(sp[q][3]), q)):
            g, st, en, muts, amb = sp[u]; muts = [tuple(m) for m in muts]
            obs = lambda p: st <= p < en - 4 and p not in seen and p not in amb
            masked[u] = (g, obs, set(m for m in muts if obs(m[0])))
            seen |= set(p for p, _ in muts)
    gid = {u : i for i, g in enumerate(rec['groups_span']) for u in g}
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            if na.get('relinked') in pr.get('i1_remove', []) or na['seq'][:-12] in dkeys: continue
            d = min(dist(na['seq'], x) for x in gen[s]); cls = 'right' if d == 0 else 'wrong' if d <= 8 else 'unjudged'
            S = [tuple(p) for p in na['snps']]
            cov = [u for u, (gg, obs, m) in masked.items() if gg == na['template'] and all(obs(p) for p, _ in S)]
            car = [u for u in cov if all(x in masked[u][2] for x in S)]
            rows.append((cls, len(car), len(set(gid[u] for u in car)), len(cov)))
print('| class | novel new alleles | carriers the fit sees | collapse groups among them | reads observed at every SNP position | alleles with more carriers than collapse groups |')
print('|---|---|---|---|---|---|')
for cls in ['right', 'wrong', 'unjudged']:
    r = numpy.array([x[1:] for x in rows if x[0] == cls], float)
    f = lambda v: '%.3g (%.3g-%.3g)' % (numpy.median(v), numpy.quantile(v, 0.1), numpy.quantile(v, 0.9))
    print('| %s | %d | %s | %s | %s | %d |' % (cls, len(r), f(r[:, 0]), f(r[:, 1]), f(r[:, 2]), (r[:, 0] > r[:, 1]).sum()))
