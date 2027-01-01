# Rodriguez primer libraries, m4evr new alleles (classes as genomic_score.py without --by-gene): for each, the collapse groups (afrec-s.json groups_span)
# among its carriers, split into those in the carriers' largest (J gene, CDR3 length) combination and those in other combinations. Several groups in
# the largest combination suggest one clonal family split across collapse groups. split_check.py
import sys, os, glob, json, csv, collections, numpy
csv.field_size_limit(10**8)
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils as _glu
dkeys = set(x[:-12] for x in _glu.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v'].values())  # new alleles only: sequence not in the default set
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/real3'; lo = 50; study = 'rodriguez-primer'; TAG = 'm4evr'
gen = collections.defaultdict(set)
for fn in glob.glob(B + '/rodriguez-genomic/vdjb-csv/*.csv'):
    for r in csv.DictReader(open(fn)):
        if r['gene'].startswith('IGHV') and r['V-REGION']: gen[r['subject']].add(r['V-REGION'].upper())
def dist(a, b):
    n = min(len(a), len(b)) - 12; return sum(x != y for x, y in zip(a[lo:n], b[lo:n]))
rows = []
for O in sorted(glob.glob('%s/%s/*' % (B, study))):
    s = os.path.basename(O)
    if s not in gen or not os.path.exists(O + '/f8i1-%s-t0.1.json' % TAG) or not os.path.exists(O + '/jcdr3.json'): continue
    pr = json.load(open(O + '/f8i1-%s-t0.1.json' % TAG)); jc = json.load(open(O + '/jcdr3.json')); rec = json.load(open(O + '/afrec-s-ev4.json'))
    grp = {u : i for i, g in enumerate(rec['groups_span']) for u in g}
    bygene = collections.defaultdict(list)
    for u, (g, st, en, muts, amb) in rec['spans'].items(): bygene[g].append((u, st, en, set(tuple(m) for m in muts)))
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            if na.get('relinked') in pr.get('i1_remove', []) or na['seq'][:-12] in dkeys: continue
            d = min(dist(na['seq'], x) for x in gen[s]); cls = 'right' if d == 0 else 'wrong' if d <= 8 else 'unjudged'
            S = [tuple(p) for p in na['snps']]
            car = [u for u, st, en, m in bygene[na['template']] if all(st <= p < en for p, _ in S) and all(sb in m for sb in S) and u in jc]
            if not car: continue
            combos = collections.Counter(tuple(jc[u]) for u in car); top = combos.most_common(1)[0][0]
            gtop = set(grp.get(u, u) for u in car if tuple(jc[u]) == top); goth = set(grp.get(u, u) for u in car if tuple(jc[u]) != top)
            rows.append((cls, len(car), combos[top], len(gtop), len(goth), len(S)))
print('m4evr new alleles, primer libraries: medians (10th-90th percentiles)')
print('| class | alleles | carriers | carriers in largest (J, CDR3 length) combination | collapse groups in it | collapse groups in other combinations | alleles with 1 group in the largest combination |')
print('|---|---|---|---|---|---|---|')
for cls in ['right', 'wrong', 'unjudged']:
    r = numpy.array([x[1:] for x in rows if x[0] == cls], float)
    f = lambda v: '%.3g (%.3g-%.3g)' % (numpy.median(v), numpy.quantile(v, 0.1), numpy.quantile(v, 0.9))
    print('| %s | %d | %s | %s | %s | %s | %d |' % (cls, len(r), f(r[:, 0]), f(r[:, 1]), f(r[:, 2]), f(r[:, 3]), (r[:, 2] == 1).sum()))
