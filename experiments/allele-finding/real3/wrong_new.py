# Rodriguez FR-primer libraries: the prototype's new alleles (m4evr) judged against each person's genomic sequences (as genomic_score.py), with their rho,
# LR, number of carrier reads (reads of the template gene that cover every SNP and carry all of them), number of collapse groups among the carriers, and,
# from jcdr3.json (swannot.sh), the number of distinct (J gene, CDR3 length) among carriers and the largest share of carriers with one such combination.
# wrong_new.py [study] [tag]
import sys, os, csv, glob, json, collections, numpy
csv.field_size_limit(10**8)
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils as _glu
dkeys = set(x[:-12] for x in _glu.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v'].values())  # new alleles only: sequence not in the default set
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/real3'
study = sys.argv[1] if len(sys.argv) > 1 else 'rodriguez-primer'; lo = 0 if study == 'rodriguez-race' else 50
TAG = sys.argv[2] if len(sys.argv) > 2 else 'm4evr'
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
    pr = json.load(open(O + '/f8i1-%s-t0.1.json' % TAG)); jc = json.load(open(O + '/jcdr3.json')); rec = json.load(open(O + '/afrec-s.json'))
    grp = {u : i for i, g in enumerate(rec['groups_span']) for u in g}
    bygene = collections.defaultdict(list)
    for u, (g, st, en, muts, amb) in rec['spans'].items(): bygene[g].append((u, st, en, set(tuple(m) for m in muts)))
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            if na.get('relinked') in pr.get('i1_remove', []) or na['seq'][:-12] in dkeys: continue
            d = min(dist(na['seq'], x) for x in gen[s]); cls = 'right' if d == 0 else 'wrong' if d <= 8 else 'unjudged'
            S = [tuple(p) for p in na['snps']]
            car = [u for u, st, en, m in bygene[na['template']] if all(st <= p < en for p, _ in S) and all(sb in m for sb in S)]
            cov = [u for u, st, en, m in bygene[na['template']] if all(st <= p < en for p, _ in S)]
            combos = collections.Counter(tuple(jc[u]) for u in car if u in jc)
            rows.append((cls, len(S), na['rho'], na['lr'], len(car), len(set(grp.get(u, u) for u in car)), len(cov), len(combos), max(combos.values()) / sum(combos.values()) if combos else 1.))
print('%s, %s: new alleles by class, medians (and 10th-90th percentiles)' % (study, TAG))
print('| class | alleles | SNPs | rho | LR | carrier reads | collapse groups among carriers | carriers / reads covering the SNPs | (J, CDR3 length) combinations among carriers | largest share of carriers in one combination |')
print('|---|---|---|---|---|---|---|---|---|---|')
for cls in ['right', 'wrong', 'unjudged']:
    r = numpy.array([x[1:] for x in rows if x[0] == cls], float)
    if not len(r): continue
    fr = r[:, 3] / numpy.maximum(r[:, 5], 1)
    f = lambda v: '%.3g (%.3g-%.3g)' % (numpy.median(v), numpy.quantile(v, 0.1), numpy.quantile(v, 0.9))
    print('| %s | %d | %s | %s | %s | %s | %s | %s | %s | %s |' % (cls, len(r), f(r[:, 0]), f(r[:, 1]), f(r[:, 2]), f(r[:, 3]), f(r[:, 4]), f(fr), f(r[:, 6]), f(r[:, 7])))
import pickle; pickle.dump(rows, open('/tmp/dralph/alrm/af/real3/wrong_new-%s-%s.pkl' % (study, TAG), 'wb'))
