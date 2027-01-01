# Rodriguez 2023 people: each method's final IGHV set against the person's genomic allele sequences (VDJbase per-person IGenotyper tables, V-REGION,
# real3/rodriguez-genomic/). Sequences are compared by Hamming distance over [lo, shorter length - 12) (lo = 0 for 5' RACE, 50 for FR-primer libraries,
# whose reads start inside V), never by name. Each inferred allele x is
#   right   if it equals one of the person's genomic sequences,
#   wrong   if it doesn't but the person has a genomic sequence within 8 differences (the gene is in their genomic sequences, with a different allele),
#   unjudged if no genomic sequence is within 8 (the gene is probably missing from their genomic sequences, which have gaps).
# With --by-gene, each genomic sequence is given the gene(s) of its nearest alleles in the default set (by sequence; ties give several), and an inferred
# allele that isn't right is wrong only if the person has a genomic sequence of its own gene (the template's, for a new allele), else unjudged.
# missing: genomic sequences g with some inferred allele (any method) within 8 differences (the gene is expressed and in the genomic sequences) that the method lacks.
# genomic_score.py [study ...]   (default rodriguez-race rodriguez-primer)
import sys, os, csv, glob, json, collections
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils
csv.field_size_limit(10**8)
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/real3'
MAXD = 8
gen = collections.defaultdict(set)
for fn in glob.glob(B + '/rodriguez-genomic/vdjb-csv/*.csv'):
    for r in csv.DictReader(open(fn)):
        if r['gene'].startswith('IGHV') and r['V-REGION']: gen[r['subject']].add(r['V-REGION'].upper())
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
dkeys = set(x[:-12] for x in default.values())  # a novel allele: a final-set allele whose sequence (less its last 12 bases) isn't in the default set
def dist(a, b, lo):
    n = min(len(a), len(b)) - 12
    return sum(x != y for x, y in zip(a[lo:n], b[lo:n]))
def final_sets(O):
    out = {}
    if os.path.isdir(O + '/partis-s/sw/germline-sets/igh'): out['main'] = glutils.read_glfo(O + '/partis-s/sw/germline-sets', 'igh')['seqs']['v']
    removal = glutils.read_glfo(O + '/allele-removal-s', 'igh')['seqs']['v']
    out['removal'] = dict(removal)
    for tag, lab in [('q99evr', 'prototype, main\'s 99% quantile'), ('m4evr', 'prototype, masking 4-base 3\' margin'), ('m4evcr', 'prototype, masking, reads past the cysteine dropped')] + [('m4evmc%dcr' % N, 'prototype, m4evcr, at least %d carriers' % N) for N in (10, 20, 30)]:
        f = O + '/f8i1-%s-t0.1.json' % tag
        if not os.path.exists(f): continue
        pr = json.load(open(f)); seqs = dict(removal)
        for g, gfo in pr['genes'].items():
            if not gfo['keep_template'] and g in seqs: del seqs[g]
            for na in gfo['new']:
                if na.get('relinked') in pr.get('i1_remove', []): continue
                seqs[g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps'])] = na['seq']
        for g in pr.get('i1_remove', []): seqs.pop(g, None)
        out[lab] = seqs
    return out
BYGENE = '--by-gene' in sys.argv
studies = [a for a in sys.argv[1:] if not a.startswith('--')] or ['rodriguez-race', 'rodriguez-primer']
gname = lambda n: n.split('+')[0].split('*')[0]
def genomic_genes(G, lo):
    out = collections.defaultdict(set)
    for g in G:
        ds = {n : dist(g, s, lo) for n, s in default.items()}
        m = min(ds.values())
        for n, d in ds.items():
            if d == m: out[gname(n)].add(g)
    return out
for study in studies:
    lo = 0 if study == 'rodriguez-race' else 50
    tot = collections.defaultdict(lambda: collections.Counter()); npeople = 0; newinfo = collections.defaultdict(lambda: collections.Counter())
    for O in sorted(glob.glob('%s/%s/*' % (B, study))):
        subj = os.path.basename(O)
        if subj not in gen or not os.path.exists(O + '/f8i1-m4evr-t0.1.json'): continue
        G = gen[subj]; sets = final_sets(O); npeople += 1
        if BYGENE: GG = genomic_genes(G, lo)
        allinf = [s for st in sets.values() for s in st.values()]
        expressed = [g for g in G if any(dist(g, x, lo) <= MAXD for x in allinf)]
        for meth, st in sets.items():
            for name, x in st.items():
                d = min(dist(x, g, lo) for g in G)
                cls = 'right' if d == 0 else 'wrong' if d <= MAXD else 'unjudged'
                if BYGENE and cls == 'wrong' and gname(name) not in GG: cls = 'unjudged'
                tot[meth][cls] += 1
                if x[:-12] not in dkeys: newinfo[meth][cls] += 1
                elif '+' in name: newinfo[meth]['readded'] += 1  # added by allele finding, with a default-set sequence
            tot[meth]['missing'] += sum(1 for g in expressed if not any(dist(g, x, lo) == 0 for x in st.values()))
            tot[meth]['expressed'] += len(expressed)
    print('\n%s: %d people with genomic sequences and both prototype runs (compared over [%d, length - 12))' % (study, npeople, lo))
    print('| method | final-set alleles: right / wrong / unjudged | novel alleles (not in the default set): right / wrong / unjudged | re-added alleles (inferred alleles in the default set) | missing (of genomic sequences of expressed genes) |')
    print('|---|---|---|---|---|')
    for meth, c in tot.items():
        n = newinfo[meth]
        print('| %s | %d / %d / %d | %d / %d / %d | %d | %d of %d |' % (meth, c['right'], c['wrong'], c['unjudged'], n['right'], n['wrong'], n['unjudged'], n['readded'], c['missing'], c['expressed']))
