# Rodriguez primer libraries, m4evr new alleles judged wrong (within 8 differences of a genomic sequence, not equal): does the new allele move its
# template towards the person's nearest genomic sequence (d(new, G) < d(template, G)), and is that genomic sequence in the final set? direction_check.py
import sys, os, glob, json, csv, collections
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils
csv.field_size_limit(10**8)
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/real3'; lo = 50
gen = collections.defaultdict(set)
for fn in glob.glob(B + '/rodriguez-genomic/vdjb-csv/*.csv'):
    for r in csv.DictReader(open(fn)):
        if r['gene'].startswith('IGHV') and r['V-REGION']: gen[r['subject']].add(r['V-REGION'].upper())
def dist(a, b):
    n = min(len(a), len(b)) - 12; return sum(x != y for x, y in zip(a[lo:n], b[lo:n]))
sys.path.insert(0, B + '/../../../../../../tmp/dralph/alrm/af/real3')
exec(open('/tmp/dralph/alrm/af/real3/genomic_score.py').read().split('studies = ')[0].split('def final_sets')[1].join(['def final_sets', '']) if False else '')
c = collections.Counter(); ex = []
for O in sorted(glob.glob(B + '/rodriguez-primer/*')):
    s = os.path.basename(O)
    if s not in gen or not os.path.exists(O + '/f8i1-m4evr-t0.1.json'): continue
    pr = json.load(open(O + '/f8i1-m4evr-t0.1.json')); removal = glutils.read_glfo(O + '/allele-removal-s', 'igh')['seqs']['v']
    final = dict(removal)
    for g, gfo in pr['genes'].items():
        if not gfo['keep_template'] and g in final: del final[g]
    for g in pr.get('i1_remove', []): final.pop(g, None)
    news = [(g, na) for g, gfo in pr['genes'].items() for na in gfo['new'] if na.get('relinked') not in pr.get('i1_remove', [])]
    for g, na in news: final[g + '+new'] = na['seq']
    for g, na in news:
        G = min(gen[s], key=lambda x: dist(na['seq'], x)); d = dist(na['seq'], G)
        if d == 0 or d > 8: continue
        tseq = removal.get(na['template']) or removal.get(g)
        dt = dist(tseq, G)
        infinal = any(dist(G, x) == 0 for x in final.values())
        c['wrong'] += 1; c['towards' if d < dt else 'same' if d == dt else 'away'] += 1
        c[('towards' if d < dt else 'not towards', 'G in final set' if infinal else 'G not in final set')] += 1
        if len(ex) < 12: ex.append((s, na['template'], len(na['snps']), dt, d, infinal))
for k, v in c.items(): print(k, v)
for e in ex: print(e)
