# for true alleles found by variant A's prototype but missing after variant B's: why. (template test removed a true template; or a true new allele's
# group not called: stage 3 LR or rho too low, or no stage 3 group at all), with the A and B LRs, template reads, and prevalence
import json, sys, collections
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils
B = '/fh/fast/matsen_e/dralph/partis-germline-inference/'
tA, tB = sys.argv[1], sys.argv[2]
def same(a, b):
    n = min(len(a), len(b)) - 12
    return abs(len(a) - len(b)) <= 12 and a[:n] == b[:n]
why = collections.Counter(); rows = []
for l in open('ch-%s-%s.txt' % (tA, tB)):
    w = l.split()
    if len(w) < 4 or w[1] != 'missing' or w[2] != 'gained' or w[3] != 'prototype': continue
    O, t = B + w[0], w[4]
    pa, pb = json.load(open(O + '/f8-sm-%s.json' % tA)), json.load(open(O + '/f8-sm-%s.json' % tB))
    sim = glutils.read_glfo(json.load(open(O + '/score-%s.json' % tA))['run'] + '/germlines/simulation', 'igh')['seqs']['v']
    gl = json.load(open(O + '/glseqs.json'))
    hit = None
    for g, gfo in pa['genes'].items():
        for na in gfo['new']:
            if same(na['seq'], sim[t]): hit = ('new', g, na)
        if gfo['keep_template'] and g in gl and same(gl[g], sim[t]): hit = hit or ('template', g, None)
    if hit is None:
        why['not traced'] += 1; continue
    kind, g, na = hit
    gb = pb['genes'].get(g, {'keep_template' : None, 'new' : []}); nr = pa['genes'][g]['n_reads']
    if kind == 'template':
        r = 'true template removed by the template test' if gb['keep_template'] is False else 'template kept by prototype, lost later'
        rows.append((r, t, g, nr, '', '')); why[r] += 1; continue
    gs = [x for x in pb['groups'] if x['template'] == g and set(map(tuple, x['snps'])) <= set(map(tuple, na['snps']))]
    called = [x for x in gb['new'] if same(x['seq'], sim[t])]
    if called: r = 'called by B, lost later'
    elif not gs: r = 'no stage 3 group in B (not flagged in stage 1)'
    else:
        best = max(gs, key=lambda x: x['lr']); r = 'stage 3 group below threshold in B' if best['lr'] < 30 or best['rho'] < 0.02 else 'group passed but not kept (round 2 / consensus)'
    rows.append((r, t, g, nr, '%.0f' % na['lr'], '%.2f' % na['rho'] + ('  B best group LR %.1f rho %.3f' % (best['lr'], best['rho']) if gs and not called else ''))); why[r] += 1
for k, v in why.most_common(): print(v, k)
for r in sorted(rows): print(' | '.join(str(x) for x in r))
