# The 3+ genes rule with other numbers of genes, after the fact, with uneven reads left out: a final new allele is dropped when one of its SNPs is on the
# final new alleles of k or more genes (its own included) in the same sample, for k = 2, 3, 4, 5. Simulation: the 192 whole-repertoire runs (tag
# kcpdhkgilev), true / spurious dropped. Real samples (tag curev): dropped, and Briney's new alleles in 1..6 replicates.
import sys, os, json, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
os.environ['TAG'] = 'curev'
src = open('/tmp/dralph/alrm/af/real2/compare.py').read().split('dirs = sys.argv[1:]')[0]
g = {}; exec(src, g)
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
KS = [2, 3, 4, 5]
def simdir(O):
    for k, r in [('/rep-clonal', '/runs/clonal/'), ('/rep-e2e', '/runs/e2e/ratio/'), ('/rep-base10', '/runs/base10/')]:
        if k in O: return B + r + O.split('-vsearch-rec')[1].split('/', 2)[2] + '/germlines/simulation'
def finals(fn):  # [(template, snps, seq)] of the final new alleles, as compare.py
    pr = json.load(open(fn))
    return [(na['template'], [tuple(s) for s in na['snps']], na['seq']) for gfo in pr['genes'].values() for na in gfo['new']
            if na.get('relinked') not in pr.get('i1_remove', []) and g['key'](na['seq']) not in g['dkeys']]
def dropped(calls, k):
    genes = collections.defaultdict(set)
    for t, ss, _ in calls:
        for s in ss: genes[s].add(t.split('*')[0])
    return [any(len(genes[s]) >= k for s in ss) for _, ss, _ in calls]
print('| samples | new alleles | dropped with k = 2 | 3 | 4 | 5 |')
print('|---|---|---|---|---|---|')
sim = collections.Counter(); ncall = 0
for O in [l.strip() for l in open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt')]:
    calls = finals(O + '/f8i1-kcpdhkgilev-t0.1.json'); ncall += len(calls)
    truth = set(g['key'](s) for s in glutils.read_glfo(simdir(O), 'igh')['seqs']['v'].values())
    for k in KS:
        for (t, ss, seq), d in zip(calls, dropped(calls, k)):
            if d: sim[(k, 'true' if g['key'](seq) in truth else 'spurious')] += 1
print('| simulation, 192 runs (true / spurious dropped) | %d | %s |' % (ncall, ' | '.join('%d / %d' % (sim[(k, 'true')], sim[(k, 'spurious')]) for k in KS)))
R = B + '/real2/'
sets = {'Briney' : [R + 'briney-326780-%d' % i for i in range(1, 7)], 'Gidoni' : sorted(R + 'gidoni/' + d for d in os.listdir(R + 'gidoni') if d.startswith('S')),
        'Tang naive' : sorted(R + 'tang/' + d for d in os.listdir(R + 'tang') if d.endswith('-naive')), 'Tang other B cells' : sorted(R + 'tang/' + d for d in os.listdir(R + 'tang') if d.endswith('-pass'))}
agree = {}
for lab, dirs in sets.items():
    c = collections.Counter(); n = 0
    for k in KS + [None]:
        cnt = collections.Counter()
        for O in dirs:
            calls = finals(O + '/f8i1-curev-t0.1.json')
            if k == KS[0]: n += len(calls)
            dr = dropped(calls, k) if k else [False] * len(calls)
            c[k] += sum(dr)
            for (t, ss, seq), d in zip(calls, dr):
                if not d: cnt[g['key'](seq)] += 1
        if lab == 'Briney':
            h = collections.Counter(cnt.values()); agree[k] = ' '.join(str(h[i]) for i in range(1, 7))
    print('| %s | %d | %s |' % (lab, n, ' | '.join(str(c[k]) for k in KS)))
print('\nBriney, new alleles in 1, 2, ..., 6 replicates: no rule %s; %s' % (agree[None], '; '.join('k = %d: %s' % (k, agree[k]) for k in KS)))
