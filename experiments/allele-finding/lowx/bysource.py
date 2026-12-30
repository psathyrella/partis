# #500 runs: final missing and spurious split by where they come from, without (post2) and with pooled h(x) (pw2)
#  spurious: 'kept' = an allele of the starting set that removal kept and finding didn't remove; 'new' = a new allele (prototype or link)
#  missing: 'removal' = already missing after removal and not added back; 'finding' = present after removal, lost later (template test or I1)
import json, glob, sys
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
rows = [('singleton real-set', 'rep-base10-vsearch%s/ratio/sample/*/mm-*/seed-*'), ('singleton generated-set', 'rep-e2e-vsearch%s/ratio/*/mm-*/seed-*'),
        ('clonal real-set', 'rep-clonal-vsearch%s/ratio/geometric-5/base10/sample/*/mm-*/seed-*'), ('clonal generated-set', 'rep-clonal-vsearch%s/ratio/geometric-5/e2e/*/mm-*/seed-*')]
def split(j, k):
    rm, rs = set(j['removal']['missing']), set(j['removal']['spurious'])
    m, s = set(j[k]['missing']), set(j[k]['spurious'])
    return [len(m & rm), len(m - rm), len(s & rs), len(s - rs)]
print('| reads | runs | true alleles | missing: removal | missing: finding | spurious: kept | spurious: new |')
for size, sfx in [('20,000', ''), ('5,000', '-n5000'), ('2,000', '-n2000')]:
    for lab, pat in rows:
        d = sorted(glob.glob(B + '/' + pat % sfx))
        if not d: continue
        a = [0] * 4; b = [0] * 4; nt = 0
        for O in d:
            ja, jb = json.load(open(O + '/score-post2.json')), json.load(open(O + '/score-pw2.json'))
            a = [x + y for x, y in zip(a, split(ja, 'f8i1-t0.1'))]; b = [x + y for x, y in zip(b, split(jb, 'f8i1-pw2-t0.1'))]; nt += ja['n_sim']
        print('| %s | %s (%d) | %d | %s |' % (size, lab, len(d), nt, ' | '.join('%d → %d' % (x, y) for x, y in zip(a, b))))
