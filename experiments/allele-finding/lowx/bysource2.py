# #500 runs: final missing and spurious split by where they come from, variant A -> variant B, by sample kind and size
#  missing: 'removal' = already missing after removal and not added back; 'finding' = present after removal, lost later
#  spurious: 'kept' = an allele of the starting set that removal kept; 'new' = a new allele (prototype or link)
# bysource2.py <tagA> <tagB>   (tag 'own' = score-post2.json)
import json, glob, sys
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
rows = [('singleton real-set', 'rep-base10-vsearch%s/ratio/sample/*/mm-*/seed-*'), ('singleton generated-set', 'rep-e2e-vsearch%s/ratio/*/mm-*/seed-*'),
        ('clonal real-set', 'rep-clonal-vsearch%s/ratio/geometric-5/base10/sample/*/mm-*/seed-*'), ('clonal generated-set', 'rep-clonal-vsearch%s/ratio/geometric-5/e2e/*/mm-*/seed-*')]
def fk(tag):
    return ('score-post2.json', 'f8i1-t0.1') if tag == 'own' else ('score-%s.json' % tag, 'f8i1-%s-t0.1' % tag)
def split(j, k):
    rm, rs = set(j['removal']['missing']), set(j['removal']['spurious'])
    m, s = set(j[k]['missing']), set(j[k]['spurious'])
    return [len(m & rm), len(m - rm), len(s & rs), len(s - rs)]
tA, tB = sys.argv[1:3]
(fa, ka), (fb, kb) = fk(tA), fk(tB)
print('%s -> %s' % (tA, tB))
print('| reads | kind (runs) | true alleles | missing: removal | missing: finding | spurious: kept | spurious: new |')
T = [[0] * 4, [0] * 4]
for size, sfx in [('20,000', ''), ('5,000', '-n5000'), ('2,000', '-n2000')]:
    for lab, pat in rows:
        d = sorted(glob.glob(B + '/' + pat % sfx))
        if not d: continue
        a = [0] * 4; b = [0] * 4; nt = 0
        for O in d:
            ja, jb = json.load(open(O + '/' + fa)), json.load(open(O + '/' + fb))
            a = [x + y for x, y in zip(a, split(ja, ka))]; b = [x + y for x, y in zip(b, split(jb, kb))]; nt += ja['n_sim']
        T = [[x + y for x, y in zip(T[0], a)], [x + y for x, y in zip(T[1], b)]]
        print('| %s | %s (%d) | %d | %s |' % (size, lab, len(d), nt, ' | '.join('%d → %d' % (x, y) for x, y in zip(a, b))))
print('| all | | | %s |' % ' | '.join('%d → %d' % (x, y) for x, y in zip(*T)))
