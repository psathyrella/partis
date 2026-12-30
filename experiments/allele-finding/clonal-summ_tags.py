# missing / spurious after prototype + link + I1 (b = 0.1), summed over runs, vsearch collapse, for several prototype variants (score-<tag>.json)
import json, glob, os, sys
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
tags = sys.argv[1:]  # e.g. post2 w0 pw; prefix 'rec:' to read the vsearch-rec dirs (same runs, also recording collapse groups), e.g. rec:post2 rec:kc
def get(O, tag):
    if tag.startswith('rec:'):
        O, tag = O.replace('-vsearch', '-vsearch-rec', 1), tag[4:]
    f, k = (O + '/score-post2.json', 'f8i1-t0.1') if tag == 'post2' else (O + '/score-%s.json' % tag, 'f8i1-%s-t0.1' % tag)
    if not os.path.exists(f): return None
    j = json.load(open(f)); return [len(j[k]['missing']), len(j[k]['spurious'])]
rows = [('singleton real-set', 'rep-base10-vsearch%s/%s/sample/*/mm-*/seed-*'), ('singleton generated-set', 'rep-e2e-vsearch%s/%s/*/mm-*/seed-*'),
        ('clonal real-set', 'rep-clonal-vsearch%s/%s/geometric-5/base10/sample/*/mm-*/seed-*'), ('clonal generated-set', 'rep-clonal-vsearch%s/%s/geometric-5/e2e/*/mm-*/seed-*')]
print('| reads | removal | runs | ' + ' | '.join(tags) + ' |')
for size, sfx in [('20,000', ''), ('5,000', '-n5000'), ('2,000', '-n2000')]:
    for rm in ['main', 'ratio']:
        for lab, pat in rows:
            d = sorted(glob.glob(B + '/' + pat % (sfx, rm)))
            if not d: continue
            cells = []
            for t in tags:
                v = [get(O, t) for O in d]; ok = [x for x in v if x]
                cells.append('%d / %d' % (sum(x[0] for x in ok), sum(x[1] for x in ok)) + ('' if len(ok) == len(d) else ' (%d of %d)' % (len(ok), len(d))))
            print('| %s | %s | %s (%d) | %s |' % (size, '#500' if rm == 'ratio' else 'main', lab, len(d), ' | '.join(cells)))
