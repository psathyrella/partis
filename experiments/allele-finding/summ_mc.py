# missing / spurious summed over runs, for the prototype + link + I1 (b = 0.1) with --min-carriers 0 (as before), 10, 30
import json, glob, os
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'; A = '/tmp/dralph/alrm/af/rep/e2e'
def n0(O):  # --min-carriers 0: the earlier outputs
    d = {}
    for f, ks in [('score-post2.json', ['f8-sm', 'f8smlink', 'f8i1-t0.1']), ('oracle/score.json', ['f8-sm', 'f8smlink', 'f8i1-t0.1']), ('score-smlink.json', ['f8-sm', 'f8smlink']), ('score-i1t.json', ['f8i1-t0.1'])]:
        if os.path.exists(O + '/' + f) and not (f.startswith('oracle') != O.endswith('oracle') and f.startswith('oracle')):
            j = json.load(open(O + '/' + f)); d.update({k: j[k] for k in ks if k in j and k not in d})
    return [d.get(k) for k in ['f8-sm', 'f8smlink', 'f8i1-t0.1']]
def nmc(O, N):
    f = O + '/score-mc%d.json' % N
    if not os.path.exists(f): return None
    j = json.load(open(f)); return [j['f8-sm-mc%d' % N], j['f8smlink-mc%d' % N], j['f8i1-mc%d-t0.1' % N]]
sets = []
for rm in ['main', 'ratio']:
    for lab, pat in [('singleton realistic, 20,000 reads', B + '/rep-base10/%s/sample/*/mm-*/seed-*'), ('singleton realistic, 5,000', B + '/rep-base10-n5000/%s/sample/*/mm-*/seed-*'), ('singleton realistic, 2,000', B + '/rep-base10-n2000/%s/sample/*/mm-*/seed-*'),
                     ('singleton e2e, 20,000', A + '/%s/*/mm-*/seed-*'),
                     ('geometric realistic, 20,000', B + '/rep-clonal/%s/geometric-5/base10/sample/*/mm-*/seed-*'), ('geometric realistic, 5,000', B + '/rep-clonal-n5000/%s/geometric-5/base10/sample/*/mm-*/seed-*'), ('geometric realistic, 2,000', B + '/rep-clonal-n2000/%s/geometric-5/base10/sample/*/mm-*/seed-*'),
                     ('geometric e2e, 20,000', B + '/rep-clonal/%s/geometric-5/e2e/*/mm-*/seed-*'), ('geometric e2e, 5,000', B + '/rep-clonal-n5000/%s/geometric-5/e2e/*/mm-*/seed-*'), ('geometric e2e, 2,000', B + '/rep-clonal-n2000/%s/geometric-5/e2e/*/mm-*/seed-*'),
                     ('geometric realistic, 20,000, collapse by true clone', B + '/rep-clonal/%s/geometric-5/base10/sample/*/mm-*/seed-*/oracle'), ('geometric e2e, 20,000, collapse by true clone', B + '/rep-clonal/%s/geometric-5/e2e/*/mm-*/seed-*/oracle')]:
        dirs = sorted(glob.glob(pat % rm)); cells = []
        for N in [0, 10, 30]:
            t = [[0, 0] for _ in range(3)]; n = 0
            for O in dirs:
                v = n0(O) if N == 0 else nmc(O, N)
                if v is None or None in v: continue
                n += 1
                for i in range(3): t[i][0] += len(v[i]['missing']); t[i][1] += len(v[i]['spurious'])
            cells.append((n, t))
        print('| %s | %s | %s |' % ('#500' if rm == 'ratio' else 'main', lab, ' | '.join('%d / %d' % tuple(c[1][2]) + ('' if c[0] == len(dirs) else ' (%d of %d runs)' % (c[0], len(dirs))) for c in cells)))
