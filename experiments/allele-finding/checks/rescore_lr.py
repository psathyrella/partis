# neighbour test with the extra condition (remove X only if its upper bound is below b AND LR < 30 for some test), rescored from the recorded
# neighbour-test results: its removals feed nothing but the score, so this is exact, not an estimate. writes score-<tag>lr.json next to score-<tag>.json
import json, os, subprocess, sys
from multiprocessing import Pool
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
tags = sys.argv[1:]
dirs = open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt').read().split()
def runpath(O):
    P = O
    for s in ['/oracle', '/nocollapse']:
        if P.endswith(s): P = P[:-len(s)]
    for kind in ['clonal', 'e2e', 'base10']:
        pre = B + '/rep-' + kind
        if P.startswith(pre):
            rest = P[len(pre):].split('/', 1)[1]  # drop the rep-<kind>... dir name
            if kind != 'e2e': rest = rest.split('/', 1)[1]  # rep-clonal*/*/ and rep-base10*/*/ drop one more level
            return B + '/runs/' + kind + '/' + rest, P
    return json.load(open(P + '/score.json'))['run'], P
def one(a):
    O, T = a
    out = '%s/score-%slr.json' % (O, T)
    if os.path.exists(out): return 'skip'
    d = json.load(open('%s/f8i1-%s.json' % (O, T)))
    d['i1_remove'] = [X for X, r in d['i1_results'].items() if any(t['rho_up'] < 0.1 and t['lr'] < 30 for t in r['tests'])]
    json.dump(d, open('%s/f8i1-%slr-t0.1.json' % (O, T), 'w'))
    R, P = runpath(O)
    with open(out + '.tmp', 'w') as f:
        rc = subprocess.call(['python', 'score_e2e.py', R, P, '%s/f8-sm-%s.json' % (O, T), '%s/f8smlink-%s.json' % (O, T), '%s/f8i1-%slr-t0.1.json' % (O, T)], stdout=f, cwd='/tmp/dralph/alrm/af')
    if rc != 0: return 'FAIL %s %s' % (O, T)
    os.replace(out + '.tmp', out); return 'ok'
if __name__ == '__main__':
    with Pool(16) as p:
        res = p.map(one, [(O, T) for T in tags for O in dirs])
    print({r: res.count(r) for r in set(res)})
    print('RESCORE-DONE')
