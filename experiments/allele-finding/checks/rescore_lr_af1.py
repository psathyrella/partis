# af1: the neighbour test with the LR condition (remove X only if upper bound < b AND LR < 30 in some test), rescored from the recorded neighbour-test
# results at full size, 2,000 and 500 reads; writes score-li-<tag>lr[-n<N>].json beside score-li-<tag>[-n<N>].json
import json, os, subprocess, sys, glob
from multiprocessing import Pool
tags = sys.argv[1:]
dirs = sorted(os.path.dirname(f) for f in glob.glob('/tmp/dralph/alrm/af/rep/af1-rec/**/score.json', recursive=True))
def one(a):
    O, T, sfx = a
    out = '%s/score-li-%slr%s.json' % (O, T, sfx)
    if os.path.exists(out): return 'skip'
    if not os.path.exists('%s/f8i1-%s%s.json' % (O, T, sfx)): return 'no input'
    d = json.load(open('%s/f8i1-%s%s.json' % (O, T, sfx)))
    d['i1_remove'] = [X for X, r in d['i1_results'].items() if any(t['rho_up'] < 0.1 and t['lr'] < 30 for t in r['tests'])]
    i1f = '%s/f8i1-%slr%s-t0.1.json' % (O, T, sfx); json.dump(d, open(i1f, 'w'))
    R = json.load(open(O + '/score.json'))['run']
    with open(out + '.tmp', 'w') as f:
        rc = subprocess.call(['python', 'score.py', R, O, '%s/f8smlink-%s%s.json' % (O, T, sfx), i1f], stdout=f, cwd='/tmp/dralph/alrm/af')
    if rc != 0: return 'FAIL'
    os.replace(out + '.tmp', out); return 'ok'
if __name__ == '__main__':
    with Pool(12) as p:
        res = p.map(one, [(O, T, s) for T in tags for s in ['', '-n2000', '-n500'] for O in dirs])
    print({r: res.count(r) for r in set(res)})
    print('RESCORE-AF1-DONE')
