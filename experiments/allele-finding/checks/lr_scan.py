# the neighbour test's LR condition at other thresholds: X is removed if some test has upper bound < 0.1 and LR < t (t = inf: today's rule, no LR condition).
# Every allele the condition can save is one today's rule removes, so missing / spurious at t follow from today's score: each such X is present if it is
# in today's missing list. checks/lr_scan.py <tag> ...
import json, sys, collections, numpy
dirs = open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt').read().split()
TS = [3.84, 10, 30, 100, 300, 1000, numpy.inf]
for T in sys.argv[1:]:
    M = S = 0; cands = []; unk = 0
    for O in dirs:
        d = json.load(open('%s/score-%s.json' % (O, T))); k = [k for k in d if k.startswith('f8i1-')][0]
        miss = set(d[k]['missing']); M += len(miss); S += len(d[k]['spurious'])
        for X, r in json.load(open('%s/f8i1-%s.json' % (O, T)))['i1_results'].items():
            lrs = [t['lr'] for t in r['tests'] if t['rho_up'] < 0.1]
            if lrs:
                cands.append((X in miss, min(lrs), O.split('/mm-')[1].split('/')[0]))
    print('%s: today %d / %d; %d alleles removed today (%d present, %d absent)' % (T, M, S, len(cands), sum(c[0] for c in cands), sum(not c[0] for c in cands)))
    print('  | remove only if LR < | missing / spurious | present removed | absent removed |')
    for t in TS:
        kp = sum(c[0] and c[1] >= t for c in cands); ka = sum((not c[0]) and c[1] >= t for c in cands)
        print('  | %s | %d / %d | %d | %d |' % ('none' if t == numpy.inf else t, M - kp, S + ka, sum(c[0] for c in cands) - kp, sum(not c[0] for c in cands) - ka))
    for lab, sel in [('present', True), ('absent', False)]:
        v = sorted(c[1] for c in cands if c[0] == sel)
        print('  LR of the %s alleles removed today (lowest LR over the tests that explain them): quartiles %s; below 30: %d of %d' % (lab, numpy.percentile(v, [25, 50, 75]).round(1), sum(x < 30 for x in v), len(v)))
