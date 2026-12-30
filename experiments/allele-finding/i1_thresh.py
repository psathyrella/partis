# rescore I1 at other thresholds without rerunning the tests: remove a kept allele if some neighbour's test has rho upper bound < t. i1_thresh.py <replay dir> <t> ...
import sys, json
O = sys.argv[1]
d = json.load(open(O + '/f8i1.json'))
for t in sys.argv[2:]:
    d['i1_remove'] = [X for X, r in d['i1_results'].items() if any(tt['rho_up'] < float(t) for tt in r['tests'])]
    json.dump(d, open('%s/f8i1-t%s.json' % (O, t), 'w'))
