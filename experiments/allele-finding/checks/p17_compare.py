# P17: missing and spurious V alleles, summed over the 48 full-size generated-set whole-repertoire runs whose reads were cut to start where real reads start
# (make_trunc.py; Briney 326780 replicate 1 and Gidoni S2 read starts), for each --spans option (p17one.sh, with the 3+ genes rule), against the same 48
# runs with full-length reads at the new settings (score-kcpdhkgilevr.json). A run whose search stopped because no read was left counts as the
# post-removal set (no new alleles). p17_compare.py
import json, os, glob, collections
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
OPTS = ['q99', 'q95', 'q90', 'c10', 'c15', 'c20', 'c30', 'm0', 'm3', 'm5', 'm10']
NAME = {'q99' : 'drop reads past the 99% quantile (as main)', 'q95' : '95% quantile', 'q90' : '90% quantile', 'c10' : 'cap 10', 'c15' : 'cap 15', 'c20' : 'cap 20', 'c30' : 'cap 30',
        'm0' : 'mask, margin 0', 'm3' : 'mask, margin 3', 'm5' : 'mask, margin 5', 'm10' : 'mask, margin 10'}
full = [l.strip() for l in open('/tmp/dralph/alrm/af/kc-ratio-dirs.txt') if '-rec-n' not in l and ('/rep-e2e' in l or '/e2e/' in l)]
def tot(scores):
    return sum(len(s['missing']) for s in scores), sum(len(s['spurious']) for s in scores), sum(s['n_sim'] for s in scores) if 'n_sim' in scores[0] else None
fs = []
for O in full:
    d = json.load(open(O + '/score-kcpdhkgilevr.json')); k = [x for x in d if x.startswith('f8i1')][0]
    fs.append(dict(d[k], n_sim=d['n_sim']))
m, s, n = tot(fs)
print('48 runs, %d simulated alleles. Full-length reads (new settings): %d missing, %d spurious\n' % (n, m, s))
print('| read starts | option | missing | spurious | runs with no read left |')
print('|---|---|---|---|---|')
for lab in ['briney-1', 'gidoni-S2']:
    dirs = sorted(os.path.dirname(f) for f in glob.glob('%s/p17/trunc/%s/**/run.txt' % (B, lab), recursive=True))
    for o in OPTS:
        sc = []; nfail = 0
        for D in dirs:
            f = '%s/score-p17%sr.json' % (D, o)
            if os.path.exists(f):
                d = json.load(open(f)); sc.append(dict(d['f8i1-p17%sr-t0.1' % o], n_sim=d['n_sim']))
            else:
                d = json.load(open('%s/score-p17q99r.json' % D)); sc.append(dict(d['removal'], n_sim=d['n_sim'])); nfail += 1
        m, s, n = tot(sc)
        print('| %s | %s | %d | %d | %d |' % (lab, NAME[o], m, s, nfail))
    d0 = [json.load(open('%s/score-p17q99r.json' % D)) for D in dirs]
    print('| %s | main (#500 removal, main\'s finding) | %d | %d | |' % (lab, sum(len(d['main']['missing']) for d in d0), sum(len(d['main']['spurious']) for d in d0)))
