# one small table per change over the whole simulation grid, #500 only: whole repertoires (prototype + link + the neighbour test, 192 runs: singleton and clonal,
# real-set and generated-set, 20,000 / 5,000 / 2,000 reads) and af1 (prototype only, 264 runs at full size, 2,000 and 500 reads); missing / spurious summed
# full_grid.py <variant> ...   variants: own (template's own h(x), score-post2.json), pw2, wl, pwl, wl25 ... ; any other tag t reads score-<t>.json
# Whole repertoires also scored on present alleles only: a simulated allele with no reads in the sample (truth/out) counts as absent, so keeping it is
# spurious and not having it is right.
import json, glob, sys, os
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
WR = {'own' : ('post2', 'f8i1-t0.1')}
AF = dict({'own' : ('wl', 'f8-sm'), 'pw2' : ('wl', 'f8-sm-pw2'), 'wl' : ('wl', 'f8-sm-wl'), 'pwl' : ('wl', 'f8-sm-pwl')}, **{'%s%d' % (t, w) : ('wl%d' % w, 'f8-sm-%s%d' % (t, w)) for t in ['wl', 'pwl'] for w in [25, 100]})  # (score file tag, key)
def wrk(v): return WR.get(v, (v, 'f8i1-%s-t0.1' % v))
def afk(v): return AF.get(v, (v, 'f8-sm-' + v))
dirs = [l.strip() for l in open(os.environ.get('WR_DIRS', '/tmp/dralph/alrm/af/ratio-dirs.txt'))]  # WR_DIRS=.../kc-ratio-dirs.txt: the -vsearch-rec dirs (afrec with collapse groups)
af1 = sorted(os.path.dirname(f) for f in glob.glob(os.environ.get('AF1_ROOT', '/tmp/dralph/alrm/af/rep/af1') + '/**/score.json', recursive=True))  # AF1_ROOT=.../rep/af1-rec: recorded with vsearch collapse
simcache = {}
def zero_read(O, run):  # simulated alleles with no reads in this sample
    if run not in simcache:
        simcache[run] = list(glutils.read_glfo(run + '/germlines/simulation', 'igh')['seqs']['v'])
    t = json.load(open('/tmp/dralph/alrm/af/truth/out/' + O.replace('-vsearch-rec', '-vsearch').lstrip('/').replace('/', '_') + '.json'))  # same simulation and reads in the -rec dirs
    return set(a for a in simcache[run] if t['all'].get(a, 0) == 0)
def wr(v):
    m = s = sf = nt = n = mp = sp = ntp = 0
    for O in dirs:
        f = O + '/score-%s.json' % wrk(v)[0]
        if not os.path.exists(f): continue
        j = json.load(open(f)); r = j[wrk(v)[1]]; n += 1
        M, S = set(r['missing']), set(r['spurious'])
        m += len(M); s += len(S); sf += len(S - set(j['removal']['spurious'])); nt += j['n_sim']
        z = zero_read(O, j['run'])
        mp += len(M - z); sp += len(S) + len(z - M); ntp += j['n_sim'] - len(z)
    return n, nt, m, s, sf, ntp, mp, sp
def a1(v, sfx):
    m = s = n = 0
    for O in af1:
        f = O + '/score-%s%s.json' % (afk(v)[0], sfx)
        if not os.path.exists(f): continue
        j = json.load(open(f)); k = afk(v)[1] + sfx; n += 1
        m += len(j[k]['missing']); s += len(j[k]['spurious'])
    return n, m, s
vs = sys.argv[1:]
print('Whole repertoires (missing / spurious; in parentheses, spurious added by finding):')
print('| variant | runs | true alleles | missing / spurious (finding) | present alleles | missing / spurious, present alleles only |')
for v in vs:
    print('| %s | %d | %d | %d / %d (%d) | %d | %d / %d |' % ((v, ) + wr(v)))
print('\naf1 (missing / spurious, summed over runs):')
print('| variant | full size | 2,000 reads | 500 reads |')
for v in vs:
    print('| %s | %s |' % (v, ' | '.join('%d / %d (%d runs)' % (lambda r: (r[1], r[2], r[0]))(a1(v, sfx)) for sfx in ['', '-n2000', '-n500'])))
