# #500 whole repertoires: missing alleles by how many reads the allele has after clone collapse (what allele finding sees), for each variant
import json, glob, os, sys, collections
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
WR = dict({'own' : ('post2', 'f8i1-t0.1')}, **{t : (t, 'f8i1-%s-t0.1' % t) for t in sys.argv[1:] if t != 'own'})
bins = [(0, 1), (1, 10), (10, 50), (50, 200), (200, 10 ** 9)]
lab = ['0', '1-9', '10-49', '50-199', '200+']
tot = collections.Counter(); miss = {v : collections.Counter() for v in WR}
for O in [l.strip() for l in open('/tmp/dralph/alrm/af/ratio-dirs.txt')]:
    t = json.load(open('out/' + O.lstrip('/').replace('/', '_') + '.json'))
    js = {v : json.load(open(O + '/score-%s.json' % tag)) for v, (tag, k) in WR.items()}
    sim = None
    simnames = set(js['own']['f8-sm']['missing']) | set()  # placeholder
    # every simulated allele: score's n_sim; names: missing lists are subsets of the simulation set, so read the set once
    if sim is None:
        sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils
        sim = glutils.read_glfo(js['own']['run'] + '/germlines/simulation', 'igh')['seqs']['v']
    for a in sim:
        n = t['chosen'].get(a, 0); bn = next(i for i, (lo, hi) in enumerate(bins) if lo <= n < hi)
        tot[bn] += 1
        for v, (tag, k) in WR.items():
            if a in js[v][k]['missing']:
                miss[v][bn] += 1
print('| reads after clone collapse | ' + ' | '.join(lab) + ' |')
print('| true alleles | ' + ' | '.join('%d' % tot[i] for i in range(len(bins))) + ' |')
for v in WR:
    print('| missing, %s | ' % v + ' | '.join('%d' % miss[v][i] for i in range(len(bins))) + ' |')
