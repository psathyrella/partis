# rescore with the truth set = simulated alleles that have at least one read in the sample: an allele with no reads is absent, so keeping it is
# spurious and removing it is right. #500 whole repertoires, by sample size; missing / spurious summed, before -> after the change of truth set
import json, sys, collections
WR = dict({'own' : ('post2', 'f8i1-t0.1')}, **{t : (t, 'f8i1-%s-t0.1' % t) for t in sys.argv[1:] if t != 'own'})
sys.path.insert(0, '/tmp/dralph/wt-af'); from partis import glutils
res = collections.defaultdict(lambda: [0] * 6)
simcache = {}
for O in [l.strip() for l in open('/tmp/dralph/alrm/af/ratio-dirs.txt')]:
    size = '2,000' if '-n2000' in O else '5,000' if '-n5000' in O else '20,000'
    t = json.load(open('out/' + O.lstrip('/').replace('/', '_') + '.json'))
    for v, (tag, k) in WR.items():
        j = json.load(open(O + '/score-%s.json' % tag))
        if j['run'] not in simcache:
            simcache[j['run']] = list(glutils.read_glfo(j['run'] + '/germlines/simulation', 'igh')['seqs']['v'])
        zero = set(a for a in simcache[j['run']] if t['all'].get(a, 0) == 0)
        m, s = set(j[k]['missing']), set(j[k]['spurious'])
        r = res[(v, size)]
        r[0] += len(m); r[1] += len(s); r[2] += len(m - zero); r[3] += len(s) + len(zero - m); r[4] += len(simcache[j['run']]) - len(zero); r[5] += len(zero)
print('| variant | reads | present alleles (no-read alleles) | missing / spurious, all simulated alleles | missing / spurious, present alleles only |')
for (v, size), r in sorted(res.items(), key=lambda x: (x[0][0], -int(x[0][1].replace(',', '')))):
    print('| %s | %s | %d (%d) | %d / %d | %d / %d |' % (v, size, r[4], r[5], r[0], r[1], r[2], r[3]))
