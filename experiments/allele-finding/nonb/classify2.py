# classify each spurious allele left after #500 removal + prototype + link + I1 (b = 0.1), for variant <tag>: classify2.py <tag> <replay dir> ...  -> one json line per spurious allele
# (as classify.py, which reads the 'i1t' files)
import sys, json, os, collections
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
def ham(a, b):
    n = min(len(a), len(b)) - 12
    return sum(x != y for x, y in zip(a[:n], b[:n])) + (0 if abs(len(a) - len(b)) <= 12 else 1000)
tag = sys.argv[1]
for O in sys.argv[2:]:
    sc = json.load(open(O + '/score-%s.json' % tag))
    R = sc['run']
    sim = glutils.read_glfo(R + '/germlines/simulation', 'igh')['seqs']['v']
    rmdir = O + '/allele-removal' if os.path.isdir(O + '/allele-removal/igh') else O + '/allele-removal/germline-sets'
    removal = glutils.read_glfo(rmdir, 'igh')['seqs']['v']
    pr = json.load(open(O + '/f8i1-%s-t0.1.json' % tag))
    seqs = dict(removal)
    for g, gfo in pr['genes'].items():
        if not gfo['keep_template'] and g in seqs:
            del seqs[g]
        for na in gfo['new']:
            seqs[g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps'])] = na['seq']
    rec = json.load(open(O + '/afrec.json'))
    nreads, nmut = collections.Counter(), collections.defaultdict(list)
    for uid, (gene, n, muts) in rec['reads'].items():
        nreads[gene] += 1; nmut[gene].append(n)
    allm = [n for v in nmut.values() for n in v]
    rep_mean = sum(allm) / float(len(allm))
    # true reads per simulated allele, from the simulation
    for S in sc['f8i1-%s-t0.1' % tag]['spurious']:
        s = seqs[S]
        if S in removal:
            res = pr['i1_results'].get(S)
            if nreads[S] == 0:
                why = 'kept, not seen by allele finding'
            elif nreads[S] < 10:
                why = 'kept, < 10 reads'
            elif res is None:
                why = 'kept, < 10 reads I1 can use'
            elif len(res['tests']) == 0:
                why = 'kept, no neighbour within 8 SNPs'
            else:
                why = 'kept, tested (min rho_up %.2f)' % min(t['rho_up'] for t in res['tests'])
        else:
            why = 'added by finder'
        d, T = min((ham(s, t), g) for g, t in sim.items())
        fd, F = min((ham(s, t), g) for g, t in seqs.items() if g != S)
        fsame = [ (sum(x != y for x, y in zip(s, t)), g) for g, t in seqs.items() if g != S and len(t) == len(s)]
        fsd, FS = min(fsame) if fsame else (None, None)
        anysame = any(g.split('*')[0] == S.split('*')[0] for g in sim)
        print(json.dumps({'O' : O, 'allele' : S, 'why' : why, 'n_reads' : nreads[S], 'mean_mut' : (sum(nmut[S]) / float(len(nmut[S]))) if nmut[S] else None, 'rep_mean_mut' : rep_mean,
                          'closest_sim' : T, 'closest_dist' : d, 'closest_sim_in_final' : any(ham(sim[T], t) == 0 for t in seqs.values()), 'closest_final' : F, 'closest_final_dist' : fd, 'closest_final_same_len' : FS, 'closest_final_same_len_dist' : fsd, 'len' : len(s), 'gene_has_sim_allele' : anysame, 'n_kept_same_gene' : sum(1 for g in seqs if g.split('*')[0] == S.split('*')[0])}))
