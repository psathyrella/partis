# #500, all 192 whole-repertoire runs: prevalence (share of the template's reads, rho) and reads, of the prototype's new alleles that pooled h(x) changes
import json, glob, sys
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
B = '/fh/fast/matsen_e/dralph/partis-germline-inference'
pats = ['rep-base10-vsearch%s/ratio/sample/*/mm-*/seed-*', 'rep-e2e-vsearch%s/ratio/*/mm-*/seed-*', 'rep-clonal-vsearch%s/ratio/geometric-5/base10/sample/*/mm-*/seed-*', 'rep-clonal-vsearch%s/ratio/geometric-5/e2e/*/mm-*/seed-*']
def same(a, b):
    n = min(len(a), len(b)) - 12
    return abs(len(a) - len(b)) <= 12 and a[:n] == b[:n]
out = {'spurious removed' : [], 'spurious added' : [], 'true lost' : [], 'true gained' : []}
for sfx in ['', '-n5000', '-n2000']:
    for pat in pats:
        for O in sorted(glob.glob(B + '/' + pat % sfx)):
            ja, jb = json.load(open(O + '/score-post2.json')), json.load(open(O + '/score-pw2.json'))
            sim = None
            for tag, pf, j, k, other, ko in [('a', 'f8-sm', ja, 'f8i1-t0.1', jb, 'f8i1-pw2-t0.1'), ('b', 'f8-sm-pw2', jb, 'f8i1-pw2-t0.1', ja, 'f8i1-t0.1')]:
                pr = json.load(open(O + '/%s.json' % pf))
                news = {g + '+' + '.'.join('%d%s' % tuple(pb) for pb in na['snps']) : (na, pr['genes'][g]['n_reads']) for g, gfo in pr['genes'].items() for na in gfo['new']}
                sp_only = set(j[k]['spurious']) - set(other[ko]['spurious'])
                for name in sp_only & set(news):
                    na, nr = news[name]
                    out['spurious removed' if tag == 'a' else 'spurious added'].append((na['rho'], na['rho'] * nr, nr))
                found_only = set(other[ko]['missing']) - set(j[k]['missing'])  # true alleles this version has and the other doesn't
                if found_only:
                    if sim is None:
                        sim = glutils.read_glfo(ja['run'] + '/germlines/simulation', 'igh')['seqs']['v']
                    for t in found_only:
                        hit = [(na, nr) for na, nr in news.values() if same(na['seq'], sim[t])]
                        if hit:
                            na, nr = hit[0]
                            out['true lost' if tag == 'a' else 'true gained'].append((na['rho'], na['rho'] * nr, nr))
for k, v in out.items():
    v.sort()
    print(k, len(v), ' prevalence: ' + ' '.join('%.2f' % r for r, _, _ in v))
    print('   reads: ' + ' '.join('%d' % round(x) for _, x, _ in v))
