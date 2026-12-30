# null check: stage 1's LR and rho at every (position, base) of every template with >= 50 reads, for four variants (template's own h(x) or pooled h(x),
# w unlimited or <= 50), marked by whether a simulated allele within 8 SNPs of the template has that base there. Positions without an allele show
# how large the LR gets under SHM alone. null_one.py <replay dir> <simulation run dir> <out json>
import sys, json
O, R, outf = sys.argv[1:4]
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
sim = glutils.read_glfo(R + '/germlines/simulation', 'igh')['seqs']['v']
src = open('/tmp/dralph/alrm/af/levelfree-frozen8.py').read()
defs, main = src.split('\nall_groups = []')
pooled_setup = 'all_groups = []' + main.split('\nresult = {')[0]  # load reads and, with --pooled-h, the first pass and pooled h(x)
out = {}
for v, extra in [('own', []), ('own-wl', ['--max-w', '50']), ('pooled', ['--pooled-h']), ('pooled-wl', ['--pooled-h', '--max-w', '50'])]:
    sys.argv = ['x', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '23', '--smooth-h', '--consensus-extend'] + extra
    g = {'__name__' : 'null'}
    exec(defs + '\n' + pooled_setup, g)
    rows = []
    for T, reads in sorted(g['reads_by_gene'].items()):
        if len(reads) < 50:
            continue
        tseq = g['glseqs'][T]
        allele_pb = set()
        for s in sim.values():
            L = min(len(s), len(tseq)) - 12
            d = [p for p in range(L) if s[p] != tseq[p]]
            if len(d) <= 8:
                allele_pb |= set((p, s[p]) for p in d)
        s1 = g['stage1'](reads, max(n for n, _ in reads), tseq)[0]
        for pb, fo in s1.items():
            if fo['count'] < 5 or tseq[pb[0]] == pb[1]:
                continue
            rows.append([T, len(reads), pb[0], pb[1], pb in allele_pb, round(fo['lr'], 3), round(fo['rho'], 4), round(fo['w0'], 2)])
    out[v] = rows
json.dump(out, open(outf, 'w'))
