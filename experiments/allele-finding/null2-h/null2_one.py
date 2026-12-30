# background LR with x corrected: find new alleles first (prototype with each template's own h(x), w <= 50), count every read against its closest
# allele (template or new allele), then stage 1 on each allele's reads, with that allele's own h(x) and with pooled h(x). Each (position, base) is
# marked by whether a simulated allele within 8 SNPs of the allele tested has that base there. null2_one.py <replay dir> <simulation run dir> <out json>
import sys, json
O, R, outf = sys.argv[1:4]
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
sim = glutils.read_glfo(R + '/germlines/simulation', 'igh')['seqs']['v']
src = open('/tmp/dralph/alrm/af/levelfree-frozen8.py').read()
defs, main = src.split('\nall_groups = []')
setup = 'all_groups = []' + main.split('\nresult = {')[0]
sys.argv = ['x', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '23', '--smooth-h', '--consensus-extend', '--max-w', '50']
g = {'__name__' : 'null2'}
exec(defs + '\n' + setup, g)
first = {gene : g['call_alleles'](gene, g['glseqs'][gene], g['reads_by_gene'][gene])[0] for gene in sorted(g['reads_by_gene'])}
rba = g['reads_by_allele'](first)
g['set_pooled_h'](rba)
def seq_of(key):
    gene, _, snps = key.partition('|')
    s = list(g['glseqs'][gene])
    for t in snps.split('.') if snps else []:
        s[int(t[:-1])] = t[-1]
    return ''.join(s)
out = {'own' : [], 'pooled' : []}
for key, reads in sorted(rba.items()):
    if len(reads) < 50:
        continue
    aseq = seq_of(key)
    allele_pb = set()
    for s in sim.values():
        L = min(len(s), len(aseq)) - 12
        d = [p for p in range(L) if s[p] != aseq[p]]
        if len(d) <= 8:
            allele_pb |= set((p, s[p]) for p in d)
    for v in ['own', 'pooled']:
        g['args'].pooled_h = v == 'pooled'
        s1 = g['stage1'](reads, max(n for n, _ in reads), aseq)[0]
        for pb, fo in s1.items():
            if fo['count'] < 5 or aseq[pb[0]] == pb[1]:
                continue
            out[v].append([key, len(reads), pb[0], pb[1], pb in allele_pb, round(fo['lr'], 3), round(fo['rho'], 4), round(fo['w0'], 2)])
json.dump(out, open(outf, 'w'))
