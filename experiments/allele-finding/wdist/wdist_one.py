# how high w (each (position, base)'s SHM rate, relative to h(x)) gets where no allele has that base: stage 1 on every template with >= 1000 reads, own h(x)
# wdist_one.py <replay dir> <simulation run dir> <out json>
import sys, json, numpy
O, R, outf = sys.argv[1:4]
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
src = open('/tmp/dralph/alrm/af/levelfree-frozen8-before-wlimit.py').read().split('\nall_groups = []')[0]
sys.argv = ['x', '--afrec', O + '/afrec.json', '--gl-seqs', O + '/glseqs.json', '--only-chosen', '--max-n-mutes', '23', '--smooth-h', '--consensus-extend']
exec(src)
sim = glutils.read_glfo(R + '/germlines/simulation', 'igh')['seqs']['v']
rbg = load_reads(sorted(rec['reads']))
out = []
for T, reads in sorted(rbg.items()):
    if len(reads) < 1000:
        continue
    tseq = glseqs[T]
    allele_pb = set()  # (p, b) where a simulated allele within 8 SNPs of the template has b
    for s in sim.values():
        L = min(len(s), len(tseq)) - 12
        d = [p for p in range(L) if s[p] != tseq[p]]
        if len(d) <= 8:
            allele_pb |= set((p, s[p]) for p in d)
    s1 = stage1(reads, max(n for n, _ in reads), tseq)[0]
    for pb, fo in s1.items():
        if fo['count'] < 5:
            continue
        out.append([T, len(reads), pb[0], pb[1], pb in allele_pb, fo['count'], fo['w0'], fo['w1'], fo['rho'], fo['lr']])
json.dump(out, open(outf, 'w'))
