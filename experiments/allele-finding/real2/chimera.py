# are the borrowed blocks chimeras? For each multi-SNP new allele whose bases all match another gene D (borrowed.py), look at its carriers at the positions
# outside the block where D differs from the template: a chimera (template switch between the two genes) carries D's bases all the way to one end of V,
# a block inside V (a real allele, or gene conversion) carries the template's. Fraction of those positions with D's base, 5' of the block and 3' of it.
import sys, json, os, collections, numpy
sys.path.insert(0, '/tmp/dralph/wt-af')
from partis import glutils
default = glutils.read_glfo('/tmp/dralph/wt-af/data/germlines/human', 'igh')['seqs']['v']
key = lambda s: s[:-12]; dkeys = set(key(s) for s in default.values())
out = []
for O in sys.argv[1:]:
    pr = json.load(open(O + '/f8i1-cur-t0.1.json')); rec = None
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            S = [tuple(x) for x in na['snps']]
            if key(na['seq']) in dkeys or len(S) < 3: continue
            tseq = default.get(g) or json.load(open(O + '/glseqs.json'))[g]
            cands = [(sum(1 for p, b in S if p < len(s) and s[p] == b), n) for n, s in default.items() if n.split('*')[0] != g.split('*')[0]]
            m, D = max(cands)
            if m < len(S): continue
            dseq = default[D]
            if rec is None: rec = json.load(open(O + '/afrec-g.json'))
            Ss = set(S); lo, hi = min(p for p, _ in S), max(p for p, _ in S)
            L = min(len(tseq), len(dseq)) - 12
            dpos5 = [p for p in range(L) if p < lo and dseq[p] != tseq[p]]; dpos3 = [p for p in range(L) if p > hi and dseq[p] != tseq[p]]
            f5, f3 = [], []
            for u, (gg, n, muts) in rec['reads'].items():
                if gg != g or n > 23: continue
                mm = dict((p, b) for p, b in muts)
                if not all(mm.get(p) == b for p, b in S): continue
                if dpos5: f5.append(numpy.mean([mm.get(p) == dseq[p] for p in dpos5]))
                if dpos3: f3.append(numpy.mean([mm.get(p) == dseq[p] for p in dpos3]))
            out.append((os.path.basename(O)[-1], g, D, len(S), lo, hi, len(dpos5), numpy.mean(f5) if f5 else float('nan'), len(dpos3), numpy.mean(f3) if f3 else float('nan'), max(len(f5), len(f3))))
print('rep template     donor            SNPs block   donor-diff 5\' (frac donor)   3\' (frac donor)   carriers')
for r in out[:40]:
    print('  %s  %-14s %-16s %2d  %3d-%3d   %3d (%.2f)   %3d (%.2f)   %d' % r)
f5 = [r[7] for r in out if r[6] > 0 and r[7] == r[7]]; f3 = [r[9] for r in out if r[8] > 0 and r[9] == r[9]]
print('%d calls; mean fraction of donor bases outside the block: 5\' %.2f, 3\' %.2f; calls with >= 0.5 on either side: %d' % (len(out), numpy.mean(f5), numpy.mean(f3), sum(1 for r in out if (r[7] == r[7] and r[7] >= .5) or (r[9] == r[9] and r[9] >= .5))))
