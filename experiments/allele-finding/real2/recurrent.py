# within one sample: SNPs (position, base) of the prototype's new alleles that recur on several different genes. A real allele is a change to one gene, so
# one (position, base) called on 3+ different genes in a sample points to the reads (sequencing, alignment) rather than the germline.
# recurrent.py <tag> <dir> ...   (tag: cur for real2 dirs, or e.g. kcpdhkgil)
import sys, json, os, collections
tag = sys.argv[1]
tot = rec3 = 0; calls_hit = calls = 0; per = []
for O in sys.argv[2:]:
    pr = json.load(open('%s/f8i1-%s-t0.1.json' % (O, tag)))
    genes = collections.defaultdict(set); cl = []
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            S = [tuple(x) for x in na['snps']]; cl.append(S)
            for pb in S: genes[pb].add(g.split('*')[0])
    bad = set(pb for pb, gs in genes.items() if len(gs) >= 3)
    tot += len(genes); rec3 += len(bad); calls += len(cl); calls_hit += sum(any(pb in bad for pb in S) for S in cl)
    per.append((os.path.basename(O), len(cl), sum(any(pb in bad for pb in S) for S in cl)))
print('%s: %d samples; distinct new-allele SNPs %d, of which on 3+ genes in the same sample %d; new alleles %d, of which with such a SNP %d' % (tag, len(sys.argv) - 2, tot, rec3, calls, calls_hit))
print('  per sample (new alleles, with a recurrent SNP):', ' '.join('%s:%d/%d' % (n, a, b) for n, a, b in per if a > 0)[:600])
