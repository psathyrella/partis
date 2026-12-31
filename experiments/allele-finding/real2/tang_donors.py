# Tang 2020: the prototype's new-allele SNPs (gene, position, base) called in many of the 14 donors, and where along V the SNPs are (10-base bins)
import json, glob, collections, os
R = '/fh/fast/matsen_e/dralph/partis-germline-inference/real2/tang/'
c = collections.defaultdict(set); pos = collections.Counter(); nall = 0
for O in sorted(glob.glob(R + '*-naive') + glob.glob(R + '*-pass')):
    d = os.path.basename(O).split('-')[0]
    pr = json.load(open(O + '/f8i1-cur-t0.1.json'))
    for g, gfo in pr['genes'].items():
        for na in gfo['new']:
            nall += 1
            for p, b in na['snps']:
                c[(g.split('*')[0], p, b)].add(d); pos[p // 10 * 10] += 1
print('new alleles', nall, '; SNP occurrences', sum(pos.values()), ', in positions 0-29:', sum(v for p, v in pos.items() if p < 30))
print('(gene, position, base) called in >= 8 of 14 donors:', ', '.join('%s %d%s (%d)' % (k[0], k[1], k[2], len(ds)) for k, ds in sorted(c.items(), key=lambda kv: -len(kv[1])) if len(ds) >= 8))
print('SNPs by position (10-base bins):', ' '.join('%d:%d' % (p, n) for p, n in sorted(pos.items())))
