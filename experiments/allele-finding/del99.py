# per V gene, allele finding's 3' exclusion (smallest deletion d such that > 99% of the gene's reads have deletion <= d), from a sample's hmm/v_gene-v_3p_del-probs.csv, reads-weighted summary
import sys, csv, collections
for pdir in sys.argv[1:]:
    counts = collections.defaultdict(lambda: collections.Counter())
    for row in csv.DictReader(open(pdir + '/v_gene-v_3p_del-probs.csv')):
        counts[row['v_gene']][int(row['v_3p_del'])] += float(row['count'])
    excl = {}
    for g, c in counts.items():
        tot = sum(c.values())
        if tot < 150:
            continue
        cum = 0
        for d in sorted(c):
            cum += c[d]
            if cum / tot > 0.99:
                excl[g] = d
                break
    vals = sorted(excl.values())
    n = len(vals)
    print('%-90s genes %3d  3p exclusion median %d  10%%-90%% %d-%d  max %d' % (pdir.split('processed-data/partis/')[-1], n, vals[n // 2], vals[n // 10], vals[9 * n // 10], vals[-1]))
