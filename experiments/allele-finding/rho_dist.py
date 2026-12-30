# distribution of stage-1 rho over every (gene, position, base) in a sample (afrec.json), for reads <= 23 mutations, clone-collapse representatives
import sys, json, collections, numpy
sys.argv = [sys.argv[0], '--afrec', sys.argv[1], '--gl-seqs', sys.argv[2], '--only-chosen', '--max-n-mutes', '23'] + sys.argv[3:]
exec(open('/tmp/dralph/alrm/af/levelfree.py').read().split("all_groups = []")[0])
rec = json.load(open(args.afrec)); chosen = set(rec['chosen'])
reads_by_gene = collections.defaultdict(list)
for uid, (gene, n, muts) in rec['reads'].items():
    if uid in chosen and n <= 23:
        reads_by_gene[gene].append((n, frozenset((p, b) for p, b in muts)))
rhos, sig = [], []
for g, reads in reads_by_gene.items():
    if len(reads) < 150: continue
    s1, hx = stage1(reads, max(n for n, _ in reads), tseq=glseqs[g])
    for pb, fo in s1.items():
        rhos.append(fo['rho'])
        if fo['lr'] >= 30: sig.append(fo['rho'])
rhos = numpy.array(rhos); sig = numpy.array(sig)
print('%d (gene, pos, base); rho quantiles 50/90/99/99.9%%: %s;  %d with LR >= 30, their rho 10/50/90%%: %s' % (len(rhos), ' '.join('%.3f' % numpy.quantile(rhos, q) for q in [0.5, 0.9, 0.99, 0.999]), len(sig), ' '.join('%.3f' % numpy.quantile(sig, q) for q in [0.1, 0.5, 0.9]) if len(sig) else '-'))
